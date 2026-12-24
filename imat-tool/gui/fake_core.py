"""Simulated backend with the same signatures as imat_core (docs/core_api.md).

Used for GUI development and GUI tests (IMAT_GUI_FAKE=1). No solver is ever started.
It validates inputs for real (same plain-language rules), then simulates every stage with
delays, progress calls, worker-style log lines and cancellation, and writes result folders
that look like real ones: summary.txt, analysis_summary.tsv, run_info.json, tables and three
matplotlib PNG plots. Every output is labelled "solver=<chosen> (simulated)".

Environment knobs: IMAT_FAKE_SECONDS (seconds per simulated iMAT sample, default 1.2),
IMAT_FAKE_GUROBI ("1" -> Gurobi license works, "lic" -> works only with a chosen .lic file,
default -> no license).
"""
from __future__ import annotations

import csv
import gzip
import json
import os
import re
import threading
import time
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Callable, Optional

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results" / "gui_fake"
INDEX = ROOT / "reference" / "model_index.tsv.gz"
RUN_INFO = "run_info.json"
RUN_KINDS = ("expression_only", "target_zeroed")
SAFE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
CONTROL_NAMES = {"control", "controls", "control group", "ctrl", "ctrl group", "healthy",
                 "healthy control", "healthy controls", "normal", "normals", "unaffected", "reference"}


class Cancelled(RuntimeError):
    """The run was cancelled through RunContext.cancel."""


class InputError(ValueError):
    """A user-fixable input problem; the message is shown verbatim."""


@dataclass
class RunContext:
    log: Callable[[str], None] = print
    progress: Optional[Callable[[str, int, int], None]] = None
    cancel: Optional[threading.Event] = None
    results_root: Path = RESULTS


# --------------------------------------------------------------------------- helpers

def _sleep(ctx: RunContext, seconds: float) -> None:
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        if ctx.cancel is not None and ctx.cancel.is_set():
            raise Cancelled("The run was cancelled.")
        time.sleep(0.05)


def _report(ctx: RunContext, stage: str, done: int, total: int) -> None:
    if ctx.progress is not None:
        ctx.progress(stage, done, total)


def _open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", newline="") if path.name.endswith(".gz") \
        else path.open(encoding="utf-8", newline="")


def _control_candidates(labels: list[str]) -> list[str]:
    return [label for label in labels
            if label.strip().casefold().replace("_", " ").replace("-", " ") in CONTROL_NAMES]


def _next_run_dir(parent: Path) -> Path:
    parent.mkdir(parents=True, exist_ok=True)
    for number in range(1, 10000):
        path = parent / f"run_{number:03d}"
        if not path.exists():
            path.mkdir()
            return path
    raise RuntimeError("Too many runs.")


def _write_tsv(path: Path, header: list[str], rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _write_info(output: Path, **fields) -> None:
    path = output / RUN_INFO
    data = json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}
    data.setdefault("created", datetime.now().isoformat(timespec="seconds"))
    data.update({k: (str(v) if isinstance(v, Path) else v) for k, v in fields.items()})
    path.write_text(json.dumps(data, indent=2, default=str), encoding="utf-8")


def _reactions() -> list[tuple[str, str]]:
    with gzip.open(INDEX, "rt", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        return [(row["reaction_id"], (row["subsystems"] or "Unassigned").split(";")[0]) for row in reader]


# --------------------------------------------------------------------------- inspection

def inspect_expression(path) -> dict:
    path = Path(path)
    if not path.is_file():
        raise InputError(f"Expression file not found: {path}")
    if not (path.name.endswith(".tsv") or path.name.endswith(".tsv.gz") or path.name.endswith(".txt")):
        raise InputError("The expression file must be tab-separated (.tsv or .tsv.gz).")
    try:
        with _open_text(path) as stream:
            reader = csv.reader(stream, delimiter="\t")
            header = next(reader, None)
            if not header or len(header) < 2:
                raise InputError("The expression file is empty or not tab-separated. "
                                 "Columns must be separated by tab characters.")
            missing = [name for name in ("gene_id", "biotype") if name not in header]
            if missing:
                raise InputError("The expression file needs a column named " + " and ".join(missing)
                                 + f". Found columns: {', '.join(header[:6])}"
                                 + ("..." if len(header) > 6 else "") + ".")
            samples = [c for c in header if c not in ("gene_id", "gene_name", "biotype")]
            if not samples:
                raise InputError("No sample columns were found after gene_id, gene_name and biotype.")
            dupes = sorted({s for s in samples if samples.count(s) > 1})
            if dupes:
                raise InputError("Sample column names must be unique. Repeated: " + ", ".join(dupes[:5]))
            index = {name: i for i, name in enumerate(header)}
            preview, genes, protein = [], 0, 0
            for line_no, row in enumerate(reader, start=2):
                if not row:
                    continue
                genes += 1
                if len(row) != len(header):
                    raise InputError(f"Line {line_no} has {len(row)} columns but the header has {len(header)}.")
                for sample in samples:
                    value = row[index[sample]]
                    try:
                        float(value)
                    except ValueError:
                        raise InputError(f"Sample column {sample} has a non-numeric value "
                                         f"'{value}' on line {line_no}. Expression values must be numbers.")
                if row[index["biotype"]] == "protein_coding":
                    protein += 1
                if len(preview) < 5:
                    preview.append({h: row[i] for i, h in enumerate(header[:6])})
    except (OSError, UnicodeDecodeError, EOFError) as exc:
        raise InputError(f"The expression file could not be read as text: {exc}")
    if protein == 0:
        raise InputError("No rows have biotype protein_coding; the tool keeps only protein-coding genes.")
    time.sleep(0.3)
    return {"samples": samples, "genes": genes, "protein_coding": protein, "preview": preview}


def inspect_metadata(path, samples: list[str] | None = None) -> dict:
    path = Path(path)
    if not path.is_file():
        raise InputError(f"Metadata file not found: {path}")
    try:
        with _open_text(path) as stream:
            rows = list(csv.reader(stream, delimiter="\t"))
    except (OSError, UnicodeDecodeError) as exc:
        raise InputError(f"The metadata file could not be read as text: {exc}")
    rows = [r for r in rows if r]
    if not rows or rows[0] != ["sample_id", "group"]:
        found = ", ".join(rows[0]) if rows else "nothing"
        raise InputError(f"Metadata must have exactly two tab-separated columns: sample_id and group. Found: {found}.")
    body = rows[1:]
    problems: list[str] = []
    ids = [r[0].strip() for r in body]
    groups = [(r[1].strip() if len(r) > 1 else "") for r in body]
    if any(not g for g in groups):
        problems.append("Every sample needs a nonempty group label.")
    dupes = sorted({i for i in ids if ids.count(i) > 1})
    if dupes:
        problems.append("Sample IDs must be unique. Repeated: " + ", ".join(dupes[:5]))
    unsafe = [i for i in ids if not SAFE_ID.fullmatch(i)]
    if unsafe:
        problems.append("Sample IDs may only use letters, digits, _, - or . — check: " + ", ".join(unsafe[:5]))
    labels = list(dict.fromkeys(g for g in groups if g))
    counts = {label: groups.count(label) for label in labels}
    if len(labels) != 2:
        problems.append(f"Metadata needs exactly two groups (one control, one case); found {len(labels)}: "
                        + ", ".join(labels) + ".")
    if samples is not None:
        only_meta = [i for i in ids if i not in samples]
        only_expr = [s for s in samples if s not in ids]
        if only_meta:
            problems.append("These metadata samples are not expression columns: " + ", ".join(only_meta[:5])
                            + (f" (+{len(only_meta) - 5} more)" if len(only_meta) > 5 else ""))
        if only_expr:
            problems.append("These expression columns have no metadata row: " + ", ".join(only_expr[:5])
                            + (f" (+{len(only_expr) - 5} more)" if len(only_expr) > 5 else ""))
    candidates = _control_candidates(labels)
    return {"labels": labels, "counts": counts, "control_candidates": candidates,
            "suggested_control": candidates[0] if len(candidates) == 1 else None, "problems": problems}


def _metadata_groups(metadata_path) -> dict[str, str]:
    with _open_text(Path(metadata_path)) as stream:
        rows = [r for r in csv.reader(stream, delimiter="\t") if r][1:]
    return {r[0].strip(): r[1].strip() for r in rows}


def inspect_targets(path, step2: dict, metadata_path, control_label) -> dict:
    path = Path(path)
    if not path.is_file():
        raise InputError(f"Target list not found: {path}")
    with _open_text(path) as stream:
        rows = [r for r in csv.reader(stream, delimiter="\t") if r]
    if not rows or not {"sample_id", "gene_id"}.issubset(rows[0]):
        raise InputError("The target list needs tab-separated columns sample_id and gene_id; reason is optional.")
    header = rows[0]
    si, gi = header.index("sample_id"), header.index("gene_id")
    pairs = [(r[si].strip(), r[gi].strip().split(".")[0]) for r in rows[1:] if len(r) > max(si, gi)]
    problems: list[str] = []
    if not pairs:
        problems.append("The target list has no sample_id/gene_id rows.")
    groups = _metadata_groups(metadata_path)
    controls = sorted({s for s, _ in pairs if groups.get(s) == control_label})
    unknown = sorted({s for s, _ in pairs if s not in groups})
    if controls:
        problems.append("Targets must be case samples; these are controls: " + ", ".join(controls[:5]))
    if unknown:
        problems.append("These samples are not in the metadata: " + ", ".join(unknown[:5]))
    if len(set(pairs)) != len(pairs):
        problems.append("The target list repeats the same sample_id/gene_id pair.")
    mapped = set(json.loads(Path(step2["gene_list"]).read_text())) if step2.get("gene_list") else None
    if mapped is not None:
        absent = sorted({g for _, g in pairs if g not in mapped})
        if absent:
            problems.append("These genes are not in the Human-GEM mapped expression: " + ", ".join(absent[:5]))
    return {"pairs": len(pairs), "samples": list(dict.fromkeys(s for s, _ in pairs)), "problems": problems}


_FAKE_PACKAGE = {"installed": os.environ.get("IMAT_FAKE_GUROBI_PKG", "1").strip() != "0"}


def install_gurobi_package() -> bool:
    """Simulated one-time gurobipy installation (IMAT_FAKE_GUROBI_PKG=0 starts without the package)."""
    time.sleep(2.0)
    _FAKE_PACKAGE["installed"] = True
    return True


def gurobi_status(license_path: Path | None = None, probe: bool = True) -> dict:
    mode = os.environ.get("IMAT_FAKE_GUROBI", "").strip()
    time.sleep(0.6)
    if not _FAKE_PACKAGE["installed"]:
        return {"package": False, "license_works": False,
                "message": "The Gurobi Python package is not installed (simulated)."}
    if license_path is not None:
        path = Path(license_path)
        if not path.is_file():
            return {"package": True, "license_works": False, "message": f"License file not found: {path}"}
        works = path.suffix == ".lic" and mode in {"1", "lic"}
        return {"package": True, "license_works": works,
                "message": "Gurobi is available and its license works (simulated)." if works else
                "Gurobi could not start with this license file (simulated: license expired)."}
    if not probe:
        return {"package": True, "license_works": None, "message": "Gurobi package is installed; license not checked."}
    if mode == "1":
        return {"package": True, "license_works": True, "message": "Gurobi is available and its license works (simulated)."}
    return {"package": True, "license_works": False,
            "message": "Gurobi could not start with the available license (simulated: no license found)."}


# --------------------------------------------------------------------------- runs

def prepare_expression(path, ctx: RunContext | None = None) -> dict:
    ctx = ctx or RunContext()
    checked = inspect_expression(path)
    _report(ctx, "prepare", 0, 1)
    ctx.log(f"Reading expression matrix: {path}")
    _sleep(ctx, 0.8)
    output = _next_run_dir(Path(ctx.results_root) / "step2")
    with gzip.open(INDEX, "rt", encoding="utf-8") as stream:
        model_genes = {g for row in csv.DictReader(stream, delimiter="\t") for g in row["gene_ids"].split(";") if g}
    genes = []
    with _open_text(Path(path)) as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            gene = row["gene_id"].split(".")[0]
            if row["biotype"] == "protein_coding" and gene in model_genes:
                genes.append(gene)
    (output / "mapped_genes.json").write_text(json.dumps(genes))
    _write_tsv(output / "expression_cutoffs.tsv", ["metric", "value"], [["low_cutoff", 2.1532], ["high_cutoff", 7.8412]])
    ctx.log(f"Protein-coding filter: {checked['protein_coding']} genes across {len(checked['samples'])} samples.")
    _sleep(ctx, 0.6)
    ctx.log("Expression cutoffs: low = 2.1532, high = 7.8412.")
    ctx.log(f"Human-GEM mapping: {len(genes)} genes matched.")
    _report(ctx, "prepare", 1, 1)
    return {"protein_file": output / "protein_coding_expression.tsv", "cutoff_file": output / "expression_cutoffs.tsv",
            "mapped_file": output / "human_gem_mapped_expression.tsv", "gene_list": output / "mapped_genes.json",
            "samples": len(checked["samples"]), "sample_ids": checked["samples"], "source": str(path),
            "protein_genes": checked["protein_coding"], "mapped_genes": len(genes),
            "low": 2.1532, "high": 7.8412, "shift": 0.0, "output": output}


def _simulate_imat(ctx: RunContext, samples: list[str], stage: str = "imat") -> None:
    seconds = float(os.environ.get("IMAT_FAKE_SECONDS", "1.2"))
    total = len(samples)
    halves = [samples[: (total + 1) // 2], samples[(total + 1) // 2:]]
    ctx.log(f"Starting 2 iMAT workers for {total} samples.")
    _report(ctx, stage, 0, total)
    done = 0
    for step in range(max(len(h) for h in halves)):
        for worker, half in enumerate(halves, start=1):
            if step < len(half):
                ctx.log(f"[worker {worker}] {half[step]}: building TROPPO iMAT problem")
        _sleep(ctx, seconds)
        for worker, half in enumerate(halves, start=1):
            if step < len(half):
                done += 1
                ctx.log(f"[worker {worker}] {half[step]}: TROPPO iMAT {step + 1}/{len(half)} (solved)")
                _report(ctx, stage, done, total)


def _fake_statistics(output: Path, samples: list[str], groups: dict[str, str], control: str,
                     seed: int, shift: float = 0.0, reaction_filter: str = "raw"):
    import numpy as np
    import pandas as pd
    from scipy.stats import fisher_exact

    rng = np.random.default_rng(seed)
    reactions = _reactions()[:13070]
    ids = [r for r, _ in reactions]
    subsystems = pd.Series([s for _, s in reactions], index=ids)
    case = [s for s in samples if groups[s] != control]
    ctrl = [s for s in samples if groups[s] == control]
    base = rng.random(len(ids)) < 0.62
    matrix = pd.DataFrame({s: base ^ (rng.random(len(ids)) < 0.06) for s in samples}, index=ids).astype(int)
    affected = subsystems.isin(["Fatty acid oxidation", "Oxidative phosphorylation", "Glycolysis / Gluconeogenesis",
                                "Bile acid biosynthesis", "Purine metabolism", "Cholesterol biosynthesis 1 (Bloch pathway)"])
    flip = (affected.to_numpy() & (rng.random(len(ids)) < 0.35 + shift)) | (rng.random(len(ids)) < 0.085)
    for s in case:
        matrix.loc[flip, s] = 1 - matrix.loc[flip, ctrl[0]].to_numpy()
    cp, cn = matrix[case].sum(axis=1), len(case) - matrix[case].sum(axis=1)
    kp, kn = matrix[ctrl].sum(axis=1), len(ctrl) - matrix[ctrl].sum(axis=1)
    cache, odds, pvals = {}, [], []
    for key in zip(cp, cn, kp, kn):
        if key not in cache:
            cache[key] = fisher_exact([[key[0], key[1]], [key[2], key[3]]])
        odds.append(cache[key][0])
        pvals.append(cache[key][1])
    p = np.array(pvals)
    order = np.argsort(p)
    adj = np.empty_like(p)
    adj[order] = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1].clip(max=1)
    fisher = pd.DataFrame({"reaction_id": ids, "case_present": cp.values, "case_absent": cn.values,
                           "control_present": kp.values, "control_absent": kn.values, "odds_ratio": odds,
                           "p_value": p, "p_adjusted_bh": adj,
                           "case_minus_control_activity": matrix[case].mean(axis=1).values - matrix[ctrl].mean(axis=1).values})
    (output / "statistics").mkdir(exist_ok=True)
    fisher.to_csv(output / "statistics" / "fisher_all_reactions.tsv", sep="\t", index=False)
    altered = (adj if reaction_filter == "bh" else p) < 0.05
    z = pd.Series(np.where(altered, -np.log10(p) * 1.4, 0.0) + rng.normal(0, 0.3, len(p)), index=ids)
    rep = z.groupby(subsystems).agg(["count", "sum"]).reset_index()
    rep.columns = ["subsystem", "reaction_count", "z_sum"]
    rep["reporter_score"] = rep.z_sum / np.sqrt(rep.reaction_count)
    rep["reporter_p_uncorrected"] = np.exp(-rep.reporter_score.clip(lower=0) / 1.2).clip(upper=1)
    rep["permutation_mean"] = rng.normal(1.0, 0.1, len(rep))
    rep["permutation_sd"] = rng.uniform(0.6, 1.1, len(rep))
    rep["reporter_score_corrected"] = (rep.reporter_score - rep.permutation_mean) / rep.permutation_sd
    rep["reporter_p_corrected"] = np.exp(-rep.reporter_score_corrected.clip(lower=0) * 0.8).clip(upper=1)
    if not altered.any():
        rep["reporter_p_corrected"] = np.nan
    rp = rep.reporter_p_corrected.to_numpy()
    o = np.argsort(rp)
    radj = np.empty_like(rp)
    radj[o] = np.minimum.accumulate((rp[o] * len(rp) / np.arange(1, len(rp) + 1))[::-1])[::-1].clip(max=1) \
        if altered.any() else np.nan
    rep["reporter_p_adjusted_bh"] = radj
    (output / "reporter").mkdir(exist_ok=True)
    rep.to_csv(output / "reporter" / "reporter_like_all_pathways.tsv", sep="\t", index=False)
    matrix.to_csv(output / "reaction_activity_matrix.tsv", sep="\t", index_label="reaction_id")
    return matrix, fisher, rep


def _plots(output: Path, matrix, fisher, reporter, groups, control: str, case: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    figures = output / "figures"
    figures.mkdir(exist_ok=True)

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(figures / name, dpi=150, facecolor="white")
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 5))
    for pos, (label, color) in enumerate(((control, "#2f7181"), (case, "#d6784c")), 1):
        values = matrix[[s for s in matrix.columns if groups[s] == label]].sum(axis=0).to_numpy()
        ax.boxplot(values, positions=[pos], widths=0.45, showfliers=False)
        ax.scatter(np.full(len(values), pos), values, color=color, alpha=0.75, s=22)
    ax.set_xticks([1, 2])
    ax.set_xticklabels([control, case])
    ax.set_ylabel("Active reactions per sample")
    ax.set_title("Expression-only iMAT reaction activity (simulated)")
    ax.grid(axis="y", alpha=0.25)
    save(fig, "active_reactions.png")

    top = fisher.nsmallest(15, "p_value").iloc[::-1]
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.barh(top.reaction_id.astype(str), -np.log10(top.p_value.clip(lower=1e-300)), color="#2f7181")
    ax.axvline(-np.log10(0.05), color="#d6784c", linestyle="--", label="Raw p = 0.05")
    ax.set_xlabel("-log10(Fisher raw p-value)")
    ax.set_title("Top reaction-level Fisher contrasts (simulated)")
    ax.legend(frameon=False)
    save(fig, "fisher_reactions.png")

    valid = reporter.dropna(subset=["reporter_p_corrected"]).nsmallest(12, "reporter_p_corrected").iloc[::-1]
    fig, ax = plt.subplots(figsize=(10, 6))
    if valid.empty:
        ax.axis("off")
        ax.text(0.5, 0.5, "No reporter-like pathway could be scored", ha="center", va="center")
        save(fig, "reporter_pathways.png")
        return
    names = [n if len(n) <= 58 else n[:55] + "..." for n in valid.subsystem.astype(str)]
    ax.barh(names, -np.log10(valid.reporter_p_corrected.clip(lower=1e-300)), color="#d6784c")
    ax.axvline(-np.log10(0.05), color="#173349", linestyle="--", label="Corrected p = 0.05")
    ax.set_xlabel("-log10(reporter-like corrected p-value)")
    ax.set_title("Reporter-like subsystem results (simulated)")
    ax.legend(frameon=False)
    save(fig, "reporter_pathways.png")


def _check_filter(reaction_filter) -> str:
    value = str(reaction_filter or "raw").strip().lower()
    if value not in {"raw", "bh"}:
        raise InputError('reaction_filter must be "raw" or "bh".')
    return value


def run_expression_only(step2: dict, metadata_path, solver: str, control_label: str | None,
                        ctx: RunContext | None = None, reaction_filter: str = "raw",
                        workers: int | None = None) -> dict:
    ctx = ctx or RunContext()
    reaction_filter = _check_filter(reaction_filter)
    solver = str(solver).upper()
    if solver not in {"GUROBI", "GLPK", "MOCK"}:
        raise InputError("Solver must be GUROBI or GLPK.")
    groups = _metadata_groups(metadata_path)
    labels = list(dict.fromkeys(groups.values()))
    control = control_label or (_control_candidates(labels) or [None])[0]
    if control not in labels or len(labels) != 2:
        raise InputError("Metadata needs one control label and exactly one other case label.")
    case = next(label for label in labels if label != control)
    samples = list(step2.get("sample_ids") or groups)
    output = _next_run_dir(Path(ctx.results_root) / "expression_only")
    _write_info(output, kind="expression_only", status="running", solver=solver, case_label=case,
                reaction_filter=reaction_filter,
                control_label=control, step2=str(step2.get("output", "")), metadata_path=str(metadata_path),
                simulated=True)
    _write_tsv(output / "sample_groups.tsv", ["sample_id", "group"], [[s, groups[s]] for s in samples])
    try:
        ctx.log(f"Loading verified Human-GEM model with {solver}... (simulated)")
        _report(ctx, "score", 0, 1)
        _sleep(ctx, 1.0)
        ctx.log("Scoring gene-reaction rules with COBAMP...")
        _sleep(ctx, 1.0)
        _report(ctx, "score", 1, 1)
        ctx.log(f"Solving iMAT for {len(samples)} samples...")
        _simulate_imat(ctx, samples)
        _report(ctx, "statistics", 0, 2)
        ctx.log("Running reaction-level Fisher tests...")
        matrix, fisher, reporter = _fake_statistics(output, samples, groups, control, seed=len(samples) * 7 + 3,
                                                    reaction_filter=reaction_filter)
        _report(ctx, "statistics", 1, 2)
        ctx.log("Running the reporter-like Python method (1,000 permutations)...")
        _sleep(ctx, 1.0)
        _report(ctx, "statistics", 2, 2)
        _report(ctx, "plots", 0, 3)
        ctx.log("Creating three expression-only plots...")
        _plots(output, matrix, fisher, reporter, groups, control, case)
        _report(ctx, "plots", 3, 3)
    except Cancelled:
        _write_info(output, status="cancelled")
        ctx.log("Cancelled. Finished sample checkpoints are kept for reuse.")
        raise
    active = matrix.sum(axis=0)
    _write_tsv(output / "sample_summary.tsv", ["sample_id", "active_reactions", "troppo_status", "solver", "group"],
               [[s, int(active[s]), "optimal", solver, groups[s]] for s in samples])
    n_ctrl = sum(1 for s in samples if groups[s] == control)
    counts = {"control_group": control, "case_group": case, "solver": solver, "control_samples": n_ctrl,
              "case_samples": len(samples) - n_ctrl, "reactions": len(matrix),
              "fisher_raw_p_lt_0_05": int((fisher.p_value < 0.05).sum()),
              "fisher_bh_p_lt_0_05": int((fisher.p_adjusted_bh < 0.05).sum()),
              "reporter_corrected_p_lt_0_05": int((reporter.reporter_p_corrected < 0.05).sum()),
              "reporter_bh_p_lt_0_05": int((reporter.reporter_p_adjusted_bh < 0.05).sum()),
              "reaction_filter": reaction_filter,
              "altered_reactions": int(((fisher.p_adjusted_bh if reaction_filter == "bh" else fisher.p_value) < 0.05).sum())}
    _write_tsv(output / "analysis_summary.tsv", list(counts), [list(counts.values())])
    (output / "summary.txt").write_text(
        "Expression-only iMAT analysis summary (SIMULATED by the GUI fake backend)\n"
        f"Control group: {control} ({counts['control_samples']}); case group: {case} ({counts['case_samples']})\n"
        f"Solver: {solver}; reactions: {len(matrix)}\n"
        f"Altered reactions for reporter-like: {'BH-adjusted' if reaction_filter == 'bh' else 'raw'} Fisher p < 0.05 = {counts['altered_reactions']}\n"
        f"Fisher reactions: raw p < 0.05 = {counts['fisher_raw_p_lt_0_05']}"
        + (f"; BH p < 0.05 = {counts['fisher_bh_p_lt_0_05']}" if reaction_filter == "bh" else "") + "\n"
        f"Reporter-like pathways: corrected p < 0.05 = {counts['reporter_corrected_p_lt_0_05']}\n", encoding="utf-8")
    _write_info(output, status="complete")
    ctx.log(f"Expression-only results: {output}")
    return {"samples": len(samples), "reactions": len(matrix), "solver": solver, "case_label": case,
            "control_label": control, "output": output, "fisher_raw": counts["fisher_raw_p_lt_0_05"],
            "reporter_corrected": counts["reporter_corrected_p_lt_0_05"], "summary": output / "summary.txt",
            "reaction_filter": reaction_filter,
            "plots": output / "figures"}


def run_target_zeroing(step2: dict, metadata_path, baseline_info: dict, targets_path,
                       ctx: RunContext | None = None, reaction_filter: str | None = None,
                       workers: int | None = None) -> dict:
    ctx = ctx or RunContext()
    reaction_filter = _check_filter(reaction_filter or baseline_info.get("reaction_filter") or "raw")
    import pandas as pd
    baseline_dir = Path(baseline_info.get("output") or baseline_info["path"])
    control = baseline_info["control_label"]
    check = inspect_targets(targets_path, step2, metadata_path, control)
    if check["problems"]:
        raise InputError(" ".join(check["problems"]))
    groups = _metadata_groups(metadata_path)
    samples = list(groups)
    case = next(label for label in dict.fromkeys(groups.values()) if label != control)
    case_samples = [s for s in samples if groups[s] != control]
    output = _next_run_dir(Path(ctx.results_root) / "target_zeroed")
    _write_info(output, kind="target_zeroed", status="running", solver=baseline_info["solver"], case_label=case,
                control_label=control, baseline=str(baseline_dir), targets_path=str(targets_path), simulated=True)
    try:
        _report(ctx, "zeroing", 0, 1)
        ctx.log(f"Set {check['pairs']} listed case sample-gene values to 0; control expression is unchanged.")
        _sleep(ctx, 0.8)
        ctx.log("Zeroing quality control: passed.")
        _report(ctx, "zeroing", 1, 1)
        _report(ctx, "score", 0, 1)
        ctx.log("Scoring the zeroed expression with COBAMP...")
        _sleep(ctx, 0.8)
        _report(ctx, "score", 1, 1)
        ctx.log(f"Solving iMAT for {len(case_samples)} case samples; reusing {len(samples) - len(case_samples)} control vectors.")
        _simulate_imat(ctx, case_samples)
        _report(ctx, "statistics", 0, 1)
        ctx.log("Running reaction-level Fisher tests...")
        before = pd.read_csv(baseline_dir / "reaction_activity_matrix.tsv", sep="\t", index_col=0)
        matrix, fisher, reporter = _fake_statistics(output, samples, groups, control,
                                                    seed=len(samples) * 7 + 3, shift=0.04,
                                                    reaction_filter=reaction_filter)
        ctx.log("Running the reporter-like Python method (1,000 permutations)...")
        _sleep(ctx, 0.8)
        _report(ctx, "statistics", 1, 1)
    except Cancelled:
        _write_info(output, status="cancelled")
        raise
    for s in samples:
        if groups[s] == control:
            matrix[s] = before[s]
    gained = ((before == 0) & (matrix == 1)).sum(axis=0)
    lost = ((before == 1) & (matrix == 0)).sum(axis=0)
    _write_tsv(output / "sample_reaction_changes.tsv",
               ["sample_id", "group", "active_before", "active_after", "reactions_gained", "reactions_lost"],
               [[s, groups[s], int(before[s].sum()), int(matrix[s].sum()), int(gained[s]), int(lost[s])] for s in samples])
    with _open_text(Path(targets_path)) as stream:
        rows = [r for r in csv.reader(stream, delimiter="\t") if r]
    _write_tsv(output / "targets_used.tsv", rows[0], rows[1:])
    _write_tsv(output / "zeroing_qc.tsv", ["target_pairs", "changed_cells", "control_cells_changed", "passed"],
               [[check["pairs"], check["pairs"], 0, True]])
    changed = int((matrix[case_samples] != before[case_samples]).any(axis=1).sum())
    metrics = {"case_group": case, "control_group": control, "solver": baseline_info["solver"],
               "samples": len(samples), "control_samples": len(samples) - len(case_samples),
               "case_samples": len(case_samples), "target_pairs": check["pairs"],
               "changed_expression_cells": check["pairs"], "control_expression_cells_changed": 0,
               "control_reaction_cells_changed": 0, "case_reactions_changed_in_any_sample": changed,
               "fisher_raw_p_lt_0_05": int((fisher.p_value < 0.05).sum()),
               "fisher_bh_p_lt_0_05": int((fisher.p_adjusted_bh < 0.05).sum()),
               "reporter_corrected_p_lt_0_05": int((reporter.reporter_p_corrected < 0.05).sum()),
               "reporter_bh_p_lt_0_05": int((reporter.reporter_p_adjusted_bh < 0.05).sum()),
               "reaction_filter": reaction_filter,
               "altered_reactions": int(((fisher.p_adjusted_bh if reaction_filter == "bh" else fisher.p_value) < 0.05).sum())}
    _write_tsv(output / "analysis_summary.tsv", list(metrics), [list(metrics.values())])
    (output / "summary.txt").write_text(
        "Target-zeroed iMAT analysis summary (SIMULATED by the GUI fake backend)\n"
        f"Case group: {case}; control group: {control}; controls: {metrics['control_samples']}; cases: {metrics['case_samples']}\n"
        f"Solver: {metrics['solver']}; baseline: {baseline_dir}\n"
        f"Target pairs: {metrics['target_pairs']}; expression cells changed to 0: {metrics['changed_expression_cells']}\n"
        "Control expression cells changed: 0; control reaction cells changed: 0\n"
        f"Reactions changed in at least one case: {changed}\n", encoding="utf-8")
    _write_info(output, status="complete")
    return dict(metrics, output=output, summary=output / "summary.txt")


# --------------------------------------------------------------------------- run listing

TABLES = {
    "sample_groups": "sample_groups.tsv", "sample_summary": "sample_summary.tsv",
    "matrix": "reaction_activity_matrix.tsv", "fisher": "statistics/fisher_all_reactions.tsv",
    "reporter": "reporter/reporter_like_all_pathways.tsv", "analysis_summary": "analysis_summary.tsv",
    "targets_used": "targets_used.tsv", "zeroing_qc": "zeroing_qc.tsv",
    "sample_reaction_changes": "sample_reaction_changes.tsv",
}


def _analysis(path: Path) -> dict | None:
    if not path.is_file():
        return None
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if not rows:
        return None
    out = {}
    for key, value in rows[0].items():
        try:
            number = float(value)
            out[key] = int(number) if number.is_integer() and "." not in value else number
        except (TypeError, ValueError):
            out[key] = value
    return out


def _describe(path: Path, tables: bool = False) -> dict:
    info = json.loads((path / RUN_INFO).read_text(encoding="utf-8")) if (path / RUN_INFO).is_file() else {}
    summary = path / "summary.txt"
    analysis = _analysis(path / "analysis_summary.tsv")
    status = info.get("status", "complete" if summary.is_file() else "incomplete")
    entry = {"kind": path.parent.name, "path": path,
             "created": info.get("created") or datetime.fromtimestamp(path.stat().st_mtime).isoformat(timespec="seconds"),
             "complete": summary.is_file() and status == "complete",
             "summary_text": summary.read_text(encoding="utf-8") if summary.is_file() else None,
             "analysis": analysis,
             "figures": sorted((path / "figures").glob("*.png")) if (path / "figures").is_dir() else [],
             "case_label": info.get("case_label") or (analysis or {}).get("case_group"),
             "control_label": info.get("control_label") or (analysis or {}).get("control_group"),
             "solver": info.get("solver") or (analysis or {}).get("solver"), "status": status}
    for key in ("step2", "metadata_path", "targets_path", "baseline"):
        if key in info:
            entry[key] = info[key]
    if tables:
        entry["tables"] = {name: path / rel for name, rel in TABLES.items() if (path / rel).is_file()}
    return entry


def list_runs(results_root=None) -> list[dict]:
    root = Path(results_root) if results_root is not None else RESULTS
    runs = []
    for kind in RUN_KINDS:
        if (root / kind).is_dir():
            runs.extend(_describe(p) for p in (root / kind).glob("run_*") if p.is_dir())
    return sorted(runs, key=lambda r: (r["created"], str(r["path"])), reverse=True)


def load_run(path) -> dict:
    path = Path(path)
    if not path.is_dir():
        raise InputError(f"Run folder not found: {path}")
    return _describe(path, tables=True)
