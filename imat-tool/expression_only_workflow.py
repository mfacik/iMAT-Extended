"""Run the expression-only iMAT, statistics, and plots for one cohort."""
from __future__ import annotations

import argparse
import gc
import json
import os
import queue
import re
import subprocess
import sys
import threading
from pathlib import Path

import numpy as np
import pandas as pd

from expression_step import INDEX, MODEL, RESULTS, ROOT
from control_labels import control_candidates
from imat_core import Cancelled, InputError, RunContext, heartbeat, check_solver, ensure_context, write_run_info
from run_guard import register_worker, unregister_worker, worker_preexec
from plots import draw_expression_figures, plot_activity, plot_fisher, plot_reporter, save_plot  # noqa: F401
from pipeline_common import IMAT_FORMULATION, SEED, _bh, load_model, run_fisher, score_reactions, solve_imat_matrix
from reporter_like import run_reporter_like
from resource_manager import run_pool


SAFE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
PROGRESS_LINE = re.compile(r"^(?P<sample>\S+): TROPPO iMAT (?P<done>\d+)/(?P<total>\d+) \((?P<source>[a-z_]+)\)$")


def load_metadata_table(path: Path) -> pd.DataFrame:
    """Read the metadata TSV; raise InputError if it is not a sample_id/group table."""
    path = Path(path)
    if not path.is_file():
        raise InputError(f"Sample metadata not found: {path}")
    try:
        groups = pd.read_csv(path, sep="\t", dtype=str)
    except (OSError, UnicodeDecodeError, pd.errors.ParserError, pd.errors.EmptyDataError) as exc:
        raise InputError(f"Sample metadata could not be read as a tab-separated table: {exc}") from exc
    if groups.columns.tolist() != ["sample_id", "group"]:
        raise InputError("Metadata must have exactly these columns: sample_id, group "
                         f"(found: {', '.join(map(str, groups.columns))})")
    return groups


def _safe_id(value) -> bool:
    return isinstance(value, str) and SAFE_ID.fullmatch(value) is not None


def metadata_problems(groups: pd.DataFrame, samples: list[str] | None, control_label: str | None,
                      require_control: bool = True) -> list[str]:
    """Every metadata problem, in the order the run checks them (empty list = valid)."""
    problems = []
    if groups.sample_id.isna().any():
        problems.append("Metadata sample_id values must be unique and nonempty (empty sample_id found).")
    duplicated = groups.sample_id.dropna()[groups.sample_id.dropna().duplicated()].astype(str).unique().tolist()
    if duplicated:
        problems.append("Metadata sample_id values must be unique and nonempty (duplicates: "
                        + ", ".join(duplicated[:5]) + ").")
    unsafe = [str(value) for value in groups.sample_id.dropna() if not _safe_id(value)]
    if unsafe:
        problems.append("Sample IDs must be safe file names using letters, digits, _, - or . (invalid: "
                        + ", ".join(unsafe[:5]) + ").")
    if groups.group.isna().any() or not groups.group.map(lambda value: isinstance(value, str) and bool(value.strip())).all():
        problems.append("Metadata group values must be nonempty labels.")
    if samples is not None:
        metadata_ids = set(groups.sample_id.dropna())
        missing = [sample for sample in samples if sample not in metadata_ids]
        extra = [str(value) for value in groups.sample_id.dropna() if value not in set(samples)]
        if missing or extra or len(groups) != len(samples):
            detail = []
            if missing:
                detail.append("in expression but not in metadata: " + ", ".join(missing[:5]))
            if extra:
                detail.append("in metadata but not in expression: " + ", ".join(extra[:5]))
            problems.append("Metadata sample IDs must match the expression columns exactly"
                            + (" (" + "; ".join(detail) + ")." if detail else "."))
    labels = groups.group.dropna().drop_duplicates().tolist()
    if control_label is None:
        if require_control:
            candidates = control_candidates([str(label) for label in labels])
            if len(candidates) != 1:
                problems.append("Control group could not be identified uniquely; specify its label.")
                return problems
            control_label = candidates[0]
        elif len(labels) != 2:
            problems.append("Metadata needs one control label and exactly one other case label "
                            f"(found {len(labels)}: {', '.join(map(str, labels))}).")
            return problems
    if control_label is not None:
        case_labels = set(labels) - {control_label}
        if control_label not in labels or len(case_labels) != 1:
            problems.append("Metadata needs one control label and exactly one other case label "
                            f"(control: {control_label}; found: {', '.join(map(str, labels))}).")
    return problems


def read_metadata(path: Path, samples: list[str], control_label: str | None = None) -> pd.DataFrame:
    groups = load_metadata_table(path)
    problems = metadata_problems(groups, samples, control_label)
    if problems:
        raise InputError(problems[0])
    labels = groups.group.drop_duplicates().tolist()
    if control_label is None:
        control_label = control_candidates(labels)[0]
    case_labels = set(labels) - {control_label}
    ordered = groups.set_index("sample_id").loc[samples].reset_index()
    ordered.attrs["case_label"] = next(iter(case_labels))
    ordered.attrs["control_label"] = control_label
    return ordered


def internal_groups(groups: pd.DataFrame) -> pd.DataFrame:
    """Keep the user's labels in metadata; use generic case/control internally."""
    result = groups.copy()
    control_label = groups.attrs["control_label"]
    control_mask = result.group.eq(control_label)
    result.loc[~control_mask, "group"] = "case"
    result.loc[control_mask, "group"] = "control"
    return result


def next_run_dir(results_root: Path | None = None, kind: str = "expression_only") -> Path:
    parent = Path(results_root if results_root is not None else RESULTS) / kind
    parent.mkdir(parents=True, exist_ok=True)
    for number in range(1, 10000):
        path = parent / f"run_{number:03d}"
        if not path.exists():
            path.mkdir()
            return path
    raise RuntimeError(f"Too many {kind} runs.")


def split_samples(samples: list[str], parts: int = 2) -> list[list[str]]:
    """Keep the original order and divide any cohort as evenly as possible.

    parts=2 reproduces the original split (first half / second half); parts=1 keeps
    all samples in one worker. The split never affects results, only memory/time.
    """
    if not samples:
        raise ValueError("At least one sample is required.")
    if len(samples) == 1 or parts <= 1:
        return [samples]
    middle = len(samples) // 2
    return [samples[:middle], samples[middle:]]


def resolve_workers(workers: int | None = None) -> int | None:
    """None means adaptive; an explicit positive integer is a concurrency cap."""
    if workers is None:
        raw = os.environ.get("IMAT_WORKERS", "").strip()
        if raw and raw.lower() not in {"auto", "adaptive"}:
            try:
                workers = int(raw)
            except ValueError as exc:
                raise InputError("IMAT_WORKERS must be auto or a positive integer.") from exc
    if workers is not None and (not isinstance(workers, int) or isinstance(workers, bool) or workers < 1):
        raise InputError("The iMAT worker limit must be a positive integer.")
    return workers


def _run_number(path: Path) -> int:
    try:
        return int(path.name.split("_", 1)[1])
    except (IndexError, ValueError):
        return -1


def previous_checkpoints(current: Path) -> list[Path]:
    """Checkpoint folders of the other runs of the same kind, newest (highest number) first."""
    folders = [path / "checkpoints" for path in current.parent.glob("run_*")
               if path != current and any((path / "checkpoints").glob("*.json"))]
    return sorted(folders, key=lambda folder: _run_number(folder.parent), reverse=True)


def worker(output: Path, part: int, solver: str, reuse: list[Path], parts: int = 2) -> None:
    os.environ["IMAT_SOLVER"] = solver
    worker_groups = output / "worker_sample_groups.tsv"
    groups = pd.read_csv(worker_groups if worker_groups.exists() else output / "sample_groups.tsv", sep="\t")
    samples = split_samples(groups.sample_id.astype(str).tolist(), parts)[part]
    shard_groups = groups.set_index("sample_id").loc[samples].reset_index()
    cutoffs = pd.read_csv(output / "expression_cutoffs.tsv", sep="\t").set_index("metric").value
    scores = pd.read_csv(output / "reaction_scores.tsv", sep="\t", index_col=0,
                         usecols=["reaction_id", *samples])[samples]
    print(f"Starting part {part + 1}: {len(samples)} samples ({samples[0]} ... {samples[-1]})", flush=True)
    model = load_model(solver)
    matrix, summary = solve_imat_matrix(
        scores, shard_groups, model, (float(cutoffs["low_cutoff"]), float(cutoffs["high_cutoff"])),
        output / "checkpoints", reuse, solver=solver, log=lambda line: print(line, flush=True),
    )
    shard_dir = output / "shards"
    matrix.to_csv(shard_dir / f"part_{part}_matrix.tsv", sep="\t")
    summary.to_csv(shard_dir / f"part_{part}_summary.tsv", sep="\t", index=False)
    print(f"Part {part + 1} finished: {len(samples)} sample vectors", flush=True)


def _stop(processes: list[subprocess.Popen]) -> None:
    for process in processes:
        if process.poll() is None:
            process.terminate()
    for process in processes:
        try:
            process.wait(timeout=15)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()
        unregister_worker(process)


def adaptive_worker(output: Path, solver: str, reuse: list[Path]) -> None:
    """Persistent subprocess; each stdin line assigns one sample index."""
    from cobra.util.array import create_stoichiometric_matrix
    os.environ["IMAT_SOLVER"] = solver
    shard_dir = output / "shards"
    with (shard_dir / "pool_manifest.json").open(encoding="utf-8") as stream:
        manifest = json.load(stream)
    groups = pd.read_csv(output / "worker_sample_groups.tsv", sep="\t", dtype={"sample_id": str})
    samples = manifest["samples"]
    groups = groups.set_index("sample_id").loc[samples].reset_index()
    score_array = np.load(shard_dir / "pool_scores.npy", mmap_mode="r")
    cutoffs = pd.read_csv(output / "expression_cutoffs.tsv", sep="\t").set_index("metric").value
    model = load_model(solver)
    stoichiometry = (None if solver == "MOCK" else create_stoichiometric_matrix(
        model, array_type="dense", dtype=np.float64))
    print("\nIMAT_POOL_READY", flush=True)
    for line in sys.stdin:
        task = int(line.strip())
        sample = samples[task]
        print(f"{sample}: starting iMAT sample", flush=True)
        scores = pd.DataFrame({sample: score_array[task]}, index=manifest["reaction_ids"])
        matrix, summary = solve_imat_matrix(
            scores, groups.iloc[[task]], model,
            (float(cutoffs["low_cutoff"]), float(cutoffs["high_cutoff"])),
            output / "checkpoints", reuse, solver=solver,
            log=lambda message: print(message, flush=True), stoichiometry=stoichiometry)
        matrix.to_csv(shard_dir / f"part_{task}_matrix.tsv", sep="\t")
        summary.to_csv(shard_dir / f"part_{task}_summary.tsv", sep="\t", index=False)
        print(f"\nIMAT_POOL_DONE {task}", flush=True)


def solve_two_parts(output: Path, groups: pd.DataFrame, solver: str,
                    reuse_from: Path | None = None,
                    ctx: RunContext | None = None,
                    workers: int | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Solve independent samples using adaptive persistent workers (legacy API name)."""
    ctx = ensure_context(ctx)
    workers = resolve_workers(workers)
    samples = groups.sample_id.astype(str).tolist()
    if not samples or len(set(samples)) != len(samples):
        raise InputError("iMAT requires unique, nonempty sample IDs.")
    shard_dir = output / "shards"
    shard_dir.mkdir()
    reuse = ([Path(reuse_from)] if reuse_from is not None else []) + previous_checkpoints(output)
    if reuse:
        ctx.log(f"Matching prior checkpoints may be reused from: {', '.join(str(path) for path in reuse[:3])}"
                + (f" and {len(reuse) - 3} more" if len(reuse) > 3 else ""))
    # Parse the TSV once using the original pandas reader; workers share a read-only
    # sample-major array, so 100+ sample cohorts do not duplicate all scores per worker.
    scores = pd.read_csv(output / "reaction_scores.tsv", sep="\t", index_col=0,
                         usecols=["reaction_id", *samples])[samples]
    np.save(shard_dir / "pool_scores.npy", np.ascontiguousarray(scores.to_numpy(dtype=np.float64).T))
    with (shard_dir / "pool_manifest.json").open("w", encoding="utf-8") as stream:
        json.dump({"samples": samples, "reaction_ids": scores.index.astype(str).tolist()}, stream)
    del scores
    # Always write the actual internal groups used by this pool.
    groups.to_csv(output / "worker_sample_groups.tsv", sep="\t", index=False)

    def command(number):
        return [sys.executable, "-u", "-B", str(Path(__file__).resolve()),
                "--pool-worker", str(output), solver, *(str(path) for path in reuse)]

    try:
        result = run_pool(len(samples), command, solver=solver, requested=workers, cwd=ROOT, ctx=ctx,
                        register=register_worker, unregister=unregister_worker, preexec=worker_preexec)
    except BaseException as exc:
        for leftover in (output / "checkpoints").glob("*.json.tmp"):
            leftover.unlink()
        if isinstance(exc, (Cancelled, KeyboardInterrupt)):
            ctx.log(f"iMAT stopped; finished checkpoints were kept in {output / 'checkpoints'}")
        raise
    matrices = [pd.read_csv(shard_dir / f"part_{i}_matrix.tsv", sep="\t", index_col=0)
                for i in range(len(samples))]
    summaries = [pd.read_csv(shard_dir / f"part_{i}_summary.tsv", sep="\t", dtype={"sample_id": str})
                 for i in range(len(samples))]
    reaction_ids = matrices[0].index
    if any(not matrix.index.equals(reaction_ids) for matrix in matrices):
        raise RuntimeError("Worker reaction orders differ.")
    if any(matrix.columns.tolist() != [sample] for matrix, sample in zip(matrices, samples)):
        raise RuntimeError("Worker sample assignment differs from planned order.")
    matrix = pd.concat(matrices, axis=1).loc[:, samples]
    raw_summary = pd.concat(summaries, ignore_index=True)
    if raw_summary.sample_id.duplicated().any() or set(raw_summary.sample_id) != set(samples):
        raise RuntimeError("Duplicate or missing iMAT sample summary.")
    summary = raw_summary.set_index("sample_id").reindex(samples).rename_axis("sample_id").reset_index()
    if (not summary.troppo_status.eq("optimal").all()
            or not summary.solver.eq(solver).all()
            or not summary.active_reactions.eq(matrix.sum(axis=0).to_numpy()).all()):
        raise RuntimeError("Merged iMAT summaries do not match the reaction matrix.")
    matrix.index.name = "reaction_id"
    peak = result.peak_workers
    summary.attrs["peak_workers"] = peak
    write_run_info(output, imat_formulation=IMAT_FORMULATION, worker_limit=workers, peak_workers=peak, solver_threads=result.policy.threads,
                   resource_policy={"max_workers": result.policy.max_workers,
                                    "estimated_worker_bytes": result.policy.estimated_bytes,
                                    "reserve_bytes": result.policy.reserve_bytes,
                                    "cpu_target": result.policy.cpu_target})
    summary.attrs["worker_limit"] = workers
    (shard_dir / "pool_scores.npy").unlink()  # all subprocesses have exited
    ctx.log(f"Adaptive iMAT finished; peak concurrent workers: {peak}")
    return matrix, summary


def model_reaction_count() -> int:
    """Reactions in the selected model (13070 for the bundled Human-GEM 1.12.0)."""
    from model_source import index_path
    index = index_path()
    return 13070 if index == INDEX else len(pd.read_csv(index, sep="\t", compression="gzip", usecols=["reaction_id"]))


def reaction_subsystems(path: Path) -> None:
    from model_source import index_path
    index_file = index_path()
    index = pd.read_csv(index_file, sep="\t", compression="gzip")
    annotation = index.assign(SUBSYSTEM=index.subsystems.str.split(";"))[["reaction_id", "SUBSYSTEM"]].explode("SUBSYSTEM")
    if index_file == INDEX and len(annotation) != 13071:
        raise ValueError("Unexpected Human-GEM reaction-subsystem index.")
    annotation.to_csv(path, sep="\t", index=False)


FISHER_REPORTER_COLUMNS = ["reaction_id", "case_present", "case_absent", "control_present",
                           "control_absent", "odds_ratio", "p_value"]


REACTION_FILTERS = ("raw", "bh")


def check_reaction_filter(reaction_filter: str | None) -> str:
    value = "raw" if reaction_filter is None else str(reaction_filter).strip().lower()
    if value not in REACTION_FILTERS:
        raise InputError("reaction_filter must be 'raw' (recommended) or 'bh'.")
    return value


def reporter_input(fisher: pd.DataFrame, reaction_filter: str) -> pd.DataFrame:
    """Fisher rows handed to reporter-like: all rows (raw; reporter keeps p < 0.05)
    or only rows with BH-adjusted p < 0.05 (bh)."""
    if reaction_filter == "bh":
        fisher = fisher.loc[fisher.p_adjusted_bh.lt(0.05)]
    return fisher[FISHER_REPORTER_COLUMNS]


def write_statistics(output: Path, matrix: pd.DataFrame, groups: pd.DataFrame,
                     ctx: RunContext | None = None,
                     reaction_filter: str = "raw") -> tuple[pd.DataFrame, pd.DataFrame]:
    """Write Fisher and Python reporter-like outputs for either stage (groups use case/control)."""
    ctx = ensure_context(ctx)
    reaction_filter = check_reaction_filter(reaction_filter)
    (output / "statistics").mkdir(exist_ok=True)
    (output / "reporter").mkdir(exist_ok=True)
    ctx.check_cancel()
    ctx.report("statistics", 0, 2)
    ctx.log("Running reaction-level Fisher tests...")
    fisher = run_fisher(matrix, groups)
    case = groups.loc[groups.group.eq("case"), "sample_id"].tolist()
    control = groups.loc[groups.group.eq("control"), "sample_id"].tolist()
    fisher["case_minus_control_activity"] = (
        matrix[case].mean(axis=1) - matrix[control].mean(axis=1)
    ).reindex(fisher.reaction_id).to_numpy()
    fisher.to_csv(output / "statistics" / "fisher_all_reactions.tsv", sep="\t", index=False)
    reporter_source = output / "statistics" / "fisher_for_reporter.tsv"
    selected = reporter_input(fisher, reaction_filter)
    selected.to_csv(reporter_source, sep="\t", index=False)
    altered = int(selected.p_value.lt(0.05).sum())
    rule = "BH-adjusted p < 0.05" if reaction_filter == "bh" else "raw p < 0.05"
    ctx.log(f"Altered reactions for reporter-like (Fisher {rule}): {altered}")
    if altered == 0:
        ctx.log(f"No reaction has Fisher {rule}; the reporter-like table will be empty.")
    annotation = output / "reaction_subsystem.tsv"
    reaction_subsystems(annotation)
    ctx.report("statistics", 1, 2)
    ctx.check_cancel()

    ctx.log("Running the reporter-like Python method (1,000 permutations)...")
    run_reporter_like(reporter_source, annotation, output / "reporter", SEED, reaction_filter)
    reporter = reporter_table(output)
    reporter.to_csv(output / "reporter" / "reporter_like_all_pathways.tsv", sep="\t", index=False)
    undefined = int(reporter.reporter_p_corrected.isna().sum())
    if undefined:
        distinct = selected.loc[selected.p_value.lt(0.05), "p_value"].nunique()
        ctx.log(f"Warning: {undefined} of {len(reporter)} reporter-like subsystems have no defined corrected "
                f"p-value. The altered reactions have {distinct} distinct Fisher p-value(s), so permuting them "
                "cannot change any subsystem score. Use more samples per group for a pathway-level test.")
    ctx.report("statistics", 2, 2)
    return fisher, reporter


def reporter_table(output: Path) -> pd.DataFrame:
    """reporter/reporter_like.tsv with readable column names and BH over the defined corrected p-values."""
    archived = pd.read_csv(output / "reporter" / "reporter_like.tsv", sep="\t")
    reporter = archived.rename(columns={
        "SUBSYSTEM": "subsystem", "freq": "reaction_count", "zsum": "z_sum",
        "p_path": "reporter_score", "uncorrected_pvalue_path": "reporter_p_uncorrected",
        "mean_correction": "permutation_mean", "sd_correction": "permutation_sd",
        "p_path_corrected": "reporter_score_corrected", "pvalue_path_corrected": "reporter_p_corrected",
    })
    for column in reporter.columns.difference(["subsystem"]):
        reporter[column] = pd.to_numeric(reporter[column], errors="coerce")
    reporter["reporter_p_adjusted_bh"] = np.nan
    finite = reporter.reporter_p_corrected.notna()
    if finite.any():
        reporter.loc[finite, "reporter_p_adjusted_bh"] = _bh(
            reporter.loc[finite, "reporter_p_corrected"].to_numpy(dtype=float))
    return reporter


def reporter_input_count(output: Path) -> int:
    """Number of altered reactions handed to reporter-like (rows with p < 0.05 in its input)."""
    source = pd.read_csv(output / "statistics" / "fisher_for_reporter.tsv", sep="\t", usecols=["p_value"])
    return int(pd.to_numeric(source.p_value, errors="coerce").lt(0.05).sum())


def headline_counts(fisher: pd.DataFrame, reporter: pd.DataFrame, reaction_filter: str) -> dict[str, object]:
    """Headline numbers: raw-based; BH reaction count only when reaction_filter == "bh"."""
    counts: dict[str, object] = {"reaction_filter": reaction_filter,
                                 "fisher_raw_p_lt_0_05": int(fisher.p_value.lt(0.05).sum())}
    if reaction_filter == "bh":
        counts["fisher_bh_p_lt_0_05"] = int(fisher.p_adjusted_bh.lt(0.05).sum())
    counts["reporter_corrected_p_lt_0_05"] = int(reporter.reporter_p_corrected.lt(0.05).sum())
    counts["reporter_corrected_p_undefined"] = int(reporter.reporter_p_corrected.isna().sum())
    return counts


def headline_lines(counts: dict[str, object], case_label: str, control_label: str) -> str:
    bh = counts["reaction_filter"] == "bh"
    return (f"Fisher reactions ({case_label} versus {control_label}): raw p < 0.05 = {counts['fisher_raw_p_lt_0_05']}"
            + (f"; BH-adjusted p < 0.05 = {counts['fisher_bh_p_lt_0_05']}" if bh else "")
            + "\nReporter-like input: reactions with "
            + ("BH-adjusted p < 0.05 (optional, not recommended)" if bh else "raw p < 0.05")
            + f"\nReporter-like pathways: corrected p < 0.05 = {counts['reporter_corrected_p_lt_0_05']}\n"
            + (f"Reporter-like pathways with an undefined corrected p: {counts['reporter_corrected_p_undefined']} "
               "(every altered reaction had the same Fisher p-value, so permutation cannot test them; "
               "this is a sample-size limit, not a negative result)\n"
               if counts.get("reporter_corrected_p_undefined") else ""))


def info_counts(counts: dict[str, object]) -> dict[str, object]:
    """Short keys used by the CLI/GUI info dicts."""
    result = {"reaction_filter": counts["reaction_filter"], "fisher_raw": counts["fisher_raw_p_lt_0_05"],
              "reporter_corrected": counts["reporter_corrected_p_lt_0_05"]}
    if "fisher_bh_p_lt_0_05" in counts:
        result["fisher_bh"] = counts["fisher_bh_p_lt_0_05"]
    return result


def step2_record(step2: dict) -> dict:
    return {key: str(step2[key]) for key in ("output", "mapped_file", "cutoff_file", "protein_file")
            if key in step2}


def run_expression_only(step2: dict[str, object], metadata_path: Path, solver: str,
                        control_label: str | None = None,
                        ctx: RunContext | None = None, reaction_filter: str = "raw",
                        workers: int | None = None) -> tuple[Path, dict[str, object]]:
    """Use current pipeline functions for the baseline expression-only branch."""
    ctx = ensure_context(ctx)
    solver = check_solver(solver)
    reaction_filter = check_reaction_filter(reaction_filter)
    workers = resolve_workers(workers)
    from model_source import DEFAULT_MODEL, check_file, describe, model_path
    selected = model_path()
    if selected.resolve() == DEFAULT_MODEL.resolve():
        if not MODEL.is_file():
            raise FileNotFoundError(f"Human-GEM SBML model is missing: {MODEL}")
    else:
        check_file(selected)
    mapped = pd.read_csv(step2["mapped_file"], sep="\t", index_col=0)
    cutoffs = pd.read_csv(step2["cutoff_file"], sep="\t").set_index("metric").value
    low, high = float(cutoffs["low_cutoff"]), float(cutoffs["high_cutoff"])
    source_groups = read_metadata(Path(metadata_path), mapped.columns.astype(str).tolist(), control_label)
    case_label = source_groups.attrs["case_label"]
    control_label = source_groups.attrs["control_label"]
    groups = internal_groups(source_groups)
    ctx.check_cancel()
    output = next_run_dir(ctx.results_root, "expression_only")
    write_run_info(output, kind="expression_only", status="running", solver=solver,
                   imat_formulation=IMAT_FORMULATION,
                   case_label=case_label, control_label=control_label, reaction_filter=reaction_filter,
                   metadata_path=str(Path(metadata_path).resolve()), step2=step2_record(step2),
                   model=describe(selected))
    try:
        with heartbeat(output):
            info = _expression_only(output, mapped, low, high, source_groups, groups, solver,
                                    case_label, control_label, ctx, reaction_filter, workers)
    except BaseException as exc:
        write_run_info(output, status="cancelled" if isinstance(exc, (Cancelled, KeyboardInterrupt)) else "failed",
                       error=str(exc))
        raise
    write_run_info(output, status="complete")
    return output, info


def _expression_only(output: Path, mapped: pd.DataFrame, low: float, high: float,
                     source_groups: pd.DataFrame, groups: pd.DataFrame, solver: str,
                     case_label: str, control_label: str, ctx: RunContext,
                     reaction_filter: str = "raw", workers: int | None = None) -> dict[str, object]:
    (output / "vectors").mkdir()
    (output / "statistics").mkdir()
    (output / "reporter").mkdir()
    (output / "figures").mkdir()
    source_groups.to_csv(output / "sample_groups.tsv", sep="\t", index=False)
    groups.to_csv(output / "worker_sample_groups.tsv", sep="\t", index=False)
    pd.DataFrame({"metric": ["low_cutoff", "high_cutoff"], "value": [low, high]}).to_csv(
        output / "expression_cutoffs.tsv", sep="\t", index=False)
    from model_source import loading_message
    ctx.log(loading_message(solver))
    model = load_model(solver)
    ctx.check_cancel()
    ctx.log("Scoring gene-reaction rules with COBAMP...")
    ctx.report("score", 0, len(mapped.columns))

    def scored(done: int, total: int) -> None:
        ctx.report("score", done, total)
        ctx.check_cancel()

    scores = score_reactions(mapped, model, scored)
    scores.to_csv(output / "reaction_scores.tsv", sep="\t", index_label="reaction_id")
    del model, scores
    gc.collect()
    ctx.log(f"Solving iMAT for {len(groups)} samples...")
    matrix, summary = solve_two_parts(output, groups, solver, ctx=ctx, workers=workers)
    if matrix.shape != (model_reaction_count(), len(groups)) or not matrix.isin([0, 1]).all().all():
        raise RuntimeError("iMAT reaction matrix dimensions or values are invalid.")
    for sample in matrix.columns:
        vector = matrix[[sample]].rename(columns={sample: "active"})
        vector.to_csv(output / "vectors" / f"{sample}.tsv.gz", sep="\t", index_label="reaction_id", compression="gzip")
    matrix.to_csv(output / "reaction_activity_matrix.tsv", sep="\t")
    display_summary = summary.copy()
    display_summary["group"] = display_summary.sample_id.map(source_groups.set_index("sample_id").group)
    display_summary.to_csv(output / "sample_summary.tsv", sep="\t", index=False)
    ctx.log(f"Saved {len(groups)} sample vectors and the {matrix.shape[0]} x {matrix.shape[1]} matrix.")

    fisher, reporter = write_statistics(output, matrix, groups, ctx, reaction_filter)

    ctx.check_cancel()
    ctx.log("Creating three expression-only plots...")
    draw_expression_figures(output / "figures", summary, fisher, reporter, reporter_input_count(output),
                            case_label, control_label, reaction_filter,
                            lambda done, total: ctx.report("plots", done, total))
    counts = {
        "control_group": control_label, "case_group": case_label, "solver": solver,
        "control_samples": int(groups.group.eq("control").sum()),
        "case_samples": int(groups.group.eq("case").sum()),
        "reactions": len(matrix),
        **headline_counts(fisher, reporter, reaction_filter),
    }
    pd.DataFrame([counts]).to_csv(output / "analysis_summary.tsv", sep="\t", index=False)
    (output / "summary.txt").write_text(
        "Expression-only iMAT analysis summary\n"
        f"Control group: {control_label} ({counts['control_samples']}); case group: {case_label} ({counts['case_samples']})\n"
        f"Solver: {solver}; reactions: {len(matrix)}\n"
        + headline_lines(counts, case_label, control_label) +
        "Files: vectors/ (one per sample); reaction_activity_matrix.tsv; sample_summary.tsv; "
        "statistics/fisher_all_reactions.tsv; reporter/reporter_like_all_pathways.tsv; "
        "figures/ (active_reactions.png, fisher_reactions.png, reporter_pathways.png); analysis_summary.tsv.\n",
        encoding="utf-8",
    )
    return {
        "samples": len(groups), "reactions": len(matrix), "solver": solver,
        "case_label": case_label, "control_label": control_label, "output": output,
        **info_counts(counts), "workers": summary.attrs["peak_workers"], "worker_limit": workers,
        "vectors": output / "vectors", "matrix": output / "reaction_activity_matrix.tsv",
        "fisher": output / "statistics" / "fisher_all_reactions.tsv",
        "reporter": output / "reporter" / "reporter_like_all_pathways.tsv",
        "plots": output / "figures",
        "summary": output / "summary.txt",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", nargs=3, metavar=("RUN_DIR", "PART", "SOLVER"))
    parser.add_argument("--pool-worker", nargs=2, metavar=("RUN_DIR", "SOLVER"))
    parser.add_argument("--parts", type=int, default=2, help="number of workers the samples are split into")
    parser.add_argument("reuse", nargs="*", help="checkpoint folders that may be reused, in order")
    args = parser.parse_args()
    if args.pool_worker is not None:
        folder, selected_solver = args.pool_worker
        adaptive_worker(Path(folder), selected_solver, [Path(path) for path in args.reuse])
        sys.exit(0)
    if args.worker is None:
        parser.error("This module is an internal worker; start patient_specific_imat_run.py instead.")
    folder, part_number, selected_solver = args.worker
    worker(Path(folder), int(part_number), selected_solver, [Path(path) for path in args.reuse], args.parts)
