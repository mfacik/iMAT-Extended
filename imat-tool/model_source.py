"""Which SBML model an analysis uses, and reading it safely (standard library + lazy cobra/pandas).

Default: the bundled, SHA-256-verified Human-GEM 1.12.0 with its committed reaction/gene index
(reference/model_index.tsv.gz). Nothing about the default changes.

Custom: set IMAT_MODEL to another SBML file (e.g. a newer Human-GEM release; the GUI does this
on the Solver step). The file is not verified. Its reaction/gene index is derived from the model
with the same rule that produced the committed index (rows sorted by reaction id; subsystems =
sorted SBML group names joined by ';'; gene_ids = sorted gene ids joined by ';') and cached under
<results>/.cache/model_index/. Checkpoints of a custom model carry the model's SHA-256, so
results of different models are never mixed.

The SBML text is read by Python and handed to libsbml as a string: libsbml opens file paths with
the Windows ANSI code page and fails on folders with characters such as ş, ı, ü, ğ, İ.
"""
from __future__ import annotations

import gzip
import hashlib
import os
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DEFAULT_MODEL = ROOT / "model" / "Human-GEM-1.12.0.xml"
DEFAULT_INDEX = ROOT / "reference" / "model_index.tsv.gz"
DEFAULT_NAME = "Human-GEM 1.12.0"
ENV = "IMAT_MODEL"
INDEX_COLUMNS = ["reaction_id", "subsystems", "gene_ids"]


class ModelError(RuntimeError, ValueError):
    """A model problem explained for the user (shown in the GUI and the terminal; caught as either type)."""


def _clean(raw: str) -> str:
    return raw.strip().strip('"').strip("'").strip()


def model_path() -> Path:
    """The selected model file: IMAT_MODEL when set, else the bundled Human-GEM 1.12.0."""
    raw = _clean(os.environ.get(ENV, ""))
    return Path(raw).expanduser() if raw else DEFAULT_MODEL


@lru_cache(maxsize=8)
def _sha256(path: str, size: int, mtime: float) -> str:  # size/mtime: re-hash when the file changes
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def file_sha256(path: Path) -> str:
    stat = path.stat()
    return _sha256(str(path), stat.st_size, stat.st_mtime)


def is_default(path: Path | None = None) -> bool:
    """True for the bundled Human-GEM 1.12.0, including an identical copy elsewhere."""
    from model_validation import EXPECTED_SHA256
    path = model_path() if path is None else path
    try:
        if path.resolve() == DEFAULT_MODEL.resolve():
            return True
        return path.is_file() and file_sha256(path) == EXPECTED_SHA256
    except OSError:
        return False


def check_file(path: Path) -> None:
    """Clear messages for a missing/unreadable/empty model file."""
    if not path.exists():
        raise ModelError(f"The model file was not found: {path}. Check the path, or choose the bundled "
                         f"{DEFAULT_NAME} model.")
    if not path.is_file():
        raise ModelError(f"The model path is a folder, not an SBML file: {path}")
    try:
        with path.open("rb") as stream:
            head = stream.read(4096)
    except OSError as exc:
        raise ModelError(f"The model file could not be opened ({exc.strerror or exc}): {path}. "
                         "Check that it is not open in another program and that you may read it.") from exc
    if not head.strip():
        raise ModelError(f"The model file is empty: {path}")


def verify_selected(path: Path | None = None) -> Path:
    """Default model: the original SHA-256 check (unchanged). Custom model: file checks only."""
    path = model_path() if path is None else path
    if path.resolve() == DEFAULT_MODEL.resolve():
        from model_validation import verify_model
        verify_model(DEFAULT_MODEL)
    else:
        check_file(path)
    return path


def describe(path: Path | None = None) -> dict:
    """What the run records in run_info.json and shows in the GUI."""
    path = model_path() if path is None else path
    default = is_default(path)
    record = {"name": DEFAULT_NAME if default else path.name, "path": str(path), "default": default}
    try:
        record["sha256"] = file_sha256(path)
    except OSError:
        record["sha256"] = None
    return record


def _non_ascii(text: str) -> bool:
    return any(ord(char) > 127 for char in text)


def _explain(exc: BaseException, path: Path) -> str:
    """Turn a cobra/libsbml/solver failure into a message that names the real cause."""
    cause = exc.__cause__ or exc.__context__ or exc
    module = type(cause).__module__ or ""
    text = str(cause).strip() or type(cause).__name__
    if "gurobi" in module.lower() or "gurobi" in text.lower():
        hint = ""
        license_file = os.environ.get("GRB_LICENSE_FILE", "")
        if _non_ascii(license_file) or _non_ascii(str(Path.home())):
            hint = (" Your user folder or license path contains non-English characters; Gurobi may not read "
                    "a license there. Copy gurobi.lic to a plain folder such as C:\\gurobi\\gurobi.lic and "
                    "choose it under 'Gurobi with a license file'.")
        return (f"Gurobi could not start while loading the model ({text}). The model file itself is fine. "
                "Check your Gurobi license on the Solver step, or choose GLPK." + hint)
    return (f"The model file could not be read as an SBML model: {path.name} ({type(cause).__name__}: {text}). "
            "Make sure it is a valid SBML (.xml) file, for example a Human-GEM release from "
            "https://github.com/SysBioChalmers/Human-GEM.")


def read_sbml(path: Path | None = None):
    """cobra.io.read_sbml_model for this file, without libsbml's file-path handling."""
    import cobra
    path = verify_selected(path)
    try:
        data = path.read_bytes()
    except OSError as exc:
        raise ModelError(f"The model file could not be read ({exc.strerror or exc}): {path}") from exc
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ModelError(f"The model file is not UTF-8 text, so it is not an SBML file: {path}") from exc
    if "<sbml" not in text[:20000]:
        raise ModelError(f"The file does not look like an SBML model (no <sbml> element): {path}")
    try:
        model = cobra.io.read_sbml_model(text)
    except Exception as exc:  # noqa: BLE001 - re-raised with the real cause named
        raise ModelError(_explain(exc, path)) from exc
    if not len(model.reactions):
        raise ModelError(f"The model has no reactions: {path}")
    return model


def inspect_model(raw_path: str) -> dict:
    """GUI check of a custom model: read it once, build its index; never raises (message for the user)."""
    raw = _clean(raw_path or "")
    if not raw:
        return {"ok": False, "message": "Type the location of an SBML model file (.xml) first."}
    path = Path(raw).expanduser()
    try:
        path = path.resolve()
        import cobra
        cobra.Configuration().solver = "glpk"  # checking a file must not depend on a Gurobi license
        model = read_sbml(path)
        missing = []
        if not is_default(path):
            from pipeline_common import ESSENTIAL_BOUNDS
            missing = [rid for rid in ESSENTIAL_BOUNDS if rid not in model.reactions]
        if missing:
            return {"ok": False, "path": str(path),
                    "message": f"This model lacks reactions whose bounds the iMAT method fixes ({', '.join(missing)}). "
                               "Use a Human-GEM release that contains them."}
        rows = build_index_rows(model)
        if not is_default(path):
            from app_paths import CACHE
            target = CACHE / "model_index" / f"{file_sha256(path)[:20]}.tsv.gz"
            if not target.is_file():
                write_index(rows, target)
        genes = {gene for _, _, ids in rows for gene in ids.split(";") if gene}
        name = DEFAULT_NAME if is_default(path) else path.name
        return {"ok": True, "path": str(path), "name": name, "reactions": len(rows), "genes": len(genes),
                "message": f"{name}: {len(rows):,} reactions, {len(genes):,} genes. It will be used for the next run "
                           "(not verified against the original results)."}
    except ModelError as exc:
        return {"ok": False, "path": str(path), "message": str(exc)}
    except Exception as exc:  # noqa: BLE001 - shown to the user
        return {"ok": False, "path": str(path), "message": f"The model could not be checked: {type(exc).__name__}: {exc}"}


def select(path: str | None) -> None:
    """Use this model for the following runs (None/'' = the bundled default). Worker processes inherit it."""
    if path:
        os.environ[ENV] = str(path)
    else:
        os.environ.pop(ENV, None)


# --------------------------------------------------------------------------- reaction/gene index

def build_index_rows(model) -> list[tuple[str, str, str]]:
    """The committed-index rule; reproduces reference/model_index.tsv.gz exactly for 1.12.0."""
    groups_of: dict[str, list[str]] = {}
    for group in model.groups:
        for member in group.members:
            groups_of.setdefault(member.id, []).append(str(group.name))
    rows = []
    for reaction in model.reactions:
        names = groups_of.get(reaction.id) or ([str(reaction.subsystem)] if reaction.subsystem else [])
        rows.append((reaction.id, ";".join(sorted(names)), ";".join(sorted(gene.id for gene in reaction.genes))))
    return sorted(rows)


def write_index(rows, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with gzip.open(temporary, "wt", encoding="utf-8", newline="") as stream:
        stream.write("\t".join(INDEX_COLUMNS) + "\n")
        for row in rows:
            stream.write("\t".join(value.replace("\t", " ").replace("\n", " ") for value in row) + "\n")
    temporary.replace(path)


def index_path(path: Path | None = None, log=None) -> Path:
    """Reaction/gene index of the selected model (built once per custom model, then cached)."""
    path = model_path() if path is None else path
    if path.resolve() == DEFAULT_MODEL.resolve():
        return DEFAULT_INDEX
    check_file(path)
    from app_paths import CACHE
    target = CACHE / "model_index" / f"{file_sha256(path)[:20]}.tsv.gz"
    if target.is_file():
        return target
    if log is not None:
        log(f"Reading the custom model {path.name} once to index its reactions and genes...")
    import cobra
    cobra.Configuration().solver = "glpk"  # indexing needs no optimisation; never depends on a license
    write_index(build_index_rows(read_sbml(path)), target)
    return target


def loading_message(solver: str, path: Path | None = None) -> str:
    path = model_path() if path is None else path
    from solver_support import NATIVE_ADAPTERS
    backend = f"GLPK model builder; MILP solver {solver}" if solver in NATIVE_ADAPTERS else solver
    if is_default(path):
        return f"Loading verified Human-GEM model with {backend}..."
    return f"Loading custom model {path.name} (not verified) with {backend}..."


def checkpoint_tag(path: Path | None = None) -> str:
    """'' for the default model (old checkpoints stay valid); the model hash for a custom model."""
    path = model_path() if path is None else path
    return "" if is_default(path) else "|model:" + file_sha256(path)[:20]


def same_model(record: dict | None, path: Path | None = None) -> bool:
    """Was a run (run_info 'model' record; missing = default) made with the selected model?"""
    current = describe(path)
    if not record:
        return bool(current["default"])
    if record.get("default") and current["default"]:
        return True
    return bool(record.get("sha256")) and record.get("sha256") == current["sha256"]
