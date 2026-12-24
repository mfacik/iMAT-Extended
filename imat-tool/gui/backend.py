"""Single switch that decides which backend the GUI talks to.

* ``IMAT_GUI_FAKE=1``  -> ``gui.fake_core`` (simulated runs, no solver, for GUI development)
* otherwise            -> the real ``imat_core`` module at the repository root, if importable;
                          if it cannot be imported the fake is used and ``FAKE_REASON`` says why.

Everything else in ``gui/`` imports ``core`` from here and never imports a backend directly.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

FAKE_REASON: str | None = None
IMPORT_ERROR: str | None = None   # real core requested but not importable -> every page shows an error

if os.environ.get("IMAT_GUI_FAKE", "").strip() == "1":
    from gui import fake_core as core
    FAKE_REASON = "IMAT_GUI_FAKE=1"
else:
    try:
        import imat_core as core  # type: ignore[no-redef]
    except ImportError as exc:
        # Never fall back to simulated results silently: the module stays importable (fake core),
        # but every page renders a hard error instead of the app (see gui.app.blocked()).
        from gui import fake_core as core  # type: ignore[no-redef]
        IMPORT_ERROR = f"{type(exc).__name__}: {exc}"

IS_FAKE = FAKE_REASON is not None

# Where runs are written. The fake writes into its own folder so simulated runs
# never mix with real results (and never disturb a real run's numbering).
# IMAT_GUI_RESULTS overrides the results folder (tests, scratch runs).
import app_paths as _app_paths  # noqa: E402  (stdlib only)

RESULTS_ROOT: Path = (Path(os.environ["IMAT_GUI_RESULTS"]).expanduser().resolve() if os.environ.get("IMAT_GUI_RESULTS")
                      else _app_paths.RESULTS / "gui_fake" if IS_FAKE
                      else Path(getattr(core, "RESULTS", ROOT / "results")))
UPLOADS_ROOT: Path = (RESULTS_ROOT / "uploads") if os.environ.get("IMAT_GUI_RESULTS") else _app_paths.RESULTS / "uploads"
EXAMPLES_ROOT: Path = Path(os.environ.get("IMAT_GUI_EXAMPLES") or ROOT / "example_results")
DEMO_EXPRESSION: Path = ROOT / "demo_data" / "expression_4_control_4_ad.tsv.gz"
DEMO_METADATA: Path = ROOT / "demo_data" / "metadata_4_control_4_ad.tsv"
DEMO_TARGETS: Path = next((p for p in (ROOT / "demo_data" / "targets_4_control_4_ad.tsv",
                                      ROOT / "demo_data" / "sample_gene_targets_example.tsv") if p.is_file()),
                           ROOT / "demo_data" / "sample_gene_targets_example.tsv")


def mock_allowed() -> bool:
    return os.environ.get("IMAT_ALLOW_MOCK", "").strip() == "1"


def probe_gurobi() -> bool:
    """Whether gurobi_status may start a Gurobi environment (IMAT_GUI_NO_GUROBI_PROBE=1 disables)."""
    return os.environ.get("IMAT_GUI_NO_GUROBI_PROBE", "").strip() != "1"


def install_gurobi() -> bool:
    """Install the pinned gurobipy into .venv (one time). The fake backend only simulates it."""
    if IS_FAKE or IMPORT_ERROR:
        return bool(core.install_gurobi_package())
    from bootstrap import install_gurobi_package
    return bool(install_gurobi_package())
