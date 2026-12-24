"""Where the tool reads its bundled files and writes its state (standard library only).

Normal folder install: everything lives in the tool folder; results go to <folder>/results.
Frozen install (AppImage, IMAT_FROZEN=1): the tool folder is read-only. AppRun sets
IMAT_HOME (default ~/imat_tool_results) and every run, upload, NiceGUI file and cache
is written there instead. IMAT_HOME can also be set by hand for a normal install.
"""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FROZEN = os.environ.get("IMAT_FROZEN") == "1"


def _state_root() -> Path:
    home = os.environ.get("IMAT_HOME")
    if home:
        return Path(home).expanduser().resolve()
    if FROZEN:
        return (Path.home() / "imat_tool_results").resolve()
    return ROOT / "results"


# Results (step2/, expression_only/, target_zeroed/), uploads/ and .cache/ live here.
RESULTS = _state_root()
CACHE = RESULTS / ".cache"
