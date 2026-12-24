"""Connect the tool's CPLEX Python runtime to an existing licensed Studio install.

No license keys are collected. IBM's own DOcplex upgrade utility is used.
"""
from __future__ import annotations

import importlib.metadata as metadata
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import threading

_LOCK = threading.Lock()
ROOT = Path(__file__).resolve().parent


def studio_candidates() -> list[str]:
    roots = [Path(v) for k, v in os.environ.items()
             if k.upper().startswith("CPLEX_STUDIO_DIR") and v]
    parents = [Path(os.environ.get("ProgramFiles", r"C:\Program Files")) / "IBM" / "ILOG",
               Path(os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)")) / "IBM" / "ILOG",
               Path("/opt/ibm/ILOG"), Path("/Applications")]
    for parent in parents:
        try:
            roots.extend(sorted(parent.glob("CPLEX_Studio*"), reverse=True))
            roots.extend(sorted(parent.glob("CPLEX Studio*"), reverse=True))
        except OSError:
            pass
    return list(dict.fromkeys(str(p.resolve()) for p in roots if (p / "cplex" / "bin").is_dir()))


def validate_studio(folder: str, version: str) -> Path:
    if not folder.strip():
        raise ValueError("Select the CPLEX Studio installation folder.")
    root = Path(folder).expanduser().resolve()
    parts = re.match(r"^(\d+)\.(\d+)\.(\d+)", version)
    if not parts:
        raise ValueError(f"Cannot determine the CPLEX Python API version: {version}")
    token = "".join(parts.groups())
    names = (f"cplex{token}.dll", f"libcplex{token}.so", f"libcplex{token}.dylib")
    directory = root / "cplex" / "bin"
    if not directory.is_dir():
        raise ValueError("Select the Studio root containing cplex/bin, not a license file or bin folder.")
    if not any(p.is_file() for name in names for p in directory.glob(f"*/{name}")):
        raise ValueError(f"The CPLEX Python API ({version}) and Studio runtime do not match. "
                         "Select a matching Studio installation. No files were changed.")
    return root


def _run(args, timeout):
    result = subprocess.run([sys.executable, *args], capture_output=True, text=True,
                            errors="replace", timeout=timeout)
    if result.returncode:
        raise RuntimeError((result.stderr + "\n" + result.stdout).strip()[-1800:] or
                           f"Command failed (exit {result.returncode}).")
    return result


def configure_cplex(folder: str, *, allow_defer: bool = True) -> dict:
    """Run IBM's upgrade explicitly; validate in a fresh subprocess, roll back on failure."""
    from solver_support import solver_status
    if not _LOCK.acquire(blocking=False):
        return {"ready": False, "package": True, "title": "Configuration in progress",
                "message": "Wait for the existing configuration to finish."}
    backup = original = None
    changed = False
    try:
        try:
            dist = metadata.distribution("cplex")
        except metadata.PackageNotFoundError:
            return {"ready": False, "package": False, "title": "CPLEX Python API not installed",
                    "message": "Click Install package, restart iMAT, then connect your Studio installation."}
        root = validate_studio(folder, dist.version)
        before = solver_status("CPLEX")
        if before.get("ready"):
            return before
        if "cplex" in sys.modules:
            if not allow_defer:
                raise RuntimeError("CPLEX was loaded before startup configuration. Close all iMAT processes and repair the runtime.")
            _queue_pending(str(root))
            return {"ready": False, "package": True, "restart_required": True,
                    "title": "CPLEX configuration queued",
                    "message": "Close the iMAT application completely (not only the browser tab), then open it again. Configuration runs before CPLEX is loaded; allow a few minutes."}
        original = Path(dist.locate_file("cplex")).resolve()
        if not original.is_dir() or not (original / "__init__.py").is_file():
            raise RuntimeError("Cannot locate the installed CPLEX package safely.")
        with tempfile.TemporaryDirectory(prefix="imat_write_check_", dir=original.parent):
            pass
        # Install only the official helper; do not upgrade the pinned scientific packages.
        try:
            metadata.distribution("docplex")
        except metadata.PackageNotFoundError:
            _run(["-m", "pip", "install", "docplex", "--no-deps",
                  "-c", str(ROOT / "constraints.txt"), "--disable-pip-version-check"], 300)
        backup = Path(tempfile.mkdtemp(prefix="imat_cplex_backup_", dir=original.parent))
        shutil.copytree(original, backup / "cplex")
        changed = True
        # Use the console entry point from this exact Python environment, not PATH.
        code = ("import importlib.metadata as m; "
                "next(e for e in m.distribution('docplex').entry_points "
                "if e.name=='docplex' and e.group=='console_scripts').load()()")
        _run(["-c", code, "config", "--upgrade", str(root)], 180)
        result = solver_status("CPLEX")
        if not result.get("ready"):
            raise RuntimeError(result.get("message", "Full-size CPLEX/iMAT validation failed."))
        return {"ready": False, "package": True, "restart_required": True,
                "title": "CPLEX connected — restart required",
                "message": "The fresh full-size-license check and original iMAT toy tests passed. "
                           f"Restart iMAT and check CPLEX again. Runtime backup: {backup}"}
    except Exception as exc:
        message = str(exc)
        if changed and backup is not None and original is not None:
            failed = backup / "failed_runtime"
            try:
                original.rename(failed)
                try:
                    (backup / "cplex").rename(original)
                except OSError:
                    failed.rename(original)
                    raise
                message += " The previous CPLEX runtime was restored."
            except OSError as rollback:
                message += f" Automatic rollback failed: {rollback}. Backup: {backup}. Restart and repair before using CPLEX."
        return {"ready": False, "package": True, "title": "CPLEX configuration failed", "message": message}
    finally:
        _LOCK.release()


def _pending_paths():
    from app_paths import CACHE
    return CACHE / "cplex_setup_pending.json", CACHE / "cplex_setup_result.json"


def _write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data), encoding="utf-8")
    temporary.replace(path)


def _queue_pending(folder):
    pending, result = _pending_paths()
    result.unlink(missing_ok=True)
    _write_json(pending, {"folder": folder})


def last_setup_result():
    _, result = _pending_paths()
    try:
        return json.loads(result.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def apply_pending_setup():
    """Run once, before any GUI/scientific imports."""
    pending, result_file = _pending_paths()
    if not pending.exists():
        return
    try:
        data = json.loads(pending.read_text(encoding="utf-8"))
        folder = data["folder"]
        if not isinstance(folder, str):
            raise ValueError("Invalid CPLEX setup folder")
        pending.unlink()  # Do not loop on future starts if the upgrade fails.
        print("Configuring CPLEX Studio before loading the application...", flush=True)
        result = configure_cplex(folder, allow_defer=False)
        if result.get("restart_required") and result.get("title") == "CPLEX connected — restart required":
            result = {"ready": True, "package": True, "title": "CPLEX configuration verified",
                      "message": "The full-size license check and iMAT toy tests passed during startup. Check CPLEX again to confirm."}
    except Exception as exc:
        result = {"ready": False, "package": True, "title": "CPLEX startup configuration failed",
                  "message": str(exc)}
    _write_json(result_file, result)
    print(result["title"] + ": " + result["message"], flush=True)
