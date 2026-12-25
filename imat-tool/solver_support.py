"""Optional solver registry and isolated environment checks; stdlib only on import."""
from __future__ import annotations
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

# The existing pinned environment is not upgraded automatically.
OPTIONAL_SOLVERS = {
    "CPLEX": {"name": "IBM CPLEX", "package": "cplex", "module": "cplex",
              "title": "IBM CPLEX (licensed)",
              "description": "Native COBAMP solver. Academic or full commercial license required for Human-GEM.",
              "url": "https://www.ibm.com/products/ilog-cplex-optimization-studio"},
    "SCIP": {"name": "SCIP", "package": "pyscipopt", "module": "pyscipopt",
             "title": "SCIP (free, optional)",
             "description": "Open-source MILP solver. Uses the original dense TROPPO problem through a new adapter.",
             "url": "https://scipopt.org/"},
    "HIGHS": {"name": "HiGHS", "package": "highspy", "module": "highspy",
              "title": "HiGHS (free, optional)",
              "description": "Open-source LP/MILP solver. Experimental adapter; full-model performance not yet benchmarked.",
              "url": "https://highs.dev/"},
    "CBC": {"name": "COIN-OR CBC", "package": "mip", "module": "mip",
            "title": "COIN-OR CBC (free, optional)",
            "description": "Open-source branch-and-cut solver via Python-MIP. Experimental adapter.",
            "url": "https://github.com/coin-or/Cbc"},
}
NATIVE_ADAPTERS = frozenset(("SCIP", "HIGHS", "CBC"))
REAL_SOLVERS = ("GUROBI", "GLPK", *OPTIONAL_SOLVERS)
# SCIP optimize() remains single-threaded in this adapter. CBC threading
# depends on the bundled binary, and HiGHS parallelism depends on the build.
MULTI_THREAD_SOLVERS = frozenset(("GUROBI", "CPLEX", "HIGHS", "CBC"))


def canonical_solver(solver):
    """Map a display name or mixed-case solver key to the registry key."""
    key = str(solver).strip().upper()
    return {"COIN-OR CBC": "CBC", "IBM CPLEX": "CPLEX"}.get(key, key)


def install_command(solver):
    solver = canonical_solver(solver)
    info = OPTIONAL_SOLVERS[solver]
    constraints = Path(__file__).resolve().with_name("constraints.txt")
    # PowerShell command displayed for Windows; POSIX shell for other platforms.
    if os.name == "nt":
        return f'& "{sys.executable}" -m pip install "{info["package"]}" -c "{constraints}"'
    import shlex
    return shlex.join([sys.executable, "-m", "pip", "install", info["package"], "-c", str(constraints)])


def install_solver_package(solver: str) -> dict:
    """Explicit one-time installation requested by the user. Keep existing pins."""
    solver = canonical_solver(solver)
    info = OPTIONAL_SOLVERS[solver]
    constraints = Path(__file__).resolve().with_name("constraints.txt")
    try:
        result = subprocess.run([sys.executable, "-m", "pip", "install", info["package"],
                                 "-c", str(constraints), "--disable-pip-version-check"],
                                capture_output=True, text=True, errors="replace", timeout=300)
        if result.returncode != 0:
            detail = (result.stderr or result.stdout or "pip returned a failure.").strip()[-1000:]
            raise RuntimeError(detail)
    except (OSError, RuntimeError, subprocess.TimeoutExpired) as exc:
        return {"ready": False, "package": False, "title": f'{info["name"]} installation failed',
                "message": f"{exc}. Check internet access, package compatibility or install manually."}
    return {"ready": False, "package": True, "restart_required": True,
            "title": f'{info["name"]} installed — restart required',
            "message": "Restart the tool, select this solver and run the compatibility check. "
                       "It is not ready until the check passes."}


def solver_status(solver: str) -> dict:
    """Require a fresh isolated end-to-end toy solve, not merely an import."""
    solver = canonical_solver(solver)
    info = OPTIONAL_SOLVERS[solver]
    importlib.invalidate_caches()
    try:
        installed = importlib.util.find_spec(info["module"]) is not None
    except (ImportError, ValueError, OSError):
        installed = False
    if not installed:
        return {"ready": False, "package": False, "title": f'{info["name"]} package not installed',
                "message": "Install the optional Python package in the tool's own environment, restart the tool, then check again."}
    try:
        process = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--probe", solver],
                                 capture_output=True, text=True, errors="replace", timeout=120,
                                 env=dict(os.environ, IMAT_SOLVER_THREADS="1", SYMPY_USE_CACHE="no"))
        marker = next((x.removeprefix("IMAT_PROBE:") for x in reversed(process.stdout.splitlines())
                       if x.startswith("IMAT_PROBE:")), None)
        if marker:
            result = json.loads(marker)
            if process.returncode == 0 and result.get("ready"):
                return result
            if not result.get("ready"):
                return result
        detail = (process.stderr or process.stdout or "The check did not finish.").strip().splitlines()[-1]
        raise RuntimeError(detail)
    except (OSError, RuntimeError, ValueError, subprocess.TimeoutExpired) as exc:
        return {"ready": False, "package": True, "title": f'{info["name"]} could not start',
                "message": str(exc) + " Check package compatibility or select another solver."}


def _probe(solver):
    os.environ["SYMPY_USE_CACHE"] = "no"
    import numpy as np
    from pipeline_common import selected_solver, _solve_original_imat
    solver = selected_solver(solver)
    if solver == "CPLEX":
        # Community edition is limited to 1000 variables/constraints. Check
        # both import and whether its license can run a larger trivial model.
        import cplex
        with cplex.Cplex() as model:
            model.set_log_stream(None)
            model.set_results_stream(None)
            model.set_warning_stream(None)
            model.set_error_stream(None)
            model.variables.add(obj=[1.0]*1001, lb=[0.0]*1001, ub=[1.0]*1001,
                                types="B"*1001)
            model.solve()
            if not model.solution.is_primal_feasible():
                raise RuntimeError("CPLEX full-size license check did not return a feasible solution.")
    # Three small original TROPPO problems with unambiguous activity.
    S = np.array([[1., -1., 0.], [0., 1., -1.]])
    cases = [(S, np.zeros(3), np.full(3, 10.), np.full(3, 4.), 3, [0,1,2]),
             (S, np.zeros(3), np.full(3, 10.), np.zeros(3), 3, []),
             (np.array([[1., -1.]]), np.full(2, -10.), np.zeros(2), np.full(2, 4.), 2, [0,1])]
    from contextlib import ExitStack
    from unittest.mock import patch
    with ExitStack() as stack:
        native_call = None
        if solver in NATIVE_ADAPTERS:
            from optlang import glpk_interface
            from native_milp import NativeOptimizer
            # A native probe must never silently optimize via the GLPK builder.
            stack.enter_context(patch.object(glpk_interface.Model, "_optimize",
                side_effect=RuntimeError("GLPK optimization is forbidden in a native solver probe.")))
            native_call = stack.enter_context(patch.object(
                NativeOptimizer, "optimize", autospec=True,
                side_effect=NativeOptimizer.optimize))
        for matrix, lb, ub, values, goal, expected in cases:
            kept, status, objective = _solve_original_imat(matrix, lb, ub, values, (1., 3.), solver)
            if status != "optimal" or not np.isclose(objective, goal) or kept.tolist() != expected:
                raise RuntimeError(f"Unexpected original iMAT toy result: {status}, objective={objective}, activity={kept}.")
        if native_call is not None:
            if (native_call.call_count != len(cases)
                    or any(call.args[0].solver != solver for call in native_call.call_args_list)):
                raise RuntimeError("Selected native solver was not used for every iMAT test.")
    return {"ready": True, "package": True, "title": "Solver ready",
            "message": "The solver passed three small original TROPPO iMAT tests. Full Human-GEM performance is not yet verified."}


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] != "--probe" or canonical_solver(sys.argv[2]) not in OPTIONAL_SOLVERS:
        raise SystemExit("Usage: solver_support.py --probe CPLEX|SCIP|HIGHS|CBC")
    key = canonical_solver(sys.argv[2])
    try:
        result = _probe(key)
    except Exception as exc:
        title = ("CPLEX license or solver check failed" if key == "CPLEX" else
                 f'{OPTIONAL_SOLVERS[key]["name"]} solver check failed')
        result = {"ready": False, "package": True, "title": title,
                  "message": f"{type(exc).__name__}: {exc}. " +
                  ("A full academic/commercial CPLEX license is required; the Community Edition is too small for Human-GEM."
                   if key == "CPLEX" else "Check the package and native library compatibility, or choose another solver.")}
    print("IMAT_PROBE:" + json.dumps(result), flush=True)
    raise SystemExit(0 if result["ready"] else 1)
