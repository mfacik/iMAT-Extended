"""Native solver adapters for the unmodified dense TROPPO MILP.

The original TROPPO/COBAMP construction supplies all rows, variable bounds,
types and objective coefficients. No iMAT equations are rebuilt here.
Only the transfer uses nonzero coefficients (normal solver API storage).
"""
from __future__ import annotations
import math
import os
from dataclasses import dataclass
import numpy as np


@dataclass
class Problem:
    A: np.ndarray
    lb: np.ndarray
    ub: np.ndarray
    row_lb: np.ndarray
    row_ub: np.ndarray
    types: tuple
    names: tuple
    c: np.ndarray

    @classmethod
    def from_system(cls, system):
        def bounds(items, default):
            return np.asarray([default if v is None else float(v) for v in items], dtype=float)
        names = tuple(system.names)
        variables = [system.model.variables[name] for name in names]
        objective = system.model.objective
        if objective.direction != "max":
            raise RuntimeError("Expected the original maximization iMAT objective.")
        coefficients = objective.get_linear_coefficients(variables)
        p = cls(system.S, bounds(system.lb, -np.inf), bounds(system.ub, np.inf),
                bounds(system.b_lb, -np.inf), bounds(system.b_ub, np.inf),
                tuple(system.var_types), names,
                np.asarray([float(coefficients.get(v, 0.0)) for v in variables]))
        if p.A.shape != (len(p.row_lb), len(names)) or len(set(names)) != len(names):
            raise RuntimeError("Original TROPPO problem dimensions or variable names do not match.")
        return p

    def rows(self):
        from scipy import sparse
        if sparse.issparse(self.A):
            matrix = self.A.tocsr(copy=False)
            for i in range(matrix.shape[0]):
                start, stop = matrix.indptr[i:i+2]
                yield i, matrix.indices[start:stop], matrix.data[start:stop]
            return
        for i, row in enumerate(self.A):
            idx = np.flatnonzero(row)
            yield i, idx, row[idx]

    def validate(self, x, objective, tol=1e-6):
        """Reject incomplete, nonintegral, infeasible or objective-inconsistent output."""
        x = np.asarray(x, dtype=float)
        if x.shape != self.lb.shape or not np.isfinite(x).all() or not math.isfinite(objective):
            raise RuntimeError("Solver returned missing or non-finite variables/objective.")
        if np.any(x < self.lb - tol) or np.any(x > self.ub + tol):
            raise RuntimeError("Solver solution violates original variable bounds.")
        integer = np.asarray([v != "continuous" for v in self.types])
        if np.any(np.abs(x[integer] - np.rint(x[integer])) > tol):
            raise RuntimeError("Solver solution violates original integer variable types.")
        for i, idx, coef in self.rows():
            activity = float(coef @ x[idx])
            if activity < self.row_lb[i] - tol or activity > self.row_ub[i] + tol:
                raise RuntimeError(f"Solver solution violates original TROPPO constraint {i}: activity={activity:g}.")
        actual = float(self.c @ x)
        if abs(actual - objective) > tol * max(1., abs(actual)):
            raise RuntimeError("Solver objective does not match the original objective coefficients.")
        return x


class NativeSolution:
    def __init__(self, x, objective):
        self._x, self._objective = x, float(objective)
    def x(self):
        return self._x
    def status(self):
        return "optimal"
    def objective_value(self):
        return self._objective


def _threads():
    return max(1, int(os.environ.get("IMAT_SOLVER_THREADS", "1")))


def _finite_bound(value, infinity):
    return float(value) if np.isfinite(value) else math.copysign(infinity, value)


def _add_sides(add, expr, lo, hi, name):
    # Equality is one row. Ranged rows are two equivalent inequalities.
    if np.isfinite(lo) and np.isfinite(hi) and lo == hi:
        add(expr == float(lo), name)
    else:
        if np.isfinite(lo):
            add(expr >= float(lo), name + "_lo")
        if np.isfinite(hi):
            add(expr <= float(hi), name + "_hi")


def _scip(p):
    from pyscipopt import Model, quicksum
    model = Model("original_troppo_imat")
    model.setRealParam("limits/gap", 0.0)
    model.setRealParam("limits/absgap", 0.0)
    model.setIntParam("display/verblevel", 4)
    variables = [model.addVar(name=name, vtype={"continuous":"C","binary":"B","integer":"I"}[kind],
                             lb=_finite_bound(lo, model.infinity()), ub=_finite_bound(hi, model.infinity()),
                             obj=float(c)) for name, kind, lo, hi, c in zip(p.names,p.types,p.lb,p.ub,p.c)]
    model.setMaximize()
    for i, idx, coef in p.rows():
        expr = quicksum(float(v) * variables[int(j)] for j, v in zip(idx, coef))
        _add_sides(lambda e, name: model.addCons(e, name=name), expr, p.row_lb[i], p.row_ub[i], f"r{i}")
    model.optimize()
    status = str(model.getStatus()).lower()
    if status != "optimal":
        raise RuntimeError(f"SCIP did not prove optimality ({status}).")
    return [model.getVal(v) for v in variables], model.getObjVal()


def _highs(p):
    import highspy as h
    model = h.Highs()
    def checked(status, what):
        if status != h.HighsStatus.kOk:
            raise RuntimeError(f"HiGHS {what}: {status}; original problem transfer stopped.")
    for name, value in (("threads", _threads()), ("output_flag", True),
                        ("mip_rel_gap", 0.0), ("mip_abs_gap", 0.0)):
        checked(model.setOptionValue(name, value), name)
    inf = h.kHighsInf
    for i, (kind, lo, hi, c) in enumerate(zip(p.types,p.lb,p.ub,p.c)):
        checked(model.addVar(_finite_bound(lo, inf), _finite_bound(hi, inf)), "add variable")
        checked(model.changeColCost(i, float(c)), "objective coefficient")
        if kind != "continuous":
            checked(model.changeColIntegrality(i, h.HighsVarType.kInteger), "integrality")
    checked(model.changeObjectiveSense(h.ObjSense.kMaximize), "objective direction")
    for i, idx, coef in p.rows():
        checked(model.addRow(_finite_bound(p.row_lb[i], inf), _finite_bound(p.row_ub[i], inf),
                             len(idx), idx.astype(np.int32), coef.astype(float, copy=False)), f"add row {i}")
    checked(model.run(), "optimization")
    if model.getModelStatus() != h.HighsModelStatus.kOptimal:
        raise RuntimeError(f"HiGHS did not prove optimality ({model.getModelStatus()}).")
    return model.getSolution().col_value, model.getObjectiveValue()


def _cbc(p):
    import mip
    model = mip.Model(name="original_troppo_imat", sense=mip.MAXIMIZE, solver_name=mip.CBC)
    model.verbose = 1
    model.threads = _threads()
    model.max_mip_gap = 0.0
    model.max_mip_gap_abs = 0.0
    vs = [model.add_var(name=name, var_type={"continuous":mip.CONTINUOUS,"binary":mip.BINARY,"integer":mip.INTEGER}[kind],
                        lb=_finite_bound(lo,mip.INF), ub=_finite_bound(hi,mip.INF), obj=float(c))
          for name,kind,lo,hi,c in zip(p.names,p.types,p.lb,p.ub,p.c)]
    for i, idx, coef in p.rows():
        expr = mip.xsum(float(v)*vs[int(j)] for j,v in zip(idx,coef))
        _add_sides(lambda e, name: model.add_constr(e, name=name), expr, p.row_lb[i],p.row_ub[i],f"r{i}")
    status = model.optimize()
    if status != mip.OptimizationStatus.OPTIMAL:
        raise RuntimeError(f"CBC did not prove optimality ({status}).")
    return [v.x for v in vs], model.objective_value


class NativeOptimizer:
    """Drop-in optimize() result for TROPPO's original run_imat / run methods."""
    def __init__(self, system, solver, log=print):
        self.system, self.solver, self.log = system, solver, log

    def optimize(self):
        p = Problem.from_system(self.system)
        self.log(f"Transferring original MILP to {self.solver}: {p.A.shape[0]} rows, {p.A.shape[1]} variables.")
        fn = {"SCIP": _scip, "HIGHS": _highs, "CBC": _cbc}[self.solver]
        x, objective = fn(p)
        validated = p.validate(x, float(objective))
        self.log(f"{self.solver}: optimal solution passed original MILP feasibility and objective checks.")
        return NativeSolution(validated, objective)
