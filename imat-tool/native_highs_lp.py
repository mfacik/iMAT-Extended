"""Direct sparse HiGHS LP adapter; no SciPy-vendored solver or fallback."""
from __future__ import annotations
import time
import numpy as np
from scipy import sparse
from native_milp import Problem

def solve_highs_lp(problem: Problem, seconds: float, *, backend=None):
    """Solve the original row-bounded LP, validating all original rows and objective.

    backend is an explicit test injection; production imports public highspy only.
    """
    if backend is None:
        import highspy as backend
    h=backend
    started=time.monotonic()
    if any(t!="continuous" for t in problem.types):
        raise ValueError("Native LP adapter does not accept integer variables.")
    p=problem
    A=sparse.csr_matrix(p.A,dtype=np.float64,copy=True)
    A.sum_duplicates();A.eliminate_zeros();A.sort_indices()
    n=len(p.c);m=len(p.row_lb)
    if A.shape!=(m,n) or A.nnz>np.iinfo(np.int32).max or n>np.iinfo(np.int32).max:
        raise ValueError("Invalid LP dimensions for native HiGHS.")
    if not np.isfinite(A.data).all() or not np.isfinite(p.c).all():
        raise ValueError("Nonfinite LP coefficient.")
    if np.isnan(p.lb).any() or np.isnan(p.ub).any() or np.isnan(p.row_lb).any() or np.isnan(p.row_ub).any():
        raise ValueError("NaN LP bound.")
    if np.any(p.lb>p.ub) or np.any(p.row_lb>p.row_ub):
        return None,"infeasible","Conflicting bounds"
    model=h.Highs()
    version=model.version()
    def checked(status,stage):
        if status!=h.HighsStatus.kOk:
            raise RuntimeError(f"Native HiGHS {version} {stage}: {status}")
    try:
        for name,value in (("output_flag",False),("parallel","off"),
                           ("primal_feasibility_tolerance",1e-7),
                           ("dual_feasibility_tolerance",1e-7)):
            checked(model.setOptionValue(name,value),name)
        # A native-only LP path: no package replacement, no altered coefficients.
        # Do not set a process-global thread count; parallel LP is disabled.
        inf=h.kHighsInf
        def bounds(x):
            return np.where(np.isposinf(x),inf,np.where(np.isneginf(x),-inf,x)).astype(np.float64)
        checked(model.addVars(n,bounds(p.lb),bounds(p.ub)),"addVars")
        checked(model.changeColsCost(n,np.arange(n,dtype=np.int32),np.asarray(p.c,dtype=np.float64)),"cost")
        checked(model.changeObjectiveSense(h.ObjSense.kMaximize),"sense")
        # Reject transfer warnings rather than accepting silently discarded coefficients.
        if m:
            checked(model.addRows(m,bounds(p.row_lb),bounds(p.row_ub),A.nnz,
                    A.indptr.astype(np.int32),A.indices.astype(np.int32),A.data),"addRows")
        remaining=float(seconds)-(time.monotonic()-started)
        if remaining<=0:return None,"limit",f"Native HiGHS {version}: time budget exhausted in setup"
        checked(model.setOptionValue("time_limit",remaining),"time_limit")
        run_status=model.run()
        status=model.getModelStatus()
        message=f"Native HiGHS {version}: {model.modelStatusToString(status)}"
        if status==h.HighsModelStatus.kOptimal:
            if run_status!=h.HighsStatus.kOk:return None,"numerical_error",message+f"; run status {run_status}"
            x=np.asarray(model.getSolution().col_value,dtype=float)
            try:p.validate(x,float(model.getObjectiveValue()))
            except RuntimeError as exc:return None,"verification_failed",message+f"; {exc}"
            return x,"optimal",message
        if run_status==h.HighsStatus.kError:return None,"numerical_error",message+f"; run status {run_status}"
        if status==h.HighsModelStatus.kInfeasible:return None,"infeasible",message
        if status==h.HighsModelStatus.kUnbounded:return None,"unbounded",message
        if status in (h.HighsModelStatus.kTimeLimit,getattr(h.HighsModelStatus,"kIterationLimit",None)):
            return None,"limit",message
        return None,"numerical_error",message+f"; run status {run_status}"
    finally:
        model.clear()
