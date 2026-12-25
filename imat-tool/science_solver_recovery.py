"""Bounded numerical recovery without changing original LP/MILP constraints."""
from __future__ import annotations
import contextvars, importlib.util, os, sys, time
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from native_milp import Problem

_tracker=contextvars.ContextVar("scientific_progress",default=None)
def report(message):
    t=_tracker.get()
    if t is not None:t.event(str(message))
    else:print(str(message),flush=True)
def report_progress(label,done,total):
    t=_tracker.get()
    if t is not None:t.progress(label,done,total)
    else:print(f"[IMAT_PROGRESS] {done}/{total} {label}",flush=True)
def attach(tracker):return _tracker.set(tracker)
def detach(token):_tracker.reset(token)
def thread_count(value=None):
    value=int(os.environ.get("IMAT_SOLVER_THREADS","1") if value is None else value)
    if not 1<=value<=min(32,os.cpu_count() or 1):raise ValueError("Solver threads must be within available CPU capacity (max 32).")
    return value

def cplex_solve(p,seconds,*,threads=None):
    """Native bulk row transfer. No GLPK/optlang model initialization."""
    import cplex
    max_threads=thread_count(threads)
    mip=any(t!="continuous" for t in p.types)
    report(f"CPLEX: transferring {len(p.names)} variables, {len(p.row_lb)} rows; threads={max_threads}")
    model=cplex.Cplex()
    try:
        model.set_log_stream(sys.stdout);model.set_results_stream(sys.stdout)
        model.set_warning_stream(sys.stderr);model.set_error_stream(sys.stderr)
        model.objective.set_sense(model.objective.sense.maximize)
        bound=lambda v: float(v) if np.isfinite(v) else (cplex.infinity if v>0 else -cplex.infinity)
        kwargs=dict(obj=p.c.astype(float).tolist(),lb=[bound(v) for v in p.lb],ub=[bound(v) for v in p.ub])
        if mip:
            typ={"continuous":"C","integer":"I","binary":"B"}
            kwargs["types"]="".join(typ[t] for t in p.types)
        model.variables.add(**kwargs)
        expr=[];sense=[];rhs=[]
        def flush():
            if expr:
                model.linear_constraints.add(lin_expr=expr,senses="".join(sense),rhs=rhs)
                expr.clear();sense.clear();rhs.clear()
        for i,idx,coef in p.rows():
            a,b=p.row_lb[i],p.row_ub[i]
            pair=cplex.SparsePair(ind=[int(j) for j in idx],val=[float(c) for c in coef])
            if np.isfinite(a) and a==b:expr.append(pair);sense.append("E");rhs.append(float(a))
            else:
                if np.isfinite(a):expr.append(pair);sense.append("G");rhs.append(float(a))
                if np.isfinite(b):expr.append(pair);sense.append("L");rhs.append(float(b))
            if len(expr)>=1000:flush()
        flush()
        model.parameters.timelimit.set(max(.01,float(seconds)))
        model.parameters.threads.set(max_threads)
        model.parameters.simplex.tolerances.feasibility.set(1e-8)
        if mip:
            model.parameters.mip.tolerances.mipgap.set(0.)
            model.parameters.mip.tolerances.absmipgap.set(0.)
            model.parameters.mip.tolerances.integrality.set(1e-9)
        report("CPLEX: optimizing original constraints")
        model.solve()
        code=model.solution.get_status();statuses=model.solution.status;message=model.solution.get_status_string()
        report(f"CPLEX status {code}: {message}")
        proven={getattr(statuses,"optimal",-1),getattr(statuses,"MIP_optimal",-2)}
        infeasible={getattr(statuses,"infeasible",-3),getattr(statuses,"MIP_infeasible",-4)}
        if code in proven:
            x=np.asarray(model.solution.get_values(),float)
            try:p.validate(x,float(model.solution.get_objective_value()))
            except RuntimeError as exc:
                return None,"verification_failed",str(exc)
            return x,"optimal",message
        if code in infeasible:return None,"infeasible",message
        return None,"not_proven_optimal",message
    finally:model.end()

def _valid(x,S,lb,ub,A,b,eq_rhs):
    if x is None or x.shape!=lb.shape or not np.isfinite(x).all():return False,None
    residual=float(np.max(np.abs(S@x-eq_rhs))) if S.shape[0] else 0.
    valid=residual<=1e-6 and not (x<lb-1e-6).any() and not (x>ub+1e-6).any()
    if A is not None:valid=valid and not (A@x-b>1e-6).any()
    return bool(valid),residual

def _scaled_rows(A,b):
    A=sparse.csr_matrix(A,dtype=float)
    # Divide each equation by positive row norm; equivalent algebraically.
    maxabs=np.asarray(abs(A).max(axis=1).toarray()).ravel() if A.shape[0] else np.zeros(0)
    scale=1/np.maximum(1.,maxabs)
    scaled=sparse.diags(scale)@A
    if np.any((abs(scaled.data)<1e-9)&(scaled.data!=0)):
        return A,np.asarray(b,float)
    return scaled, np.asarray(b,float)*scale

def robust_lp(S,lb,ub,c,direction,A,b,seconds,*,scipy_solver=linprog,eq_rhs=None,prefer_native=True):
    """Retry only ambiguous numerical/verification failure, never a proven infeasible status."""
    lb=np.asarray(lb,float);ub=np.asarray(ub,float);c=np.asarray(c,float)
    S=sparse.csr_matrix((0,len(lb))) if S is None else sparse.csr_matrix(S);A=None if A is None else sparse.csr_matrix(A)
    b=None if b is None else np.asarray(b,float)
    eq_rhs=np.zeros(S.shape[0]) if eq_rhs is None else np.asarray(eq_rhs,float)
    sign=1 if direction=="max" else -1
    end=time.monotonic()+float(seconds);attempts=[]
    def result(status,engine,message,x=None,residual=None):
        attempts.append({"engine":engine,"status":status,"message":str(message)})
        report(f"{engine}: {status} ({message})")
        return {"status":status,"value":float(c@x) if x is not None else None,"x":x,"residual":residual,"engine":engine,"attempts":attempts.copy()}
    def lp_problem():
        mat=S if A is None else sparse.vstack([S,A],format="csr")
        lo=eq_rhs if A is None else np.r_[eq_rhs,np.full(A.shape[0],-np.inf)]
        hi=eq_rhs if A is None else np.r_[eq_rhs,b]
        return Problem(mat,lb,ub,lo,hi,("continuous",)*len(lb),tuple("v"+str(i) for i in range(len(lb))),sign*c)
    def installed(name):
        try:return importlib.util.find_spec(name) is not None
        except (ImportError,ValueError):return False
    def scipy_attempt(method,scaled,budget_fraction=1.):
        engine="SciPy "+method+(" (scaled rows)" if scaled else "")
        eq,rhs=(S,eq_rhs)
        ineq,irhs=A,b
        if scaled:
            eq,rhs=_scaled_rows(eq,rhs)
            if A is not None:ineq,irhs=_scaled_rows(A,b)
        remaining=end-time.monotonic()
        if remaining<=0:return result("limit",engine,"LP time budget exhausted")
        report(f"{engine}: starting LP ({S.shape[0]} equalities, {S.shape[1]} variables)")
        try:raw=scipy_solver(-sign*c,A_eq=eq,b_eq=rhs,bounds=list(zip(lb,ub)),A_ub=ineq,b_ub=irhs,method=method,options={"time_limit":remaining*budget_fraction})
        except Exception as exc:return result("numerical_error",engine,repr(exc))
        status={0:"optimal",1:"limit",2:"infeasible",3:"unbounded",4:"numerical_error"}.get(raw.status,"unknown")
        message=getattr(raw,"message","")
        if status=="optimal":
            x=np.asarray(raw.x,float)
            ok,residual=_valid(x,S,lb,ub,A,b,eq_rhs)
            raw_value=getattr(raw,"fun",None)
            if ok and raw_value is not None:
                ok=bool(np.isfinite(raw_value) and np.isclose(raw_value,-sign*float(c@x),rtol=1e-6,atol=1e-6))
            return result("optimal",engine,message,x,residual) if ok else result("verification_failed",engine,f"Original-row verification failed; residual={residual}")
        return result(status,engine,message)
    reserve_cplex=installed("cplex")
    native_attempted=prefer_native and installed("highspy")
    if native_attempted:
        from native_highs_lp import solve_highs_lp
        engine="Native highspy LP"
        report(f"{engine}: starting original sparse LP ({S.shape[0]} equalities, {S.shape[1]} variables)")
        try:
            x,status,message=solve_highs_lp(lp_problem(),max(.01,(end-time.monotonic())*(.7 if reserve_cplex else .8)))
            if status=="optimal":
                ok,residual=_valid(x,S,lb,ub,A,b,eq_rhs)
                if ok:return result(status,engine,message,x,residual)
                status="verification_failed";message=f"Original residual {residual}"
            r=result(status,engine,message)
        except Exception as exc:r=result("numerical_error",engine,str(exc))
        if r["status"] in {"infeasible","unbounded"}:return r
        if end-time.monotonic()<=0:return r
    r=scipy_attempt("highs",False,.35 if native_attempted and reserve_cplex else 1.)
    if r["status"] not in ({"numerical_error","verification_failed","limit"} if native_attempted and reserve_cplex else {"numerical_error","verification_failed"}):return r
    # Reserve time for native CPLEX recovery if its API is present; the first
    # normal solve still receives the full user-provided per-call budget.
    r=scipy_attempt("highs-ds",True,.4 if reserve_cplex else 1.)
    retry_status={"numerical_error","verification_failed"}|({"limit"} if reserve_cplex else set())
    if r["status"] not in retry_status:return r
    if end-time.monotonic()<=0:return r
    # Explicitly recorded fallback; no license or package installation.
    try:
        x,status,message=cplex_solve(lp_problem(),end-time.monotonic())
        if status=="optimal":
            ok,residual=_valid(x,S,lb,ub,A,b,eq_rhs)
            if not ok:return result("verification_failed","CPLEX LP",f"Original-row residual {residual}")
            return result("optimal","CPLEX LP",message,x,residual)
        return result(status,"CPLEX LP",message)
    except Exception as exc:
        attempts.append({"engine":"CPLEX LP","status":"unavailable_or_failed","message":str(exc)})
        report("CPLEX numerical recovery unavailable: "+str(exc))
        r["attempts"]=attempts.copy()
        return r
