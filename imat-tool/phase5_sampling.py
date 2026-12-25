"""Flux sampling with explicit coverage and validity checks; optional COBRApy ACHR/QP."""
from __future__ import annotations
from contextlib import contextmanager
import numpy as np
import pandas as pd
from science_model import lp
from phase5_flux import primary_floor,verify_flux

def validate_options(count,seed,burn,thin):
    if not 10<=int(count)<=500 or not 0<=int(seed)<=2147483647 or not 0<=int(burn)<=2000 or not 1<=int(thin)<=1000 or int(burn)+int(count)*int(thin)>100000:
        raise ValueError("Sampling limits: 10–500 samples, seed 0–2^31-1, burn-in 0–2000, thinning 1–1000, total stride <=100000.")

def summary(model,draws):
    draws=np.asarray(draws,float)
    return pd.DataFrame({"reaction_id":model.reactions,"mean":draws.mean(0),"sd":draws.std(0,ddof=1),
                         "q05":np.quantile(draws,.05,axis=0),"median":np.median(draws,axis=0),"q95":np.quantile(draws,.95,axis=0),
                         "minimum":draws.min(0),"maximum":draws.max(0)})

def sparse_sampling(model,lb,ub,c,direction,fraction,count=50,warmup=24,burn=100,thin=5,seed=20261225,seconds=30):
    """Exploratory hit-and-run on the span of successful LP warm-up solutions."""
    validate_options(count,seed,burn,thin)
    if not 4<=int(warmup)<=128:raise ValueError("Warmup LP extremes 4–128.")
    base,A,b,floor=primary_floor(model,lb,ub,c,direction,fraction,seconds)
    rng=np.random.default_rng(int(seed));points=[np.asarray(base["x"],float)]
    for _ in range(int(warmup)):
        random=rng.normal(size=len(lb))
        result=lp(model,lb,ub,objective=random,direction="max",A_ub=A,b_ub=b,seconds=seconds)
        if result["status"]=="optimal":points.append(result["x"])
    if len(points)<3:raise ValueError("Fewer than three verified warm-up points.")
    points=np.array(points);center=points.mean(0)
    if not verify_flux(model,lb,ub,center) or float((A@center)[0])>float(b[0])+1e-6:raise ValueError("Warm-up center failed feasibility check.")
    D=points-center
    rank=int(np.linalg.matrix_rank(D@D.T,tol=max(1e-12,float(np.max(np.abs(D@D.T)))*1e-10)))
    if rank==0:raise ValueError("No variable warm-up span (fixed model or insufficient successful warm-ups).")
    x=center.copy();draws=[];accepted=0;steps=int(burn)+int(count)*int(thin)
    # Include the primary objective retention as an extra scalar chord constraint.
    avec=A.toarray().ravel();bound=float(b[0])
    for k in range(steps):
        a,j=rng.integers(0,len(points),size=2)
        d=points[a]-points[j];norm=float(np.linalg.norm(d))
        if norm>1e-10:
            d=d/norm;pos=d>1e-12;neg=d<-1e-12
            lows=np.r_[(lb[pos]-x[pos])/d[pos],(ub[neg]-x[neg])/d[neg]]
            highs=np.r_[(ub[pos]-x[pos])/d[pos],(lb[neg]-x[neg])/d[neg]]
            low=float(lows.max()) if len(lows) else -np.inf;high=float(highs.min()) if len(highs) else np.inf
            deriv=float(avec@d);slack=bound-float(avec@x)
            if deriv>1e-12:high=min(high,slack/deriv)
            elif deriv<-1e-12:low=max(low,slack/deriv)
            if np.isfinite([low,high]).all() and high-low>1e-10:
                candidate=x+rng.uniform(low,high)*d
                if verify_flux(model,lb,ub,candidate) and float(avec@candidate)<=bound+1e-6:
                    x=candidate;accepted+=1
        if k>=burn and (k-burn+1)%thin==0:draws.append(x.copy())
    draws=np.asarray(draws)
    if len(draws)!=count or accepted==0 or not all(verify_flux(model,lb,ub,v) and float(avec@v)<=bound+1e-6 for v in draws):
        raise ValueError("Insufficient or invalid samples; no flux distribution reported.")
    return draws,{"method":"exploratory sparse warmup-span hit-and-run","primary_optimum":base["value"],"signed_primary_floor":floor,
                   "retention":fraction,"requested":int(count),"warmup_requested":int(warmup),"warmup_optima_including_primary":len(points),
                   "approximate_warmup_span_rank":rank,"steps":steps,"accepted_moves":accepted,"seed":int(seed),"burn_in_steps":int(burn),"thinning":int(thin),
                   "caution":"Conditional on the affine span of LP warmup optima; not a uniform whole-polytope sample and no mixing or independence guarantee. Use distribution as exploratory; ACHR is available for eligible smaller models."}

@contextmanager
def cobra_solver(solver):
    """Keep requested solver active through model construction AND copying."""
    import cobra
    if solver not in ("GLPK","CPLEX","GUROBI"):
        raise ValueError("COBRA methods require GLPK, CPLEX or GUROBI.")
    configuration=cobra.Configuration()
    previous=configuration.solver
    configuration.solver=solver.lower()
    try:
        yield
    finally:
        configuration.solver=previous

def cobra_model(model,lb,ub,solver,*,only_active=False):
    """Construct a temporary COBRA model using already verified sparse coefficients."""
    import cobra
    if solver not in ("GLPK","CPLEX","GUROBI"):raise ValueError("COBRA methods require GLPK, CPLEX or GUROBI; quadratic MOMA requires CPLEX/GUROBI.")
    with cobra_solver(solver):
        instance=cobra.Model("imat_ext_phase5")
    idx=np.flatnonzero((lb!=0)|(ub!=0)) if only_active else np.arange(len(lb))
    S=model.S.tocsc();met={}
    reactions=[]
    for j in idx:
        r=cobra.Reaction(model.reactions[j]);r.bounds=(float(lb[j]),float(ub[j]));a,b=S.indptr[j:j+2]
        coeff={}
        for i,v in zip(S.indices[a:b],S.data[a:b]):
            sid=model.species[int(i)]
            if sid not in met:met[sid]=cobra.Metabolite(sid,compartment=model.species_info[sid].get("compartment",""))
            coeff[met[sid]]=float(v)
        r.add_metabolites(coeff);reactions.append(r)
    instance.add_reactions(reactions)
    return instance,idx

def achr_sampling(model,lb,ub,c,direction,fraction,count=50,burn=100,thin=5,seed=20261225,seconds=30,solver="GLPK"):
    validate_options(count,seed,burn,thin)
    # COBRA 0.26.3 uses dense auxiliary linear algebra; do not silently exhaust RAM.
    active=int(((lb!=0)|(ub!=0)).sum())
    if active>1500:raise ValueError("ACHR guard: >1500 nonclosed reactions. Use sparse exploratory sampling or a smaller verified draft.")
    with cobra_solver(solver):
        from cobra.sampling import ACHRSampler
        base,A,b,floor=primary_floor(model,lb,ub,c,direction,fraction,seconds)
        instance,idx=cobra_model(model,lb,ub,solver,only_active=True)
        instance.objective={instance.reactions.get_by_id(model.reactions[j]):float(c[j]) for j in idx if c[j]}
        instance.objective_direction=direction
        sign=1 if direction=="max" else -1
        expr=instance.objective.expression*sign
        instance.add_cons_vars(instance.problem.Constraint(expr,lb=float(floor),name="phase5_primary_retention"))
        try:instance.solver.configuration.timeout=int(seconds)
        except (ValueError,AttributeError,NotImplementedError):pass
        sampler=ACHRSampler(instance,thinning=int(thin),seed=int(seed))
        if burn:sampler.sample(int(burn))
        result=sampler.sample(int(count))
        draws=np.zeros((len(result),len(lb)));draws[:,idx]=result.loc[:,[model.reactions[j] for j in idx]].to_numpy(float)
        if len(draws)!=count or not all(verify_flux(model,lb,ub,v) and float((A@v)[0])<=float(b[0])+1e-6 for v in draws):
            raise ValueError("ACHR independent feasibility/retention verification failed.")
        return draws,{"method":"COBRApy ACHR","active_reactions":active,"primary_optimum":base["value"],"signed_primary_floor":floor,
                       "seed":int(seed),"discarded_thinned_draws":int(burn),"thinning":int(thin),"sample_count":len(draws),
                       "caution":"MCMC samples are not guaranteed independent or converged; inspect chains and repeat seeds. Dense-memory guard applies."}


def quadratic_moma(model,lb,ub,reference,c,solver="CPLEX",seconds=30):
    if solver not in ("CPLEX","GUROBI"):raise ValueError("Quadratic MOMA requires installed full CPLEX or Gurobi. Use linear MOMA for LP.")
    with cobra_solver(solver):
        from cobra import Solution
        from cobra.flux_analysis import moma
        instance,idx=cobra_model(model,lb,ub,solver)
        instance.objective={instance.reactions.get_by_id(model.reactions[j]):float(c[j]) for j in idx if c[j]}
        instance.solver.configuration.timeout=int(seconds)
        sol=Solution(float(c@reference),"optimal",pd.Series(reference,index=model.reactions))
        result=moma(instance,solution=sol,linear=False)
        if result.status!="optimal":return None,{"status":str(result.status),"method":"quadratic MOMA (L2 squared)"}
        v=result.fluxes.reindex(model.reactions).to_numpy(float)
        if not verify_flux(model,lb,ub,v):raise ValueError("Quadratic MOMA flux failed independent checks.")
        value=float(np.square(v-reference).sum())
        if not np.isclose(value,float(result.objective_value),atol=1e-5,rtol=1e-5):raise ValueError("Quadratic MOMA objective verification failed.")
        return v,{"status":"optimal","method":"quadratic MOMA (L2 squared)","squared_adjustment":value,"achieved_objective":float(c@v),"solver":solver}


def compare_distributions(model,reference,scenario):
    a=np.asarray(reference,float);b=np.asarray(scenario,float)
    if a.ndim!=2 or b.ndim!=2 or a.shape[1]!=len(model.reactions) or b.shape[1]!=a.shape[1] or min(len(a),len(b))<2:
        raise ValueError("Need two matched-reaction flux sample matrices.")
    if not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError("Nonfinite sampled flux.")
    qa=np.quantile(a,[.05,.5,.95],axis=0);qb=np.quantile(b,[.05,.5,.95],axis=0)
    data=pd.DataFrame({"reaction_id":model.reactions,"reference_mean":a.mean(0),"scenario_mean":b.mean(0),
      "mean_difference":b.mean(0)-a.mean(0),"reference_q05":qa[0],"reference_median":qa[1],"reference_q95":qa[2],
      "scenario_q05":qb[0],"scenario_median":qb[1],"scenario_q95":qb[2],"median_difference":qb[1]-qa[1]})
    data["absolute_mean_difference"]=abs(data.mean_difference)
    return data.sort_values("absolute_mean_difference",ascending=False),{"reference_draws":len(a),"scenario_draws":len(b),
        "caution":"Descriptive sampled flux distributions; chains may be correlated and each exploratory warmup span differs. No inferential p-values or measured flux claims."}
