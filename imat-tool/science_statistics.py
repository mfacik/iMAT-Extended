"""Additional descriptive and inferential analyses of completed binary iMAT outputs.

Existing Fisher and reporter-like files remain unchanged. All independent-group
tests assume exchangeability of independent biological samples.
"""
from __future__ import annotations

from itertools import combinations, product
from math import comb
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import fisher_exact, binomtest, norm


def bh(values):
    values=np.asarray(values,dtype=float)
    if not np.isfinite(values).all() or ((values<0)|(values>1)).any():raise ValueError("Invalid p-values.")
    if not len(values):return values
    order=np.argsort(values,kind="stable")
    q=np.minimum.accumulate((values[order]*len(values)/np.arange(1,len(values)+1))[::-1])[::-1]
    out=np.empty_like(q);out[order]=np.minimum(q,1);return out


def consensus(run,core=.8,absent=.2):
    core=float(core);absent=float(absent)
    if not 0<=absent<core<=1:raise ValueError("Need 0 <= low < core <= 1.")
    a=run.matrix.loc[:,run.control_mask].mean(axis=1)
    b=run.matrix.loc[:,run.case_mask].mean(axis=1)
    labels=np.select([(a>=core)&(b>=core),(a<=absent)&(b>=core),(a>=core)&(b<=absent),
                      (a<=absent)&(b<=absent)],["shared_core","case_associated","control_associated","low_both"],default="variable")
    total=run.matrix.sum(axis=1)
    return pd.DataFrame({"reaction_id":run.matrix.index,"control_frequency":a.to_numpy(),"case_frequency":b.to_numpy(),
                         "case_minus_control":(b-a).to_numpy(),"category":labels,"active_sample_count":total.to_numpy(),
                         "single_sample_only":total.to_numpy()==1})


def wilson(k,n,z=1.959963984540054):
    p=k/n;d=1+z*z/n
    center=(p+z*z/(2*n))/d
    half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return max(0.,center-half),min(1.,center+half)


def independent(run):
    c=run.matrix.loc[:,run.control_mask].sum(axis=1).to_numpy(dtype=int)
    a=run.matrix.loc[:,run.case_mask].sum(axis=1).to_numpy(dtype=int)
    n1=int(run.case_mask.sum());n0=int(run.control_mask.sum())
    if n1<2 or n0<2:raise ValueError("At least two independent biological samples per group required.")
    # Cache results: binary activity has few possible count pairs.
    cache={};records=[]
    for rid,x,y in zip(run.matrix.index,a,c):
        key=int(x),int(y)
        if key not in cache:
            x0,y0=key
            odd,p=fisher_exact([[x0,n1-x0],[y0,n0-y0]],alternative="two-sided")
            # Newcombe independent proportions interval, method 10 (Wilson).
            p1=x0/n1;p0=y0/n0
            l1,u1=wilson(x0,n1);l0,u0=wilson(y0,n0);d=p1-p0
            low=max(-1.,d-np.sqrt((p1-l1)**2+(u0-p0)**2))
            high=min(1.,d+np.sqrt((u1-p1)**2+(p0-l0)**2))
            # The Haldane correction is explicit and used for the approximate log-OR CI only.
            cells=np.array([x0,n1-x0,y0,n0-y0],dtype=float)
            corrected=bool((cells==0).any())
            if corrected:cells+=.5
            odds_ci=float(np.log(cells[0]*cells[3]/(cells[1]*cells[2])))
            se=float(np.sqrt((1/cells).sum()))
            cache[key]=(float(odd),float(p),d,low,high,float(np.exp(odds_ci-1.95996398454*se)),float(np.exp(odds_ci+1.95996398454*se)),corrected)
        odd,p,d,low,high,lo_or,hi_or,corrected=cache[key]
        records.append((rid,x,n1-x,y,n0-y,d,low,high,odd,lo_or,hi_or,corrected,p))
    result=pd.DataFrame(records,columns=["reaction_id","case_on","case_off","control_on","control_off","difference",
         "difference_ci95_low","difference_ci95_high","odds_ratio","odds_ci95_low_approx","odds_ci95_high_approx","odds_ci_continuity_correction","p_value"])
    result["p_bh"]=bh(result.p_value);return result.sort_values("p_value",kind="stable")


def paired(before,after,*,group=None):
    # No silent intersection, dropped patients or unknown cross-run model equivalence.
    if (before.control,before.case)!=(after.control,after.case):
        raise ValueError("Paired comparison needs identical cohort orientation.")
    if not before.model_identity or before.model_identity!=after.model_identity:
        raise ValueError("Paired analysis requires identical recorded model hashes.")
    if set(before.matrix.index)!=set(after.matrix.index) or set(before.matrix.columns)!=set(after.matrix.columns):
        raise ValueError("Paired analyses require identical reaction and sample IDs.")
    if any(before.groups[s]!=after.groups[s] for s in before.matrix.columns):raise ValueError("Paired sample group assignments differ.")
    samples=[s for s in before.matrix.columns if not group or before.groups[s]==group]
    if len(samples)<2:raise ValueError("Need at least two matched biological pairs.")
    a=before.matrix.loc[:,samples].to_numpy(dtype=np.uint8)
    b=after.matrix.reindex(index=before.matrix.index,columns=samples).to_numpy(dtype=np.uint8)
    gain=((a==0)&(b==1)).sum(axis=1)
    loss=((a==1)&(b==0)).sum(axis=1)
    cache={}
    for x,y in set(zip(gain,loss)):
        cache[x,y]=float(binomtest(int(x),int(x+y),.5).pvalue) if x+y else 1.
    p=np.array([cache[x,y] for x,y in zip(gain,loss)])
    result=pd.DataFrame({"reaction_id":before.matrix.index,"n_pairs":len(samples),"gained":gain,"lost":loss,
                         "net_fraction_change":(gain.astype(float)-loss)/len(samples),"p_value":p,"p_bh":bh(p)})
    return result.sort_values("p_value",kind="stable")


def feature_matrix(run,features,min_size=2,max_size=None):
    """Binary incidence; repeated memberships never inflate feature scores."""
    idx={r:i for i,r in enumerate(run.matrix.index)}
    labels=[];sizes=[];rows=[];cols=[];weights=[]
    for name,members in sorted(features.items(),key=lambda x:str(x[0])):
        ids=sorted({idx[x] for x in members if x in idx})
        if len(ids)<min_size or (max_size is not None and len(ids)>max_size):continue
        i=len(labels);labels.append(str(name));sizes.append(len(ids))
        rows.extend([i]*len(ids));cols.extend(ids);weights.extend([1/len(ids)]*len(ids))
    if not labels:raise ValueError("No eligible features after filtering.")
    if len(labels)*len(run.matrix.columns)>12_000_000:raise ValueError("Feature matrix exceeds memory limit.")
    mat=sparse.csr_matrix((weights,(rows,cols)),shape=(len(labels),len(idx)))
    return labels,np.asarray(sizes),np.asarray(mat@run.matrix.to_numpy(dtype=np.float64))


def pathway_features(run):
    if run.subsystems is None:raise ValueError("Recorded subsystem mapping missing.")
    out={}
    for reaction,name in zip(run.subsystems.reaction_id,run.subsystems.SUBSYSTEM):
        if str(name).strip():out.setdefault(str(name),set()).add(str(reaction))
    return out


def permutation(run,features,*,min_size=2,max_size=None,permutations=1000,seed=20261225,
                exact_limit=10000):
    n=len(run.matrix.columns);ncase=int(run.case_mask.sum());ncontrol=n-ncase
    if ncase<2 or ncontrol<2:raise ValueError("At least two independent samples per group required.")
    if not 100<=int(permutations)<=10000:raise ValueError("Permutations must be 100–10,000.")
    if not 2<=int(min_size)<=500:raise ValueError("Minimum feature size must be 2–500.")
    if max_size is not None and max_size<min_size:raise ValueError("Maximum feature size must be >= minimum.")
    from science_solver_recovery import report,report_progress
    report("Building feature matrix and checking permutation scope")
    labels,sizes,mat=feature_matrix(run,features,min_size,max_size)
    obs=mat[:,run.case_mask].mean(axis=1)-mat[:,run.control_mask].mean(axis=1)
    total=mat.sum(axis=1)
    possible=comb(n,ncase)
    exact=possible<=exact_limit
    reps=possible if exact else int(permutations)
    rng=np.random.default_rng(seed)
    iterator=combinations(range(n),ncase) if exact else (rng.choice(n,ncase,replace=False) for _ in range(reps))
    exceed=np.zeros(len(labels),dtype=np.int64)
    # Chunked sample-label permutations; preserve correlations among reactions.
    # For large feature sets, avoid matrix-sized allocation per permutation.
    from itertools import islice
    chunk_size=max(1,min(64,2_000_000//len(labels)))
    done=0
    report_progress("Sample-label allocations",done,reps)
    while True:
        chunk=list(islice(iterator,chunk_size))
        if not chunk:break
        counts=np.zeros((n,len(chunk)),dtype=float)
        for j,indices in enumerate(chunk):counts[np.asarray(indices,dtype=int),j]=1.
        sums=mat@counts
        effects=sums/ncase-(total[:,None]-sums)/ncontrol
        exceed+=(np.abs(effects)>=np.abs(obs[:,None])-1e-12).sum(axis=1)
        done+=len(chunk)
        report_progress("Sample-label allocations processed",done,reps)
    p=exceed/reps if exact else (exceed+1)/(reps+1)
    result=pd.DataFrame({"feature":labels,"reaction_count":sizes,"case_minus_control_mean_activity":obs,
                         "p_value":p,"p_bh":bh(p),"null_draws":reps,"method":"exact_label" if exact else "monte_carlo_label",
                         "seed":seed})
    return result.sort_values("p_value",kind="stable"),{"method":"exact_label" if exact else "monte_carlo_label",
        "labels_possible":possible,"draws":reps,"seed":seed,"features_tested":len(labels),
        "p_resolution_lower_bound":1/reps if exact else 1/(reps+1),
        "caution":"Independent biological samples and exchangeable group labels assumed. Two-sided tests of mean binary reaction activity, not measured flux or metabolites. BH is applied separately to the tested feature family."}


def metabolite_features(run,model):
    if model.reference_only:
        raise ValueError("Metabolite tests require a model matching the recorded run SHA-256.")
    out={};valid=set(run.matrix.index)
    for species,rxns in model.neighbours.items():
        matched={r if r in valid else r.removeprefix("R_") for r in rxns}
        matched.intersection_update(valid)
        if matched:out[species]=matched
    return out


def reporter_metabolites(run,model,*,min_size=2,max_size=30,permutations=1000,seed=20261225):
    result,meta=permutation(run,metabolite_features(run,model),min_size=min_size,max_size=max_size,permutations=permutations,seed=seed)
    result.insert(1,"metabolite_name",result.feature.map(lambda x:model.species[x]["name"]))
    result.insert(2,"compartment",result.feature.map(lambda x:model.species[x]["compartment"]))
    meta["max_metabolite_degree"]=max_size
    meta["caution"]+=" Reporter-style neighbourhood test, not the original Reporter Features Z-score algorithm; does not infer metabolite concentration."
    return result,meta


def covariate_logistic(run,covariates,reactions):
    """Exploratory unpenalized logistic Wald tests, explicitly skipping unreliable fits."""
    from scipy.optimize import minimize
    ids=list(dict.fromkeys(reactions))
    if not 1<=len(ids)<=100 or not set(ids).issubset(run.matrix.index):raise ValueError("Preselect 1–100 valid reaction IDs.")
    if "sample_id" not in covariates or covariates.sample_id.duplicated().any():raise ValueError("Unique sample_id required.")
    if set(covariates.sample_id.astype(str))!=set(run.matrix.columns):raise ValueError("Covariate rows must match samples exactly.")
    values=covariates.set_index("sample_id").reindex(run.matrix.columns)
    if not 1<=len(values.columns)<=5:raise ValueError("Use 1–5 pre-specified numeric covariates.")
    z=values.apply(pd.to_numeric,errors="raise").to_numpy(float)
    if not np.isfinite(z).all() or (z.std(axis=0)==0).any():raise ValueError("Missing or constant covariate.")
    z=(z-z.mean(0))/z.std(0)
    X=np.column_stack([np.ones(len(z)),run.case_mask.astype(float),z])
    k=X.shape[1]
    if len(z)<max(30,10*k) or np.linalg.matrix_rank(X)!=k:raise ValueError("Insufficient samples or rank-deficient design; no adjusted test.")
    rows=[]
    for rid in ids:
        y=run.matrix.loc[rid].to_numpy(float)
        if min(y.sum(),len(y)-y.sum())<10*(k-1):
            rows.append({"reaction_id":rid,"status":"insufficient_events"});continue
        def obj(beta):
            a=X@beta;return float(np.logaddexp(0,a).sum()-y@a)
        def grad(beta):
            from scipy.special import expit
            return X.T@(expit(X@beta)-y)
        fit=minimize(obj,np.zeros(k),jac=grad,method="BFGS",options={"maxiter":500,"gtol":1e-7})
        from scipy.special import expit
        pp=expit(X@fit.x);W=pp*(1-pp);H=X.T@(W[:,None]*X)
        if (not fit.success and np.linalg.norm(grad(fit.x),np.inf)>1e-5) or np.max(np.abs(fit.x))>20 or np.linalg.cond(H)>1e8:
            rows.append({"reaction_id":rid,"status":"unstable_or_separated"});continue
        try:se=float(np.sqrt(np.linalg.inv(H)[1,1]))
        except (ValueError,np.linalg.LinAlgError):rows.append({"reaction_id":rid,"status":"singular"});continue
        if not np.isfinite(se) or se<=0:rows.append({"reaction_id":rid,"status":"invalid_se"});continue
        b=float(fit.x[1]);rows.append({"reaction_id":rid,"status":"ok","adjusted_log_odds_case":b,
            "adjusted_odds_ratio":float(np.exp(b)),"ci95_low":float(np.exp(b-1.95996398454*se)),
            "ci95_high":float(np.exp(b+1.95996398454*se)),"p_value":float(2*norm.sf(abs(b/se)))})
    out=pd.DataFrame(rows)
    if "p_value" not in out:out["p_value"]=np.nan
    # Include all pre-specified tests in correction (skipped ones as p=1; display NA).
    ok=out.p_value.notna();adjusted=bh(out.p_value.fillna(1).to_numpy())
    out["p_bh"]=np.where(ok,adjusted,np.nan)
    return out,{"n_samples":len(z),"covariates":list(values.columns),"preselected_reactions":len(ids),
                "caution":"Exploratory unpenalized logistic Wald tests. Numeric covariates and independent samples required. Event/design checks are screening heuristics, not a guarantee. Unreliable fits are omitted; no clinical prediction."}

def pathway_overrepresentation(run,features,*,alpha=.05,min_effect=.25,min_size=2,max_size=10000):
    """One-sided Fisher overrepresentation, separately for case/control-associated sets."""
    if not 0<alpha<=1 or not 0<=min_effect<=1:raise ValueError("Invalid enrichment selection threshold.")
    stats=independent(run).set_index("reaction_id")
    universe=set(stats.index);total=len(universe);rows=[]
    selections={"case":set(stats.index[(stats.p_bh<=alpha)&(stats.difference>0)&(stats.difference>=min_effect)]),
                "control":set(stats.index[(stats.p_bh<=alpha)&(stats.difference<0)&(-stats.difference>=min_effect)])}
    for name,members in sorted(features.items()):
        group=set(members)&universe;n=len(group)
        if not min_size<=n<=max_size:continue
        for direction,selected in selections.items():
            k=len(group&selected);other=len(selected)-k
            _,p=fisher_exact([[k,n-k],[other,total-n-other]],alternative="greater")
            rows.append({"feature":name,"direction":direction,"overlap":k,"feature_size":n,
                         "selected_size":len(selected),"universe_size":total,"p_value":float(p)})
    df=pd.DataFrame(rows,columns=["feature","direction","overlap","feature_size","selected_size","universe_size","p_value"])
    df["p_bh"]=bh(df.p_value)
    return df.sort_values("p_value",kind="stable"),{"reaction_bh_alpha":alpha,"minimum_absolute_activity_difference":min_effect,
        "selected_case":len(selections["case"]),"selected_control":len(selections["control"]),
        "caution":"Exploratory reaction-set overrepresentation; reactions are dependent and pathway memberships overlap. BH across both directions; sample-label permutation is the primary dependence-aware feature analysis."}
