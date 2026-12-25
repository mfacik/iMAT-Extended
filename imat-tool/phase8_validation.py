"""Controlled reconstruction comparison and independent biological validation."""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy import sparse
from phase5_flux import primary_floor,solve_lp,verify_flux
from science_model import lp,knockout,metabolic_tasks
from phase6_omics import numeric,ids

METHODS=("GIMME","FASTCORE","INIT","tINIT","MBA","mCADRE","Other")
TOL=1e-6
def jaccard(a,b):
    a=np.asarray(a,bool);b=np.asarray(b,bool)
    if a.shape!=b.shape:raise ValueError("Mask shape mismatch.")
    union=np.count_nonzero(a|b)
    return float(np.count_nonzero(a&b)/union) if union else 1.

def gimme_like(model,lb,ub,scores,threshold,c,fraction=.9,seconds=30,activity_threshold=1e-8):
    """GIMME-inspired weighted L1 low-expression flux minimization, then parsimonious tie-break.
    Missing scores remain unpenalized and explicitly reported. Not canonical GIMME reconstruction.
    """
    scores=np.asarray(scores,float);n=len(lb);threshold=float(threshold)
    if scores.shape!=(n,) or np.isinf(scores).any() or not np.isfinite(scores).any() or not np.isfinite(threshold) or threshold<0:raise ValueError("Finite expression threshold and matching scores required.")
    base,A,b,floor=primary_floor(model,lb,ub,c,"max",fraction,seconds)
    if base["value"]<=0:raise ValueError("GIMME-inspired retention requires a positive explicit objective optimum.")
    known=np.isfinite(scores)&(scores>=0)
    weights=np.where(known,np.maximum(threshold-scores,0),0.)
    I=sparse.eye(n,format="csr")
    eq=sparse.hstack([model.S,sparse.csr_matrix((model.S.shape[0],n))],format="csr")
    # v - t <= 0 and -v - t <= 0; t >= |v|.
    extra=sparse.vstack([sparse.hstack([I,-I]),sparse.hstack([-I,-I]),sparse.hstack([A,sparse.csr_matrix((1,n))])],format="csr")
    rhs=np.r_[np.zeros(2*n),b];lo=np.r_[lb,np.zeros(n)];hi=np.r_[ub,np.maximum(abs(lb),abs(ub))]
    penalty=np.r_[np.zeros(n),weights]
    x,status=solve_lp(penalty,eq,np.zeros(eq.shape[0]),lo,hi,extra,rhs,seconds)
    meta={"status":status,"method":"GIMME-inspired objective-retaining weighted absolute flux LP","primary_optimum":float(base["value"]),"retention":float(fraction),"threshold":threshold,"missing_score_count":int((~known).sum()),"caution":"Representative flux support only, not a canonical GIMME network; missing scores are unpenalized; no claim of uniqueness."}
    if x is None:return None,meta
    optimum=float(penalty@x)
    # The second LP must preserve the first objective, not consume an arbitrary
    # +1e-7 penalty allowance (larger than the default activity threshold).
    if not np.isfinite(optimum) or optimum < 0:
        meta.update(status="verification_failed",tie_break="invalid_first_penalty");return None,meta
    actual_first=float(weights@abs(x[:n]))
    if abs(actual_first-optimum)>TOL:
        meta.update(status="verification_failed",tie_break="first_penalty_mismatch");return None,meta
    zero_lock=optimum==0.0
    if zero_lock:
        # Nonnegative weights and t >= |v| imply t=v=0 for every positive
        # weight at an exact zero optimum. Encode this mathematically implied
        # restriction as fixed bounds, avoiding solver-dependent 1e-7 leakage.
        idx=np.flatnonzero(weights>0)
        if (lb[idx]>0).any() or (ub[idx]<0).any() or actual_first> TOL:
            meta.update(status="verification_failed",tie_break="zero_lock_bound_conflict");return None,meta
        lo=lo.copy();hi=hi.copy()
        lo[idx]=hi[idx]=lo[n+idx]=hi[n+idx]=0.
    extra=sparse.vstack([extra,sparse.csr_matrix(penalty.reshape(1,-1))],format="csr")
    x,status=solve_lp(np.r_[np.zeros(n),np.ones(n)],eq,np.zeros(eq.shape[0]),lo,hi,extra,np.r_[rhs,optimum],seconds)
    if x is None:meta.update(status=status,tie_break="not_proven",minimum_penalty=optimum);return None,meta
    v=x[:n];cost=float(weights@abs(v))
    if not verify_flux(model,lb,ub,v) or float(c@v)<floor-TOL or abs(cost-optimum)>TOL:raise RuntimeError("Independent GIMME-inspired flux verification failed.")
    # Never classify numerical leakage in a mathematically fixed zero reaction
    # as active. Reject an inconsistent result instead of rounding it away.
    if zero_lock and (cost!=0.0 or np.any(v[weights>0]!=0.0)):
        meta.update(status="verification_failed",tie_break="zero_lock_nonzero_flux",minimum_penalty=optimum);return None,meta
    meta.update(status="optimal",weighted_penalty=cost,minimum_penalty=optimum,achieved_objective=float(c@v),active_reactions=int((abs(v)>=activity_threshold).sum()),activity_threshold=activity_threshold,penalty_lock="exact",zero_penalty_fixed_reactions=int(np.count_nonzero(weights>0)) if zero_lock else 0)
    return pd.DataFrame({"reaction_id":model.reactions,"score":scores,"low_expression_weight":weights,"flux":v,"active":(abs(v)>=activity_threshold).astype(int)}),meta

def compare_masks(model,base_mask,external,*,sample,objective,seconds=30,expected_sha=None,lb=None,ub=None):
    """Exact complete reference reaction universe; imported method provenance is user-declared."""
    f=external.copy()
    for c in ("method","version","sample_id","model_sha256","reaction_id"):f[c]=ids(f[c])
    if not set(f.method)<=set(METHODS) or set(f.sample_id)!={sample} or set(f.model_sha256)!={expected_sha or model.sha}:raise ValueError("Imported method, sample or declared reference SHA mismatch.")
    f["active"]=numeric(f.active)
    if not f.active.isin([0,1]).all() or f.duplicated(["method","version","reaction_id"]).any():raise ValueError("Require unique complete binary masks.")
    a=np.asarray(base_mask,bool)
    if a.shape!=(len(model.reactions),):raise ValueError("Baseline shape mismatch.")
    base_lb=model.lb if lb is None else np.asarray(lb,float)
    base_ub=model.ub if ub is None else np.asarray(ub,float)
    rows=[];vectors={"reaction_id":model.reactions,"recorded_iMAT":a.astype(int)}
    def assess(name,version,b):
        lo=base_lb.copy();hi=base_ub.copy()
        if ((~b)&((lo>0)|(hi<0))).any():status="mandatory_bound_conflict";value=None
        else:
            lo[~b]=0;hi[~b]=0;s=lp(model,lo,hi,objective=objective,seconds=seconds);status=s["status"];value=s["value"]
        rows.append({"method":name,"version":version,"active_reactions":int(b.sum()),"shared_with_iMAT":int((a&b).sum()),"jaccard_to_iMAT":jaccard(a,b),"fba_status":status,"objective_value":value})
    assess("iMAT","recorded",a)
    groups=list(f.groupby(["method","version"],sort=True))
    if not 1<=len(groups)<=12:raise ValueError("1–12 external reconstruction masks.")
    for i,((name,version),g) in enumerate(groups,1):
        if set(g.reaction_id)!=set(model.reactions) or len(g)!=len(model.reactions):raise ValueError("Every imported mask must cover the exact reference reaction universe.")
        b=g.set_index("reaction_id").active.reindex(model.reactions).to_numpy(bool)
        assess(name,version,b);vectors["external_%02d"%i]=b.astype(int);rows[-1]["mask_column"]="external_%02d"%i
    return pd.DataFrame(rows),pd.DataFrame(vectors)

def binary_metrics(expected,predicted):
    expected=np.asarray(expected);predicted=np.asarray(predicted)
    if expected.shape!=predicted.shape or not np.isin(expected,[0,1]).all() or not np.isin(predicted,[0,1,-1]).all():raise ValueError("Binary truth and prediction (unknown -1) required.")
    known=predicted>=0;a=expected[known];b=predicted[known]
    tp=int(((a==1)&(b==1)).sum());tn=int(((a==0)&(b==0)).sum());fp=int(((a==0)&(b==1)).sum());fn=int(((a==1)&(b==0)).sum())
    def div(x,y):return x/y if y else None
    sensitivity=div(tp,tp+fn);specificity=div(tn,tn+fp)
    return {"total":len(expected),"evaluable":int(known.sum()),"unknown":int((~known).sum()),"coverage":div(int(known.sum()),len(expected)),
        "tp":tp,"tn":tn,"fp":fp,"fn":fn,"accuracy":div(tp+tn,len(a)),"sensitivity":sensitivity,"specificity":specificity,
        "balanced_accuracy":None if sensitivity is None or specificity is None else (sensitivity+specificity)/2,"precision":div(tp,tp+fp),
        "f1":div(2*tp,2*tp+fp+fn)}

def essentiality(model,lb,ub,data,objective_reaction,remaining_fraction=.1,seconds=30):
    f=data.copy()
    for c in ("gene_id","source","version"):f[c]=ids(f[c])
    f["expected_essential"]=numeric(f.expected_essential)
    if not f.expected_essential.isin([0,1]).all() or f.gene_id.duplicated().any() or len(f)>100 or not 0<=float(remaining_fraction)<1:raise ValueError("1–100 unique labeled genes and fraction [0,1) required.")
    rows=[]
    for row in f.to_dict("records"):
        prediction=-1;detail={}
        try:
            _,d=knockout(model,lb,ub,objective_reaction,genes=[row["gene_id"]],seconds=seconds)
            detail={k:d[k] for k in ("reference_value","knockout_value","knockout_status")}
            ref=d["reference_value"];ko=d["knockout_value"]
            if d["knockout_status"]=="optimal" and ref>0 and ko is not None:
                detail["remaining_fraction"]=ko/ref;prediction=int(ko/ref<=remaining_fraction+1e-9)
        except ValueError as exc:detail={"knockout_status":"undetermined","error":str(exc)}
        rows.append({**row,**detail,"predicted_essential":prediction})
    out=pd.DataFrame(rows)
    return out,binary_metrics(out.expected_essential,out.predicted_essential)

def validate_tasks(model,lb,ub,suite,seconds=20):
    if not isinstance(suite,dict) or not str(suite.get("source","")).strip() or not str(suite.get("version","")).strip():raise ValueError("Versioned task suite and source required.")
    tasks=suite["tasks"];truth=suite.get("expected",{})
    data,meta=metabolic_tasks(model,lb,ub,tasks,seconds)
    if set(truth)!=set(data.task) or not all(type(x) is int and x in (0,1) for x in truth.values()):raise ValueError("Every task requires an independent binary expected phenotype (0/1).")
    data["expected"]=data.task.map(truth)
    data["predicted"]=data.status.map({"PASS":1,"FAIL":0,"UNDETERMINED":-1})
    return data,{"source":suite["source"],"version":suite["version"],**meta,**binary_metrics(data.expected,data.predicted)}
