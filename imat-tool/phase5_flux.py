"""Sparse verified LP analyses and explicit sampling; no change to the original model."""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linprog
from science_model import lp

TOL=1e-6
def verify_flux(model,lb,ub,x,threshold=TOL):
    x=np.asarray(x,float)
    return bool(x.shape==np.asarray(lb).shape and np.isfinite(x).all() and
        (x>=lb-threshold).all() and (x<=ub+threshold).all() and
        (not model.S.shape[0] or np.max(np.abs(model.S@x))<=threshold))

def solve_lp(c,A_eq,b_eq,lb,ub,A_ub=None,b_ub=None,seconds=30):
    if not 1<=float(seconds)<=300:raise ValueError("LP seconds must be 1–300.")
    if (np.asarray(lb)>np.asarray(ub)).any():return None,"infeasible_bounds"
    from science_solver_recovery import robust_lp
    result=robust_lp(A_eq,lb,ub,c,"min",A_ub,b_ub,seconds,scipy_solver=linprog,eq_rhs=b_eq)
    return result["x"],result["status"]

def primary_floor(model,lb,ub,c,direction,fraction,seconds):
    if not 0<=float(fraction)<=1:raise ValueError("Objective retention fraction 0–1 required.")
    base=lp(model,lb,ub,objective=c,direction=direction,seconds=seconds)
    if base["status"]!="optimal":raise ValueError("Primary objective not proven: "+base["status"])
    opt=float(base["value"])
    # Fraction is relative to absolute optimum magnitude; valid for signed and min objectives.
    sign=1. if direction=="max" else -1.
    floor=sign*opt-(1-float(fraction))*abs(opt)
    return base,sparse.csr_matrix((-sign*c).reshape(1,-1)),np.array([-floor]),floor

def flux_table(model,x):
    return pd.DataFrame({"reaction_id":model.reactions,"reaction_name":[model.names.get(r,r) for r in model.reactions],
                         "flux":x}) if x is not None else pd.DataFrame(columns=["reaction_id","reaction_name","flux"])

def weighted_fba(model,lb,ub,c,direction,seconds=30):
    s=lp(model,lb,ub,objective=c,direction=direction,seconds=seconds)
    return flux_table(model,s["x"]),{k:v for k,v in s.items() if k!="x"}

def weighted_fva(model,lb,ub,c,direction,ids,fraction=1.,seconds=30):
    ids=list(dict.fromkeys(ids));idx=model.rxindex
    if not 1<=len(ids)<=500 or not set(ids).issubset(idx):raise ValueError("Choose 1–500 valid reaction IDs.")
    base,A,b,floor=primary_floor(model,lb,ub,c,direction,fraction,seconds)
    from science_solver_recovery import report_progress
    rows=[]
    report_progress("Weighted FVA reaction pairs",0,len(ids))
    for rid in ids:
        vector=np.zeros(len(c));vector[idx[rid]]=1
        a=lp(model,lb,ub,objective=vector,direction="min",A_ub=A,b_ub=b,seconds=seconds)
        bres=lp(model,lb,ub,objective=vector,direction="max",A_ub=A,b_ub=b,seconds=seconds)
        rows.append({"reaction_id":rid,"minimum":a["value"],"maximum":bres["value"],"min_status":a["status"],"max_status":bres["status"]})
        report_progress("Weighted FVA pairs processed",len(rows),len(ids))
    return pd.DataFrame(rows),{"primary_optimum":base["value"],"signed_primary_floor":floor,"retention":fraction,"tested":len(rows)}

def pfba(model,lb,ub,c,direction,fraction=1.,seconds=30):
    base,A,b,floor=primary_floor(model,lb,ub,c,direction,fraction,seconds)
    n=len(c);I=sparse.eye(n,format="csr");Z=sparse.csr_matrix((model.S.shape[0],n))
    eq=sparse.hstack([model.S,Z],format="csr")
    constraints=sparse.vstack([sparse.hstack([I,-I]),sparse.hstack([-I,-I]),sparse.hstack([A,sparse.csr_matrix((1,n))])],format="csr")
    x,status=solve_lp(np.r_[np.zeros(n),np.ones(n)],eq,np.zeros(eq.shape[0]),np.r_[lb,np.zeros(n)],
                      np.r_[ub,np.maximum(abs(lb),abs(ub))],constraints,np.r_[np.zeros(2*n),b],seconds)
    v=None if x is None else x[:n]
    return v,{"status":status,"primary_optimum":base["value"],"signed_primary_floor":floor,"retention":fraction,
              "achieved_objective":None if v is None else float(c@v),"total_absolute_flux":None if v is None else float(np.abs(v).sum())}

def linear_moma(model,lb,ub,reference,c,seconds=30):
    n=len(lb);ref=np.asarray(reference,float);I=sparse.eye(n,format="csr")
    if ref.shape!=(n,) or not np.isfinite(ref).all():raise ValueError("Invalid reference flux vector.")
    eq=sparse.hstack([model.S,sparse.csr_matrix((model.S.shape[0],n))],format="csr")
    A=sparse.vstack([sparse.hstack([I,-I]),sparse.hstack([-I,-I])],format="csr")
    maxima=np.maximum(abs(lb-ref),abs(ub-ref))
    x,status=solve_lp(np.r_[np.zeros(n),np.ones(n)],eq,np.zeros(eq.shape[0]),np.r_[lb,np.zeros(n)],np.r_[ub,maxima],A,np.r_[ref,-ref],seconds)
    v=None if x is None else x[:n]
    return v,{"status":status,"method":"linear MOMA (L1)","achieved_objective":None if v is None else float(c@v),
              "absolute_adjustment":None if v is None else float(np.abs(v-ref).sum()),
              "caution":"Reference-relative adjustment; no requirement to maximize the primary objective after perturbation."}

def compare_fluxes(model,a,b,c,threshold=1e-6):
    a=np.asarray(a,float);b=np.asarray(b,float)
    if a.shape!=b.shape or a.shape!=(len(c),) or not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError("Aligned finite fluxes required.")
    d=b-a;rows=pd.DataFrame({"reaction_id":model.reactions,"reference_flux":a,"scenario_flux":b,"difference":d,"absolute_difference":abs(d),
        "direction_reversal":((a>threshold)&(b<-threshold))|((a<-threshold)&(b>threshold)),"activated":(abs(a)<=threshold)&(abs(b)>threshold),
        "deactivated":(abs(a)>threshold)&(abs(b)<=threshold)})
    return rows.sort_values("absolute_difference",ascending=False),{"reference_objective":float(c@a),"scenario_objective":float(c@b),
        "l1_change":float(abs(d).sum()),"l2_change":float(np.linalg.norm(d)),"changed_fluxes":int((abs(d)>threshold).sum()),
        "caution":"Deterministic model predictions; alternative optima can alter flux differences. Not statistical differential flux."}
