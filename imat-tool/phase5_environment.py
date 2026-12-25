"""Explicit, reversible scenario bounds and weighted objectives for static SBML models."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from science_model import finite,gpr_active

TOL=1e-8
PROFILE={"name":"Original bounds","close_unlisted_uptake":False,"allow_exchange_widening":False,
         "allow_mandatory_override":False,"external_compartments":["e"],"exchange_bounds":{},"reaction_bounds":{}}
def template():
    return json.loads(json.dumps(PROFILE))

def exchange_catalog(model,external_compartments=("e",)):
    """One-metabolite boundary reactions, external compartment explicitly configured."""
    external=set(external_compartments); S=model.S.tocsc(); rows=[]
    for j,rid in enumerate(model.reactions):
        p,q=S.indptr[j:j+2]
        if not model.boundary[j] or q-p!=1:continue
        i=S.indices[p];sid=model.species[i];meta=model.species_info[sid];coef=float(S.data[p])
        rows.append({"reaction_id":rid,"reaction_name":model.names.get(rid,rid),"metabolite_id":sid,
                     "metabolite_name":meta.get("name",sid),"compartment":meta.get("compartment",""),
                     "is_external_exchange":meta.get("compartment","") in external,
                     "uptake_direction":"negative" if coef<0 else "positive","stoichiometry":coef})
    return pd.DataFrame(rows,columns=["reaction_id","reaction_name","metabolite_id","metabolite_name","compartment",
                                     "is_external_exchange","uptake_direction","stoichiometry"])

def objective(model,weights,direction):
    if direction not in ("max","min") or not isinstance(weights,dict) or not 1<=len(weights)<=100:
        raise ValueError("Choose max/min and explicitly specify 1–100 objective reaction weights.")
    index=model.rxindex;c=np.zeros(len(index))
    for rid,v in weights.items():
        if rid not in index:raise ValueError("Unknown objective reaction: "+str(rid))
        value=finite(v)
        if abs(value)>1e6:raise ValueError("Objective coefficient magnitude >1e6.")
        c[index[rid]]=value
    if not np.any(c):raise ValueError("Objective coefficients cannot all be zero.")
    return c

def apply_profile(model,base_lb,base_ub,profile):
    if not isinstance(profile,dict):raise ValueError("Profile must be a JSON object.")
    unknown=set(profile)-set(PROFILE)
    if unknown:raise ValueError("Unknown profile fields: "+", ".join(sorted(unknown)))
    cfg={**template(),**profile}
    if not isinstance(cfg["name"],str) or not cfg["name"].strip() or len(cfg["name"])>120:raise ValueError("Profile name is required (max 120 characters).")
    for k in ("close_unlisted_uptake","allow_exchange_widening","allow_mandatory_override"):
        if type(cfg[k]) is not bool:raise ValueError(k+" must be true/false.")
    compartments=cfg["external_compartments"]
    if not isinstance(compartments,list) or not compartments or not all(isinstance(v,str) and v for v in compartments):
        raise ValueError("External compartments must be a non-empty list of exact IDs.")
    exchange=exchange_catalog(model,compartments)
    exchanges={v["reaction_id"]:v for v in exchange.to_dict("records") if v["is_external_exchange"]}
    if not isinstance(cfg["exchange_bounds"],dict) or not isinstance(cfg["reaction_bounds"],dict):raise ValueError("Bounds must be JSON objects.")
    if set(cfg["exchange_bounds"])&set(cfg["reaction_bounds"]):raise ValueError("Use each reaction in only one profile section.")
    if cfg["exchange_bounds"] and not set(cfg["exchange_bounds"]).issubset(exchanges):
        raise ValueError("Exchange profile includes non-external or unknown reaction IDs: "+", ".join(sorted(set(cfg["exchange_bounds"])-set(exchanges))[:10]))
    idx=model.rxindex;lo=np.asarray(base_lb,float).copy();hi=np.asarray(base_ub,float).copy()
    if lo.shape!=model.lb.shape or hi.shape!=model.ub.shape or not np.isfinite(lo).all() or not np.isfinite(hi).all() or (lo>hi).any():
        raise ValueError("Invalid original scenario bounds.")
    changes={}
    def set_bounds(rid,a,b,kind):
        j=idx[rid];old_l,old_u=lo[j],hi[j]
        if a>b:raise ValueError("Incompatible bounds for "+rid)
        if max(abs(a),abs(b))>1e6:raise ValueError("Bound magnitude exceeds 1e6 for "+rid)
        if old_l==old_u==0 and (a!=0 or b!=0):
            raise ValueError("Profile cannot reopen a closed reaction; use explicit controlled rescue: "+rid)
        widen=a<old_l-TOL or b>old_u+TOL
        mandatory=(old_l>0 and a<old_l-TOL) or (old_u<0 and b>old_u+TOL)
        if widen and (kind!="exchange" or not cfg["allow_exchange_widening"]):
            raise ValueError("Widening bounds requires explicit exchange widening permission: "+rid)
        if mandatory and not cfg["allow_mandatory_override"]:
            raise ValueError("Relaxing a mandatory flux bound requires explicit permission: "+rid)
        if abs(a-old_l)>TOL or abs(b-old_u)>TOL:
            changes[rid]={"reaction_id":rid,"old_lower":float(old_l),"old_upper":float(old_u),
                          "new_lower":float(a),"new_upper":float(b),"reason":kind,"widened":bool(widen),"mandatory_override":bool(mandatory)}
        lo[j],hi[j]=a,b
    if cfg["close_unlisted_uptake"]:
        for rid,v in exchanges.items():
            if rid in cfg["exchange_bounds"]:continue
            j=idx[rid]
            a,b=lo[j],hi[j]
            if v["uptake_direction"]=="negative" and a<0:a=0.
            if v["uptake_direction"]=="positive" and b>0:b=0.
            if a>b:raise ValueError("Closing unlisted uptake conflicts with required flux: "+rid+". List it explicitly.")
            set_bounds(rid,a,b,"close_unlisted_uptake")
    for section,kind in (("exchange_bounds","exchange"),("reaction_bounds","reaction_tightening")):
        for rid,pair in cfg[section].items():
            if rid not in idx or not isinstance(pair,list) or len(pair)!=2:raise ValueError("Unknown reaction or invalid [lower, upper]: "+str(rid))
            j=idx[rid];a=lo[j] if pair[0] is None else finite(pair[0]);b=hi[j] if pair[1] is None else finite(pair[1])
            set_bounds(rid,a,b,kind)
    return lo,hi,pd.DataFrame(list(changes.values()),columns=["reaction_id","old_lower","old_upper","new_lower","new_upper","reason","widened","mandatory_override"]),cfg

def uptake_edit(model,profile,rid,capacity,base_lb,base_ub):
    """Convert a positive reaction-flux uptake cap into explicit signed bounds."""
    v=finite(capacity)
    if v<0:raise ValueError("Uptake capacity is nonnegative.")
    cfg={**template(),**profile};df=exchange_catalog(model,cfg["external_compartments"])
    match=df.loc[df.reaction_id.eq(rid)&df.is_external_exchange]
    if len(match)!=1:raise ValueError("Select a verified external exchange reaction.")
    j=model.rxindex[rid];row=match.iloc[0];a,b=float(base_lb[j]),float(base_ub[j])
    if row.uptake_direction=="negative":
        a=-v
        if a>b:
            if cfg["allow_mandatory_override"]:b=a
            else:raise ValueError("Uptake cap conflicts with required negative flux.")
    else:
        b=v
        if b<a:
            if cfg["allow_mandatory_override"]:a=b
            else:raise ValueError("Uptake cap conflicts with required positive flux.")
    cfg["exchange_bounds"]={**cfg["exchange_bounds"],rid:[a,b]}
    return cfg

def close_knockouts(model,lb,ub,genes=(),reactions=()):
    aliases={}
    for k,v in model.genes.items():aliases.setdefault(v,[]).append(k)
    ko=set()
    for g in genes:
        if g in model.genes:ko.add(g)
        elif len(aliases.get(g,[]))==1:ko.add(aliases[g][0])
        else:raise ValueError("Unknown or ambiguous gene product: "+str(g))
    ids=set(reactions)
    if not ids.issubset(model.rxindex):raise ValueError("Unknown knockout reaction.")
    ids.update(r for r,t in model.gprs.items() if not gpr_active(t,ko))
    lo,hi=np.array(lb,copy=True),np.array(ub,copy=True)
    for r in sorted(ids):
        j=model.rxindex[r]
        if lo[j]>0 or hi[j]<0:raise ValueError("KO conflicts with mandatory scenario bounds: "+r)
        lo[j]=hi[j]=0.
    return lo,hi,sorted(ids),sorted(ko)

def profile_sha(cfg):
    return hashlib.sha256(json.dumps(cfg,sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()
