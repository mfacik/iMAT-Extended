"""Sparse, explicitly bounded MILPs for loopless fluxes, ROOM and controlled rescue."""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy import sparse
from native_milp import Problem
from science_milp import solve
from phase5_flux import verify_flux

class Builder:
    def __init__(self,model,lb,ub):
        self.n=len(lb);self.lb=list(map(float,lb));self.ub=list(map(float,ub))
        self.types=["continuous"]*self.n;self.names=[f"v{i}" for i in range(self.n)]
        self.c=[0.]*self.n
        S=model.S.tocoo();self.ri=list(map(int,S.row));self.ci=list(map(int,S.col));self.val=list(map(float,S.data))
        self.rlo=[0.]*S.shape[0];self.rhi=[0.]*S.shape[0]
    def variable(self,lo,hi,kind="continuous",obj=0.):
        j=len(self.lb);self.lb.append(float(lo));self.ub.append(float(hi));self.types.append(kind);self.names.append(f"a{j}");self.c.append(float(obj));return j
    def constraint(self,terms,lo=-np.inf,hi=np.inf):
        r=len(self.rlo);self.rlo.append(float(lo));self.rhi.append(float(hi))
        for j,v in terms:
            if v:self.ri.append(r);self.ci.append(int(j));self.val.append(float(v))
    def problem(self):
        A=sparse.csr_matrix((self.val,(self.ri,self.ci)),shape=(len(self.rlo),len(self.lb)))
        return Problem(A,np.array(self.lb),np.array(self.ub),np.array(self.rlo),np.array(self.rhi),tuple(self.types),tuple(self.names),np.array(self.c))

def loopless(model,lb,ub,c,direction,solver,seconds=60,potential_bound=1000.,epsilon=.01):
    P=float(potential_bound);eps=float(epsilon)
    if not 1<=P<=1e5 or not 1e-4<=eps<=1. or eps>=P:raise ValueError("Potential bound 1–100000; separation 0.0001–1.")
    b=Builder(model,lb,ub);sign=1 if direction=="max" else -1;b.c[:b.n]=(sign*c).tolist()
    mu=[b.variable(-P,P) for i in model.species]
    CSC=model.S.tocsc();active=[]
    for j,r in enumerate(model.reactions):
        if model.boundary[j] or (lb[j]==ub[j]==0):continue
        p,q=CSC.indptr[j:j+2];ids=CSC.indices[p:q];coefs=CSC.data[p:q]
        if not len(ids):raise ValueError("Empty internal stoichiometry: "+r)
        plus=b.variable(0,1,"binary") if ub[j]>0 else None
        minus=b.variable(0,1,"binary") if lb[j]<0 else None
        b.constraint([(j,1)]+([] if plus is None else [(plus,-max(0,float(ub[j])))]),hi=0.)
        b.constraint([(j,1)]+([] if minus is None else [(minus,-min(0,float(lb[j])))]),lo=0.)
        if plus is not None and minus is not None:b.constraint([(plus,1),(minus,1)],hi=1.)
        g=[(mu[int(i)],float(v)) for i,v in zip(ids,coefs)]
        M=P*float(np.abs(coefs).sum())+eps
        if plus is not None:b.constraint(g+[(plus,M)],hi=M-eps)
        if minus is not None:b.constraint(g+[(minus,-M)],lo=eps-M)
        active.append(j)
    x,status=solve(b.problem(),solver,seconds,strict_mip=True)
    meta={"status":status,"method":"bounded potential-certificate loopless MILP","solver":solver,
          "internal_reactions_constrained":len(active),"potential_bound":P,"potential_separation":eps,
          "caution":"All non-boundary nonclosed reactions are constrained. Finite artificial potential bounds may exclude additional flux states; these are not physical Gibbs energies. A failed or timed-out solve is not proof of biological infeasibility."}
    if x is None:return None,None,meta
    v=x[:b.n];potential=x[np.array(mu)]
    g=np.asarray(model.S.T@potential)
    constrained=np.array(active,dtype=int)
    if not verify_flux(model,lb,ub,v) or (g[constrained][v[constrained]>1e-6]>-eps+1e-6).any() or (g[constrained][v[constrained]<-1e-6]<eps-1e-6).any():
        raise ValueError("Loopless solution failed independent certificate check.")
    meta.update({"achieved_objective":float(c@v),"direction":direction,"certificate_verified":True})
    return v,pd.DataFrame({"metabolite_id":model.species,"artificial_potential":potential}),meta

def room(model,lb,ub,reference,c,solver,delta=.03,epsilon=.001,seconds=60):
    delta=float(delta);epsilon=float(epsilon);ref=np.asarray(reference,float)
    if not 0<=delta<=1 or not 1e-8<=epsilon<=1000 or ref.shape!=lb.shape or not np.isfinite(ref).all():raise ValueError("Invalid ROOM tolerances/reference.")
    b=Builder(model,lb,ub);vars=[];intervals=[]
    for j in range(len(lb)):
        d=delta*abs(ref[j])+epsilon;lo=ref[j]-d;hi=ref[j]+d
        y=b.variable(0,1,"binary",obj=-1);vars.append(y);intervals.append((lo,hi))
        b.constraint([(j,1),(y,-max(0.,float(ub[j])-hi))],hi=hi)
        b.constraint([(j,1),(y,max(0.,lo-float(lb[j])))],lo=lo)
    x,status=solve(b.problem(),solver,seconds,strict_mip=True)
    meta={"status":status,"method":"ROOM binary change minimization","solver":solver,"delta_relative":delta,"epsilon_absolute":epsilon,
          "caution":"Minimizes number of flux deviations outside the chosen reference tolerance bands; not a post-knockout maximum-growth model."}
    if x is None:return None,None,meta
    v=x[:len(lb)];z=np.rint(x[vars]).astype(int);intervals=np.asarray(intervals)
    if not verify_flux(model,lb,ub,v) or ((z==0)&((v<intervals[:,0]-1e-6)|(v>intervals[:,1]+1e-6))).any():raise ValueError("ROOM verification failed.")
    meta.update(achieved_objective=float(c@v),changed_reactions=int(z.sum()))
    detail=pd.DataFrame({"reaction_id":model.reactions,"reference_flux":ref,"scenario_flux":v,"band_lower":intervals[:,0],"band_upper":intervals[:,1],"room_changed":z})
    return v,detail,meta

def candidate_list(model,draft_lb,draft_ub,lb,ub,c,excluded=(),limit=100):
    """Rank inactive reference internal reactions by one/two-hop objective neighbourhood; no inference of missing biology."""
    if not 1<=int(limit)<=500:raise ValueError("Candidate list limit 1–500.")
    idx=model.rxindex;excluded=set(excluded);S=model.S.tocsc();R=model.S.tocsr()
    seeds=set(S[:,np.flatnonzero(c)].nonzero()[0]);near=set(seeds)
    # Expand one hop through non-hub metabolites; keep only the reference reaction candidates.
    for i in list(seeds):
        a,b=R.indptr[i:i+2]
        if b-a<=80:
            for j in R.indices[a:b]:
                p,q=S.indptr[j:j+2];near.update(S.indices[p:q])
    rows=[]
    for j,r in enumerate(model.reactions):
        if r in excluded or model.boundary[j] or not (draft_lb[j]==draft_ub[j]==lb[j]==ub[j]==0) or model.lb[j]>0 or model.ub[j]<0 or model.lb[j]==model.ub[j]==0:continue
        a,b=S.indptr[j:j+2];mets=set(S.indices[a:b])
        adjacent=len(mets&seeds);secondary=len(mets&near)
        rows.append({"reaction_id":r,"reaction_name":model.names.get(r,r),"reference_lower":float(model.lb[j]),"reference_upper":float(model.ub[j]),
                     "direct_objective_metabolites":adjacent,"near_objective_metabolites":secondary,"ranking":"structural only; not evidence of rescue"})
    rows.sort(key=lambda x:(-x["direct_objective_metabolites"],-x["near_objective_metabolites"],x["reaction_id"]))
    return pd.DataFrame(rows[:int(limit)],columns=["reaction_id","reaction_name","reference_lower","reference_upper","direct_objective_metabolites","near_objective_metabolites","ranking"])

def gapfill(model,lb,ub,draft_lb,draft_ub,c,direction,target,candidates,excluded,solver,seconds=60,penalties=None):
    candidates=list(dict.fromkeys(candidates));ex=set(excluded);idx=model.rxindex
    penalties={} if penalties is None else penalties
    if not isinstance(penalties,dict) or not set(penalties).issubset(candidates):raise ValueError("Penalty keys must be explicit candidates.")
    if not 1<=len(candidates)<=500:raise ValueError("Explicitly select 1–500 reference candidates.")
    if not np.isfinite(float(target)):raise ValueError("Finite explicit target required.")
    b=Builder(model,lb,ub);variables={};costs={}
    for r in candidates:
        if r not in idx or r in ex:raise ValueError("Unknown or excluded candidate: "+r)
        j=idx[r]
        if model.boundary[j] or not (draft_lb[j]==draft_ub[j]==lb[j]==ub[j]==0) or model.lb[j]>0 or model.ub[j]<0 or model.lb[j]==model.ub[j]==0:
            raise ValueError("Candidate must be an inactive, non-boundary, nonmandatory reference reaction: "+r)
        cost=float(penalties.get(r,1.))
        if not np.isfinite(cost) or not .001<=cost<=100000:raise ValueError("Candidate penalties must be finite and positive (0.001–100000).")
        costs[r]=cost;b.lb[j]=float(model.lb[j]);b.ub[j]=float(model.ub[j])
        z=b.variable(0,1,"binary",obj=-cost);variables[r]=z
        b.constraint([(j,1),(z,-float(model.ub[j]))],hi=0.)
        b.constraint([(j,1),(z,-float(model.lb[j]))],lo=0.)
    sign=1 if direction=="max" else -1
    b.constraint([(j,sign*v) for j,v in enumerate(c)],lo=sign*float(target))
    x,status=solve(b.problem(),solver,seconds,strict_mip=True)
    meta={"status":status,"method":"minimum-penalty restoration of explicit inactive reference reactions","solver":solver,
          "candidate_count":len(candidates),"target":float(target),"direction":direction,
          "caution":"This searches only the explicit candidate set and restores existing reference reactions. It does not add new biochemical reactions or edit the model; gene knockout and user-closed reactions remain excluded."}
    if x is None:return None,None,meta
    selected=[r for r,z in variables.items() if round(float(x[z]))==1]
    v=x[:len(lb)];lo=np.array(lb,copy=True);hi=np.array(ub,copy=True)
    for r in selected:j=idx[r];lo[j]=model.lb[j];hi[j]=model.ub[j]
    if not verify_flux(model,lo,hi,v) or sign*(float(c@v)-float(target))<-1e-6:
        raise ValueError("Rescue solution failed independent flux/target verification.")
    rows=[{"reaction_id":r,"selected":r in selected,"reference_lower":float(model.lb[idx[r]]),"reference_upper":float(model.ub[idx[r]]),
          "candidate_penalty":costs[r],"flux":float(v[idx[r]])} for r in candidates]
    meta.update(selected_reactions=selected,total_penalty=float(sum(costs[r] for r in selected)),achieved_objective=float(c@v),model_modified=False)
    return v,pd.DataFrame(rows),meta
