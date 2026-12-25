"""Isolated original-TROPPO threshold, sensitivity and alternate-optimum experiments."""
from __future__ import annotations
import argparse
from dataclasses import replace
import importlib
import json
import os
from pathlib import Path
import time
import numpy as np
import pandas as pd
from scipy import sparse
from native_milp import Problem

os.environ["SYMPY_USE_CACHE"]="no"

class Captured:
    def __init__(self,S,var_types,lb,ub,b_lb,b_ub,var_names,**kwargs):
        self.A=sparse.csr_matrix(S);self.types=tuple(var_types);self.lb=np.array(lb,dtype=float);self.ub=np.array(ub,dtype=float)
        self.row_lb=np.array([-np.inf if v is None else v for v in b_lb],float)
        self.row_ub=np.array([np.inf if v is None else v for v in b_ub],float)
        self.names=tuple(var_names);self.c=None
    def set_objective(self,c,minimize):
        if minimize:raise ValueError("Expected original maximizing objective.")
        self.c=np.array(c,float)
    def problem(self):
        if self.c is None:raise ValueError("Generator did not set objective.")
        return Problem(self.A,self.lb,self.ub,self.row_lb,self.row_ub,self.types,self.names,self.c)

def construct(original,S,lb,ub,values,low,high,epsilon):
    from sparse_troppo import run_generator
    values=np.asarray(values,float)
    if not np.isfinite([low,high,epsilon]).all() or not 0<=low<high or epsilon<=0:
        raise ValueError("Require 0 <= low < high and epsilon > 0.")
    if values.shape!=(S.shape[1],) or np.isinf(values).any():raise ValueError("Invalid expression scores.")
    if not np.isfinite(values).any():raise ValueError("No finite reaction expression scores.")
    high_idx=np.flatnonzero(values>=high)
    low_idx=np.flatnonzero((values>=0)&(values<low))
    _,system=run_generator(original,S,lb,ub,high_idx,low_idx,epsilon,system_factory=Captured,optimizer_factory=lambda system:None,use_sparse=True)
    p=system.problem()
    return p,{"high_count":len(high_idx),"low_count":len(low_idx)}

def row(p,coeff,lower=-np.inf,upper=np.inf):
    vec=sparse.csr_matrix(np.asarray(coeff,float).reshape(1,-1))
    return replace(p,A=sparse.vstack([p.A,vec],format="csr"),row_lb=np.r_[p.row_lb,lower],row_ub=np.r_[p.row_ub,upper])

def solve(p,solver,seconds=60,*,strict_mip=False):
    solver=solver.upper()
    if solver=="CPLEX":
        from science_solver_recovery import cplex_solve
        x,status,message=cplex_solve(p,seconds)
        return x,status
    if solver=="SCIPY_TEST":
        # Modern SciPy MILP is used only by isolated development tests.
        from scipy.optimize import milp, Bounds, LinearConstraint
        result=milp(-p.c,integrality=np.array([0 if t=="continuous" else 1 for t in p.types]),
                    bounds=Bounds(p.lb,p.ub),constraints=LinearConstraint(p.A,p.row_lb,p.row_ub),
                    options={"time_limit":float(seconds),"mip_rel_gap":0.})
        if result.status==2:return None,"infeasible"
        if result.status!=0:return None,"not_proven_optimal"
        return p.validate(result.x,float(p.c@result.x)),"optimal"
    if solver in ("SCIP","HIGHS","CBC"):
        # Existing Phase 1 native adapters validate the original rows and prove optimality.
        # The isolated parent enforces the global wall-clock budget.
        from native_milp import _scip,_highs,_cbc
        fn={"SCIP":_scip,"HIGHS":_highs,"CBC":_cbc}[solver]
        try:x,obj=fn(p)
        except RuntimeError as exc:
            if "infeasible" in str(exc).lower() and "unbounded" not in str(exc).lower():return None,"infeasible"
            raise
        return p.validate(x,float(obj)),"optimal"
    if solver not in ("GUROBI","CPLEX","GLPK"):raise ValueError("Unsupported solver.")
    interface=importlib.import_module("optlang."+solver.lower()+"_interface")
    model=interface.Model(name="science_original_troppo")
    try:
        variables=[interface.Variable(n,lb=float(a) if np.isfinite(a) else None,ub=float(b) if np.isfinite(b) else None,type=t)
                   for n,a,b,t in zip(p.names,p.lb,p.ub,p.types)]
        model.add(variables);model.update()
        constraints=[interface.Constraint(0,lb=float(a) if np.isfinite(a) else None,ub=float(b) if np.isfinite(b) else None,name=f"c{i}")
                     for i,(a,b) in enumerate(zip(p.row_lb,p.row_ub))]
        model.add(constraints);model.update()
        for i,idx,values in p.rows():
            constraints[i].set_linear_coefficients({variables[int(j)]:float(v) for j,v in zip(idx,values)})
        obj=interface.Objective(0,direction="max");model.objective=obj
        model.objective.set_linear_coefficients({v:float(c) for v,c in zip(variables,p.c) if c})
        model.update()
        try:model.configuration.timeout=int(seconds)
        except (ValueError,AttributeError,NotImplementedError):pass
        try:model.configuration.tolerances.feasibility=1e-8
        except (ValueError,AttributeError,NotImplementedError):pass
        if solver=="GLPK" and strict_mip:
            # Big-M rows amplify GLPK's default integer tolerance (1e-5).
            # Tighten the engine, never the independent original-row validator.
            tolerances=model.configuration.tolerances
            tolerances.feasibility=1e-9
            tolerances.integrality=1e-12
        if solver=="GUROBI":
            model.problem.Params.MIPGap=0.
            model.problem.Params.MIPGapAbs=0.
            from science_solver_recovery import thread_count
            model.problem.Params.Threads=thread_count()
        elif solver=="CPLEX":
            model.problem.parameters.mip.tolerances.mipgap.set(0.)
            model.problem.parameters.mip.tolerances.absmipgap.set(0.)
            model.problem.parameters.threads.set(1)
        status=model.optimize()
        if status=="infeasible":return None,"infeasible"
        if status!="optimal":return None,str(status)
        x=np.array([v.primal for v in variables],float)
        return p.validate(x,float(model.objective.value)),"optimal"
    finally:
        # Each experiment is a separate process; release native objects before the next solve.
        if solver=="GUROBI":
            try:model.problem.dispose()
            except Exception:pass

def enumerate_optima(p,solver,n_reactions,count,recorded=None,threshold=1e-4,seconds=60,on_update=None):
    if not 2<=int(count)<=20:raise ValueError("Select 2–20 optimal indicator assignments.")
    idx=np.flatnonzero(np.array(p.types)=="binary")
    if not len(idx):raise ValueError("No binary objective indicators to enumerate.")
    x,status=solve(p,solver,seconds)
    if status!="optimal":raise ValueError("Initial optimum not proven: "+status)
    optimum=float(p.c@x)
    if recorded is not None and not np.isclose(optimum,float(recorded),atol=1e-5,rtol=0):
        raise ValueError(f"Original objective mismatch: recorded={recorded}, replay={optimum}. Alternative analysis stopped.")
    # Fix original objective exactly; enumeration cuts only distinguish indicator assignments.
    locked=row(p,p.c,round(optimum),round(optimum))
    if not np.isclose(optimum,round(optimum),atol=1e-5,rtol=0):raise ValueError("Expected integer objective score.")
    masks=[];scores=[];unique=set();stop="limit_reached"
    for i in range(int(count)):
        if i:
            x,status=solve(locked,solver,seconds)
            if status!="optimal":
                stop=status;break
        value=float(p.c@x)
        if not np.isclose(value,optimum,atol=1e-5,rtol=0):raise ValueError("Alternative violates objective lock.")
        mask=(np.abs(x[:n_reactions])>=threshold).astype(np.uint8)
        packed=np.packbits(mask).tobytes()
        if packed not in unique:unique.add(packed);masks.append(mask)
        scores.append(value)
        if on_update:on_update(masks,scores,"running")
        bits=np.rint(x[idx]).astype(int);cut=np.zeros(len(p.c));cut[idx]=np.where(bits==1,-1,1)
        locked=row(locked,cut,1-int(bits.sum()),np.inf)
    if on_update:on_update(masks,scores,stop)
    return masks,{"objective":optimum,"indicator_assignments":len(scores),"distinct_activity_masks":len(masks),
                  "activity_threshold":threshold,"stop_reason":stop,
                  "caution":"Distinct binary iMAT indicator assignments, not exhaustive flux-vector enumeration. Unique activity masks use the explicit threshold, not the legacy 1e-8 extraction. Frequency is descriptive, not a probability."}

def save_result(output,frames,meta):
    output.mkdir(parents=True,exist_ok=True)
    for name,df in frames.items():
        path=output/(name+".tsv");temp=path.with_suffix(".tmp");df.to_csv(temp,sep="\t",index=False);temp.replace(path)
    path=output/"result.json";temp=path.with_suffix(".tmp")
    temp.write_text(json.dumps(meta,indent=2,ensure_ascii=False,allow_nan=False),encoding="utf-8");temp.replace(path)

def load_inputs(req):
    from phase3_analysis import load_run,file_for
    from science_model import load_run_model
    run=load_run({"path":Path(req["run_path"]),"complete":True,"status":"complete"})
    if run.solver.upper()=="MOCK":raise ValueError("Scientific iMAT replay is unavailable for simulated MOCK analyses.")
    m=load_run_model(run,req["model_path"])
    sample=req["sample"]
    if sample not in run.matrix.columns:raise ValueError("Unknown sample.")
    score_path=file_for(run.root,"reaction_scores.tsv")
    scores=pd.read_csv(score_path,sep="\t",usecols=["reaction_id",sample],dtype={"reaction_id":str})
    if scores.reaction_id.duplicated().any() or set(scores.reaction_id)!=set(m.reactions):raise ValueError("Reaction score IDs do not match verified model.")
    values=pd.to_numeric(scores.set_index("reaction_id").reindex(m.reactions)[sample],errors="raise").to_numpy(dtype=float)
    cuts=pd.read_csv(file_for(run.root,"expression_cutoffs.tsv"),sep="\t").set_index("metric").value
    if cuts.index.duplicated().any():raise ValueError("Duplicate cutoff fields.")
    low=float(cuts["low_cutoff"]);high=float(cuts["high_cutoff"])
    summaries=pd.read_csv(file_for(run.root,"sample_summary.tsv"),sep="\t",dtype={"sample_id":str})
    hit=summaries.loc[summaries.sample_id.eq(sample)]
    if len(hit)!=1 or str(hit.iloc[0].troppo_status)!="optimal":raise ValueError("Recorded sample optimum not available.")
    import hashlib
    for name in ("reaction_scores.tsv","expression_cutoffs.tsv","sample_summary.tsv"):
        run.source_files[name]=hashlib.sha256(file_for(run.root,name).read_bytes()).hexdigest()
    return run,m,values,low,high,float(hit.iloc[0].imat_objective)

def execute(req,output):
    from science_solver_recovery import report,report_progress
    report("Loading verified original TROPPO replay inputs")
    from troppo.methods.reconstruction.imat import IMAT
    run,m,values,low,high,recorded=load_inputs(req)
    solver=req["solver"].upper()
    if solver not in ("GLPK","SCIP","HIGHS","CBC","GUROBI","CPLEX"):raise ValueError("Select an installed solver.")
    seconds=int(req.get("solve_seconds",60))
    mode=req["mode"]
    common={"mode":mode,"sample":req["sample"],"solver":solver,"recorded_solver":run.solver,"recorded_objective":recorded,
            "source_model_sha256":m.sha,"source_files":run.source_files,
            "recorded_low":low,"recorded_high":high,"recorded_epsilon":1.}
    if mode=="alternatives":
        report("Constructing identical sparse TROPPO MILP for alternatives")
        p,_=construct(IMAT.generate_imat_problem,m.S,m.lb,m.ub,values,low,high,1.)
        report_progress("Alternative assignments",0,req["count"])
        def update(masks,scores,stop):
            report_progress(f"Verified indicator assignments · {stop}",len(scores),req["count"])
            freq=np.mean(masks,axis=0) if masks else np.zeros(len(m.reactions))
            table=pd.DataFrame({"reaction_id":m.reactions,"unique_mask_activity_frequency":freq})
            vectors=pd.DataFrame(np.array(masks).T if masks else np.zeros((len(m.reactions),0)),columns=[f"mask_{i+1}" for i in range(len(masks))])
            vectors.insert(0,"reaction_id",m.reactions)
            save_result(output,{"alternative_frequency":table,"alternative_masks":vectors},
                        {**common,"indicator_assignments":len(scores),"distinct_activity_masks":len(masks),"objectives":scores,
                         "activity_threshold":1e-4,"stop_reason":stop,"caution":"Indicator-assignment enumeration; unique masks at explicit 1e-4 activity threshold. Not exhaustive biological probabilities."})
        _,meta=enumerate_optima(p,solver,len(m.reactions),req["count"],recorded=recorded,on_update=update,seconds=seconds)
        path=output/"result.json";stored=json.loads(path.read_text());stored.update(meta);save_result(output,{},stored)
    elif mode in ("threshold","sensitivity"):
        scenarios=req["scenarios"]
        if not isinstance(scenarios,list) or not 1<=len(scenarios)<=12:raise ValueError("Provide 1–12 explicit threshold scenarios.")
        report_progress("Threshold scenarios",0,len(scenarios))
        rows=[];vectors={};baseline=run.matrix[req["sample"]].reindex(m.reactions).to_numpy()==1
        for i,t in enumerate(scenarios,1):
            report(f"Constructing threshold scenario {i}/{len(scenarios)}")
            l,h,e=map(float,(t["low"],t["high"],t["epsilon"]))
            p,counts=construct(IMAT.generate_imat_problem,m.S,m.lb,m.ub,values,l,h,e)
            x,status=solve(p,solver,seconds)
            objective=None;jaccard=None;n=None
            if status=="optimal":
                mask=(np.abs(x[:len(m.reactions)])>=1e-8);n=int(mask.sum())
                # A baseline replay must agree in objective, not necessarily in activity mask.
                if l==low and h==high and e==1 and not np.isclose(float(p.c@x),recorded,atol=1e-5,rtol=0):
                    raise ValueError("Baseline replay objective mismatch.")
                objective=float(p.c@x);union=int((mask|baseline).sum());jaccard=float((mask&baseline).sum()/union) if union else 1.
                vectors[f"scenario_{i}"]=mask.astype(np.uint8)
            rows.append({"scenario":i,"low":l,"high":h,"epsilon":e,"status":status,"objective":objective,"active_reactions":n,"jaccard_to_recorded_mask":jaccard,**counts})
            df=pd.DataFrame(vectors,index=m.reactions).rename_axis("reaction_id").reset_index()
            save_result(output,{"threshold_scenarios":pd.DataFrame(rows),"scenario_masks":df},{**common,"requested":len(scenarios),"completed":len(rows),"stop_reason":"running","caution":"Selected-sample experimental reruns only. Objective scores between different thresholds are not directly comparable. Original run and checkpoints are unchanged."})
            report_progress("Threshold scenarios processed",len(rows),len(scenarios))
        path=output/"result.json";stored=json.loads(path.read_text());stored["stop_reason"]="completed";save_result(output,{},stored)
    else:raise ValueError("Unknown experiment.")

if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("--request",type=Path,required=True);parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args();execute(json.loads(args.request.read_text(encoding="utf-8")),args.output)
