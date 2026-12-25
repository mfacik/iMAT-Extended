"""Isolated Phase 5 execution; persists verified outputs and provenance separately."""
from __future__ import annotations
import argparse,json,os
from pathlib import Path
import numpy as np
import pandas as pd
from phase3_analysis import load_run
from science_model import load_run_model,draft_bounds,lp,metabolic_tasks,export_sbml
from science_milp import save_result
from phase5_environment import apply_profile,close_knockouts,objective,exchange_catalog,profile_sha
from phase5_flux import weighted_fba,weighted_fva,pfba,linear_moma,compare_fluxes,flux_table
from phase5_milp import loopless,room,candidate_list,gapfill
from phase5_sampling import sparse_sampling,achr_sampling,quadratic_moma,summary,compare_distributions

def bound_table(m,lb,ub):
    return pd.DataFrame({"reaction_id":m.reactions,"lower":lb,"upper":ub})

def execute(request,out):
    from science_solver_recovery import report
    report("Loading completed run and validating operation inputs")
    r=load_run({"path":Path(request["run_path"]),"complete":True,"status":"complete"})
    if r.solver.upper()=="MOCK":raise ValueError("MOCK analyses cannot be used.")
    m=load_run_model(r,request["model_path"],reference=bool(request.get("reference",False)))
    draft_l,draft_u,scope=draft_bounds(m,r,request["sample"])
    mode=request["mode"];seconds=int(request.get("seconds",30));solver=request.get("solver","GLPK").upper()
    if not 1<=seconds<=300:raise ValueError("LP time limit 1–300 seconds.")
    if solver not in ("GLPK","SCIP","HIGHS","CBC","CPLEX","GUROBI"):raise ValueError("Select an installed solver.")
    solver_seconds=int(request.get("solver_seconds",300))
    if not 1<=solver_seconds<=7200:raise ValueError("MILP time limit 1–7200 seconds.")
    report("Applying explicit environment profile and perturbations")
    profile=request["profile"];l,u,changes,profile=apply_profile(m,draft_l,draft_u,profile)
    lo,hi,ko,genes=close_knockouts(m,l,u,request.get("genes",[]),request.get("reactions",[]))
    catalog=exchange_catalog(m,profile["external_compartments"])
    catalog=catalog.merge(bound_table(m,lo,hi),on="reaction_id",how="left")
    meta={"operation":mode,"state":"running","run":r.label,"sample":request["sample"],"scope":scope,"model_sha256":m.sha,
          "run_model_sha256":r.model_identity,"source_sha256":r.source_files,"warnings":r.warnings,
          "reference_only":m.reference_only,"profile":profile,"profile_sha256":profile_sha(profile),"knockout_genes":genes,
          "knockout_reactions":ko,"lp_engine":"Native highspy when available, with SciPy HiGHS/CPLEX numerical recovery (see worker.log)","selected_milp_solver":solver,"lp_seconds_per_call":seconds,
          "original_model_and_run_unchanged":True}
    out.mkdir(parents=True,exist_ok=True)
    (out/"profile.json").write_text(json.dumps(profile,indent=2,ensure_ascii=False,allow_nan=False),encoding="utf-8")
    save_result(out,{"environment_changes":changes,"effective_bounds":bound_table(m,lo,hi),"exchange_inventory":catalog},meta)
    c=None;direction=request.get("direction","max");frames={};detail={}
    if mode!="environment" or request.get("objective"):
        c=objective(m,request["objective"],direction)
        meta.update(objective_weights=request["objective"],objective_direction=direction)
    report("Running metabolic simulation: "+mode)
    if mode=="environment":
        if c is None:
            result=lp(m,lo,hi,seconds=seconds);detail={"status":result["status"],"feasibility_only":True}
        else:frames["fluxes"],detail=weighted_fba(m,lo,hi,c,direction,seconds)
    elif mode=="fba":
        frames["fluxes"],detail=weighted_fba(m,lo,hi,c,direction,seconds)
    elif mode=="fva":
        frames["flux_ranges"],detail=weighted_fva(m,lo,hi,c,direction,request["ids"],float(request["fraction"]),seconds)
    elif mode=="pfba":
        vector,detail=pfba(m,lo,hi,c,direction,float(request["fraction"]),seconds);frames["fluxes"]=flux_table(m,vector)
    elif mode=="loopless":
        vector,certificate,detail=loopless(m,lo,hi,c,direction,solver,solver_seconds,request["potential_bound"],request["potential_epsilon"])
        frames["fluxes"]=flux_table(m,vector)
        if certificate is not None:frames["potential_certificate"]=certificate
    elif mode=="sampling":
        settings=dict(count=int(request["count"]),burn=int(request["burn"]),thin=int(request["thin"]),seed=int(request["seed"]),seconds=seconds)
        if request["sampling_method"]=="achr":
            draws,detail=achr_sampling(m,lo,hi,c,direction,float(request["fraction"]),solver=solver,**settings)
        elif request["sampling_method"]=="sparse":
            draws,detail=sparse_sampling(m,lo,hi,c,direction,float(request["fraction"]),warmup=int(request["warmup"]),**settings)
        else:raise ValueError("Unknown sampling method.")
        frames["flux_distribution"]=summary(m,draws)
        frames["sampled_fluxes"]=pd.DataFrame(draws,columns=m.reactions).rename_axis("draw_id").reset_index()
    elif mode=="compare" and request.get("comparison_method")=="sampling":
        l2,u2,ch2,p2=apply_profile(m,draft_l,draft_u,request["comparison_profile"])
        l2,u2,_,_=close_knockouts(m,l2,u2,request.get("genes",[]),request.get("reactions",[]))
        options=dict(count=int(request["count"]),warmup=int(request["warmup"]),burn=int(request["burn"]),thin=int(request["thin"]),seconds=seconds)
        seed=int(request["seed"]);frac=float(request["fraction"])
        a,da=sparse_sampling(m,l,u,c,direction,frac,seed=seed,**options)
        b,db=sparse_sampling(m,l2,u2,c,direction,frac,seed=(seed+1)%2147483648,**options)
        frames["sampled_flux_comparison"],detail=compare_distributions(m,a,b)
        frames["reference_distribution"]=summary(m,a);frames["scenario_distribution"]=summary(m,b)
        frames["comparison_environment_changes"]=ch2;frames["comparison_bounds"]=bound_table(m,l2,u2)
        detail.update(reference_sampling=da,scenario_sampling=db,comparison_profile=p2,comparison_profile_sha256=profile_sha(p2))
    elif mode in ("compare","moma","room"):
        # Reference is pre-KO, with identical medium for MOMA and ROOM.
        ref,rd=pfba(m,l,u,c,direction,1.,seconds)
        if ref is None:raise ValueError("Reference pFBA not proven: "+rd["status"])
        frames["reference_fluxes"]=flux_table(m,ref);detail["reference_pfba"]=rd
        if mode=="compare":
            l2,u2,change2,p2=apply_profile(m,draft_l,draft_u,request["comparison_profile"])
            l2,u2,_,_=close_knockouts(m,l2,u2,request.get("genes",[]),request.get("reactions",[]))
            other,sd=pfba(m,l2,u2,c,direction,1.,seconds)
            frames["comparison_environment_changes"]=change2;frames["comparison_bounds"]=bound_table(m,l2,u2)
            detail["comparison_profile"]=p2;detail["comparison_profile_sha256"]=profile_sha(p2)
        elif mode=="moma":
            if not ko:raise ValueError("Select at least one effective gene/reaction KO for MOMA.")
            if request["moma_method"]=="linear":other,sd=linear_moma(m,lo,hi,ref,c,seconds)
            elif request["moma_method"]=="quadratic":other,sd=quadratic_moma(m,lo,hi,ref,c,solver,seconds)
            else:raise ValueError("Unknown MOMA method.")
        else:
            if not ko:raise ValueError("Select an effective gene/reaction KO for ROOM.")
            other,room_rows,sd=room(m,lo,hi,ref,c,solver,request["room_delta"],request["room_epsilon"],solver_seconds)
            if room_rows is not None:frames["room_changes"]=room_rows
        detail["scenario"]=sd
        if other is not None:frames["flux_comparison"],detail["comparison"]=compare_fluxes(m,ref,other,c)
    elif mode in ("rescue","gapfill"):
        target=float(request["target"])
        if not np.isfinite(target):raise ValueError("Explicit finite functional target required.")
        sign=1 if direction=="max" else -1
        reference=lp(m,l,u,objective=c,direction=direction,seconds=seconds)
        perturbed=lp(m,lo,hi,objective=c,direction=direction,seconds=seconds)
        def describe(s):
            return {"status":s["status"],"objective":s["value"],"target_met":None if s["status"]!="optimal" else bool(sign*(s["value"]-target)>=-1e-6)}
        detail={"target":target,"reference":describe(reference),"perturbed":describe(perturbed)}
        if reference["status"]!="optimal":raise ValueError("Nominal reference objective not proven.")
        if perturbed["status"] not in ("optimal","infeasible","infeasible_bounds"):raise ValueError("Perturbed objective not established; no rescue interpretation.")
        detail["functional_loss_observed"]=bool(detail["reference"]["target_met"] and not detail["perturbed"]["target_met"])
        excluded=set(ko)|set(profile["reaction_bounds"])|set(profile["exchange_bounds"])
        candidates=candidate_list(m,draft_l,draft_u,lo,hi,c,excluded,request["candidate_limit"])
        frames["ranked_candidate_reactions"]=candidates
        if mode=="rescue":
            scenarios=request.get("rescue_profiles",[])
            if not isinstance(scenarios,list) or len(scenarios)>12:raise ValueError("Maximum 12 environment rescue scenarios.")
            rows=[];bounds_rows=[]
            for i,p in enumerate(scenarios):
                a,b,ch,cfg=apply_profile(m,draft_l,draft_u,p)
                a,b,_,_=close_knockouts(m,a,b,request.get("genes",[]),request.get("reactions",[]))
                s=lp(m,a,b,objective=c,direction=direction,seconds=seconds)
                rows.append({"scenario":i+1,"name":cfg["name"],"profile_sha256":profile_sha(cfg),**describe(s)})
                ch=ch.copy();ch.insert(0,"scenario",i+1);bounds_rows.append(ch)
            frames["nutrient_rescue_scenarios"]=pd.DataFrame(rows,columns=["scenario","name","profile_sha256","status","objective","target_met"])
            if bounds_rows:frames["nutrient_rescue_changes"]=pd.concat(bounds_rows,ignore_index=True)
            detail["rescue_profiles"]=scenarios
            tasks=request.get("tasks",[])
            if not isinstance(tasks,list) or len(tasks)>20:raise ValueError("Up to 20 explicit task definitions per rescue analysis.")
            if tasks:
                detail["task_definitions"]=tasks
                frames["reference_task_validation"],_=metabolic_tasks(m,l,u,tasks,seconds)
                if perturbed["status"]=="optimal":frames["perturbed_task_validation"],_=metabolic_tasks(m,lo,hi,tasks,seconds)
                else:detail["perturbed_tasks_status"]="not_evaluated_base_infeasible"
            screen=request.get("candidates",[])
            if len(screen)>20:raise ValueError("Select at most 20 single-candidate LP screens.")
            results=[]
            for rid in list(dict.fromkeys(screen)):
                j=m.rxindex.get(rid)
                if j is None or rid in excluded or m.boundary[j] or not (draft_l[j]==draft_u[j]==lo[j]==hi[j]==0) or m.lb[j]>0 or m.ub[j]<0 or m.lb[j]==m.ub[j]==0:
                    raise ValueError("Screen candidate not eligible: "+rid)
                a,b=lo.copy(),hi.copy();a[j]=m.lb[j];b[j]=m.ub[j]
                s=lp(m,a,b,objective=c,direction=direction,seconds=seconds)
                results.append({"reaction_id":rid,**describe(s)})
            frames["single_candidate_screen"]=pd.DataFrame(results,columns=["reaction_id","status","objective","target_met"])
            detail["caution"]="Local structural ranking and explicit perturbation scenarios, not causal identification or proof of a missing reaction."
        else:
            if not request.get("confirm_gapfill"):raise ValueError("Explicitly confirm a controlled reference restoration experiment.")
            x,table,gd=gapfill(m,lo,hi,draft_l,draft_u,c,direction,target,request["candidates"],excluded,solver,solver_seconds,request["penalties"])
            detail["gapfill"]=gd
            if table is not None:
                frames["restoration_plan"]=table;frames["rescued_fluxes"]=flux_table(m,x)
                if request.get("export_rescued"):
                    if m.reference_only:raise ValueError("SBML rescue export requires a recorded model SHA.")
                    a,b=lo.copy(),hi.copy()
                    for rid in gd["selected_reactions"]:
                        j=m.rxindex[rid];a[j]=m.lb[j];b[j]=m.ub[j]
                    detail["rescued_export"]=export_sbml(m,a,b,out/"rescued_model.xml",scope=scope+"; explicit reference restoration",seconds=seconds)
        detail["model_modified"]=False
    else:raise ValueError("Unknown Phase 5 mode.")
    report("Saving simulation result/status and verified tables")
    meta.update({"state":"finished","result":detail})
    save_result(out,frames,meta)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--request",type=Path,required=True);p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    try:execute(json.loads(a.request.read_text(encoding="utf-8")),a.output)
    except Exception as exc:
        existing=a.output/"result.json"
        meta=json.loads(existing.read_text(encoding="utf-8")) if existing.is_file() else {}
        meta.update(state="failed",error=str(exc))
        save_result(a.output,{},meta)
        raise
