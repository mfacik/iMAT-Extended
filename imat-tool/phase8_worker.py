"""Isolated scientific benchmark/validation jobs on explicit verified inputs."""
from __future__ import annotations
import argparse,json,subprocess
from pathlib import Path
import pandas as pd
from phase3_analysis import load_run
from science_model import load_run_model,draft_bounds,structural_qc,export_sbml
from phase5_environment import template,apply_profile,objective,profile_sha
from science_milp import load_inputs,save_result
from phase6_omics import table,sha
from phase8_validation import gimme_like,compare_masks,essentiality,validate_tasks

MODES=("gimme","reconstruction_comparison","model_qc","essentiality","task_validation","memote")
def execute(req,out):
    from science_solver_recovery import report
    report("Loading completed run and validating operation inputs")
    r=load_run({"path":Path(req["run_path"]),"complete":True})
    if r.solver.upper()=="MOCK":raise ValueError("MOCK is not scientific validation.")
    mode=req["mode"]
    if mode not in MODES:raise ValueError("Unknown validation mode.")
    m=load_run_model(r,req["model_path"],reference=bool(req.get("reference",False)))
    sample=req.get("sample","");seconds=int(req.get("seconds",30))
    if not 1<=seconds<=300:raise ValueError("LP limit 1–300 s.")
    # Reconstruction comparison and GIMME start from identical reference bounds, not the recorded iMAT mask.
    lb,ub,scope=draft_bounds(m,r,"" if mode in ("gimme","reconstruction_comparison") else sample)
    lb,ub,changes,profile=apply_profile(m,lb,ub,req.get("profile",template()))
    frames={"environment_changes":changes}
    meta={"operation":mode,"state":"finished","model_sha256":m.sha,"source_sha256":r.source_files,"run":r.label,"sample":sample,"scope":scope,
          "profile":profile,"profile_sha256":profile_sha(profile),"original_model_and_run_unchanged":True}
    report("Model and environment loaded; validation mode: "+mode)
    if mode=="gimme":
        rr,mm,scores,low,high,recorded=load_inputs(req)
        if m.sha!=mm.sha:raise ValueError("Model identity mismatch.")
        c=objective(m,req["objective"],"max")
        d,s=gimme_like(m,lb,ub,scores,float(req["threshold"]),c,float(req.get("fraction",.9)),seconds)
        if d is not None:
            from phase8_validation import jaccard
            s["jaccard_to_recorded_iMAT"]=jaccard(d.active.to_numpy(bool),r.matrix[sample].reindex(m.reactions).to_numpy(bool))
            frames["gimme_inspired_flux"]=d
        meta.update(result=s,original_score_inputs_sha256=rr.source_files)
    elif mode=="reconstruction_comparison":
        if m.reference_only or sample not in r.matrix.columns:raise ValueError("A verified recorded sample is required.")
        f,h=table(req["input_path"],["method","version","sample_id","model_sha256","reaction_id","active"],limit=250000)
        c=objective(m,req["objective"],"max");d,v=compare_masks(m,r.matrix[sample].reindex(m.reactions).to_numpy(bool),f,sample=sample,objective=c,seconds=seconds,lb=lb,ub=ub)
        frames.update(reconstruction_comparison=d,reaction_masks=v);meta.update(input_sha256=h,note="External masks are imported, not native implementations. Method/version and common condition are user-declared; all FBA checks use the same reference/profile/objective.")
    elif mode=="model_qc":
        d,s=structural_qc(m,lb,ub,seconds);frames.update(d);meta["result"]=s
    elif mode=="essentiality":
        f,h=table(req["input_path"],["gene_id","expected_essential","source","version"],limit=100)
        d,s=essentiality(m,lb,ub,f,req["objective_reaction"],float(req.get("remaining_fraction",.1)),seconds)
        frames["experimental_essentiality"]=d;meta.update(input_sha256=h,result=s,note="Independent user supplied truth labels; prediction only if baseline positive and knockout proven optimal. Infeasible/unknown not silently assigned essential.")
    elif mode=="task_validation":
        p=Path(req["input_path"]).resolve()
        if not p.is_file() or p.stat().st_size>2*1024**2:raise ValueError("Select task JSON <=2 MiB.")
        suite=json.loads(p.read_text(encoding="utf-8"));d,s=validate_tasks(m,lb,ub,suite,seconds)
        frames["task_validation"]=d;meta.update(input_sha256=sha(p),result=s)
    elif mode=="memote":
        # No automatic install; a trusted explicitly selected standalone MEMOTE executable.
        if not req.get("confirm_memote"):raise ValueError("Explicitly authorize running your installed MEMOTE executable.")
        exe=Path(req["memote_executable"]).expanduser().resolve()
        if not exe.is_file() or exe.name.lower() not in ("memote","memote.exe"):raise ValueError("Select installed memote or memote.exe, not a script/command string.")
        if m.reference_only:raise ValueError("MEMOTE draft export requires recorded model SHA.")
        out.mkdir(parents=True,exist_ok=True);model=out/"verified_draft.xml";export=export_sbml(m,lb,ub,model,scope=scope,seconds=seconds)
        report=out/"memote_report.html";limit=int(req.get("memote_seconds",600))
        if not 30<=limit<=7200:raise ValueError("MEMOTE limit 30–7200 s.")
        with (out/"memote.log").open("w",encoding="utf-8") as log:
            try:
                response=subprocess.run([str(exe),"report","snapshot","--solver","glpk","--filename",str(report),str(model)],cwd=out,stdout=log,stderr=subprocess.STDOUT,timeout=limit)
                status="report_created" if response.returncode==0 and report.is_file() else "memote_failed"
            except subprocess.TimeoutExpired:status="memote_timeout"
        meta.update(result={"status":status,"draft":export,"report":report.name if status=="report_created" else None,"note":"External MEMOTE report, no synthetic aggregate score."})
        if status!="report_created" and report.exists():report.rename(out/"incomplete_memote_report.html")
    report("Recording validation outcomes")
    save_result(out,frames,meta)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--request",type=Path,required=True);p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    try:execute(json.loads(a.request.read_text(encoding="utf-8")),a.output)
    except Exception as exc:save_result(a.output,{},{"state":"failed","error":str(exc)});raise
