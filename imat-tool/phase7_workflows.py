"""Explicit, resumable scientific batches; immutable input and code fingerprints."""
from __future__ import annotations
import argparse,copy,hashlib,itertools,json,os,platform,re,subprocess,sys,time,zipfile
from datetime import datetime,timezone
from pathlib import Path
from importlib import metadata
import pandas as pd
from phase3_analysis import load_run,file_for
from phase6_omics import sha
from science_milp import save_result
from phase7_profile import sample as profile_process

ROOT=Path(__file__).resolve().parent
ENGINES={"phase4":"science_milp.py","phase5":"phase5_worker.py","phase6":"phase6_worker.py"}
MODES={"phase4":{"threshold","sensitivity","alternatives"},"phase5":{"environment","fba","fva","pfba","loopless","sampling","compare","moma","room","rescue","gapfill"},
       "phase6":{"gpr","fusion","fusion_imat","metabolites","flux_agreement","annotations","tissue","tissue_tasks","tissue_knockout","pseudobulk"}}
GRID_KEYS={"fraction","potential_bound","potential_epsilon","room_delta","room_epsilon","seed","scenarios","sample","profile","objective","solver"}
MAX_JOBS=48
def digest(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()
def atomic(p,obj):
    p=Path(p);t=p.with_suffix(".tmp");t.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False),encoding="utf-8");t.replace(p)
def expand(plan):
    if not isinstance(plan,dict) or set(plan)-{"name","jobs","continue_on_error"}:raise ValueError("Plan: name, jobs, continue_on_error.")
    jobs=plan.get("jobs")
    if not isinstance(jobs,list) or not 1<=len(jobs)<=MAX_JOBS:raise ValueError("1–48 jobs per workflow.")
    out=[]
    for j in jobs:
        if not isinstance(j,dict) or set(j)-{"name","engine","request","grid","wall_seconds"}:raise ValueError("Invalid job fields.")
        name=j["name"];engine=j["engine"];req=j["request"];grid=j.get("grid",{})
        if not isinstance(name,str) or not re.fullmatch(r"[A-Za-z0-9_-]{1,48}",name) or engine not in ENGINES or not isinstance(req,dict) or req.get("mode") not in MODES[engine]:raise ValueError("Invalid job name, engine or mode.")
        if set(req)&{"run_path","model_path","output","wall_seconds"}:raise ValueError("Run/model/output paths are supplied centrally.")
        if not isinstance(grid,dict) or set(grid)-GRID_KEYS or any(not isinstance(v,list) or not 1<=len(v)<=12 for v in grid.values()):raise ValueError("Unsupported or empty parameter grid.")
        wall=int(j.get("wall_seconds",1800))
        if not 30<=wall<=7200:raise ValueError("Per-job wall limit 30–7200 s.")
        for n,values in enumerate(itertools.product(*grid.values()) if grid else [()],1):
            config=copy.deepcopy(req);config.update(dict(zip(grid,values)))
            out.append({"id":name+("_%03d"%n if grid else ""),"engine":engine,"request":config,"wall_seconds":wall})
            if len(out)>MAX_JOBS:raise ValueError("Expanded plan exceeds 48 jobs.")
    if len({j["id"] for j in out})!=len(out):raise ValueError("Duplicate expanded job ID.")
    return out

def code_fingerprints():
    files=sorted(ROOT.glob("*.py"))
    return {p.name:hashlib.sha256(p.read_bytes().replace(b"\r\n",b"\n")).hexdigest() for p in files}
def versions():
    names=("numpy","scipy","pandas","troppo","cobamp","optlang","cobra","swiglpk","pyscipopt","highspy","pulp","gurobipy","cplex","anndata","psutil")
    out={}
    for n in names:
        try:out[n]=metadata.version(n)
        except metadata.PackageNotFoundError:out[n]=None
    return out
def fingerprint(plan,run_path,model_path,evidence_map=None):
    jobs=expand(plan);evidence_map=evidence_map or {}
    if not isinstance(evidence_map,dict) or not set(evidence_map)<={j["id"] for j in jobs if j["engine"]=="phase6"}:raise ValueError("Invalid portable evidence path map.")
    r=load_run({"path":Path(run_path),"complete":True})
    if r.solver.upper()=="MOCK":raise ValueError("MOCK runs are not scientific batch inputs.")
    p=Path(model_path).resolve()
    if not p.is_file():raise ValueError("Model file not found.")
    source=dict(r.source_files)
    source["summary.txt"]=sha(file_for(r.root,"summary.txt"))
    if any(j["engine"]=="phase4" or (j["engine"]=="phase6" and j["request"]["mode"]=="gpr" and j["request"].get("sample")) for j in jobs):
        for name in ("reaction_scores.tsv","expression_cutoffs.tsv","sample_summary.tsv"):source[name]=sha(file_for(r.root,name))
    evidence={}
    for j in jobs:
        if j["engine"]=="phase6":
            path=Path(evidence_map.get(j["id"],j["request"]["input_path"])).expanduser().resolve()
            limit=4*1024**3 if j["request"]["mode"]=="pseudobulk" else 100*1024**2
            if not path.is_file() or path.stat().st_size>limit:raise ValueError("Input missing or over size guard: "+j["id"])
            evidence[j["id"]]=sha(path)
    return {"plan_sha256":digest(plan),"run_files":source,"model_sha256":sha(p),"evidence_sha256":evidence,"source_code_sha256":code_fingerprints(),"package_versions":versions(),"python":platform.python_version()}
def worker(job,req,out):
    p=out/"request.json";atomic(p,req)
    from science_solver_recovery import thread_count
    threads=thread_count(req.get("solver_threads",1))
    env=dict(os.environ,PYTHONUNBUFFERED="1",SYMPY_USE_CACHE="no",IMAT_SOLVER_THREADS=str(threads),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    start=time.monotonic();peak=None;cpu=None;process=None
    with (out/"worker.log").open("w",encoding="utf-8") as log:
        process=subprocess.Popen([sys.executable,str(ROOT/ENGINES[job["engine"]]),"--request",str(p),"--output",str(out)],cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT)
        try:
            while process.poll() is None:
                if time.monotonic()-start>job["wall_seconds"]:
                    process.kill();process.wait();return {"worker_status":"wall_clock_limit","elapsed_seconds":time.monotonic()-start,"peak_sampled_process_rss_bytes":peak,"last_sampled_process_cpu_seconds":cpu}
                rss,used=profile_process(process.pid)
                if rss is not None:peak=max(peak or 0,rss)
                if used is not None:cpu=used
                time.sleep(.25)
        finally:
            if process.poll() is None:process.kill();process.wait()
    return {"worker_status":"completed" if process.returncode==0 else "worker_failed","returncode":process.returncode,"elapsed_seconds":time.monotonic()-start,
            "peak_sampled_process_rss_bytes":peak,"last_sampled_process_cpu_seconds":cpu}
def result_hashes(out):
    return {p.name:sha(p) for p in sorted(out.iterdir()) if p.is_file() and p.name not in {"worker.log","request.json","job_status.json"} and p.suffix in {".tsv",".json",".xml"}}
def execute(plan,run_path,model_path,out,*,resume=False,expected=None,evidence_map=None,progress=None):
    out=Path(out).resolve()
    if out==Path(run_path).resolve() or Path(run_path).resolve() in out.parents:raise ValueError("Output must be outside original run folder.")
    out.mkdir(parents=True,exist_ok=True)
    lock=out/".workflow.lock"
    try:lock.mkdir()
    except FileExistsError:raise ValueError("Workflow locked by another execution. Verify process is stopped before manually removing stale lock.")
    try:
        fp=fingerprint(plan,run_path,model_path,evidence_map);jobs=expand(plan);m=out/"workflow_manifest.json"
        if expected:
            # Portable replay allows OS differences, but requires identical scientific input and code hashes.
            for key in ("plan_sha256","run_files","model_sha256","evidence_sha256","source_code_sha256"):
                if fp[key]!=expected[key]:raise ValueError("Portable replay checksum mismatch: "+key)
        if m.exists():
            if not resume:raise ValueError("Existing workflow; use --resume.")
            old=json.loads(m.read_text(encoding="utf-8"))
            if old["fingerprints"]!=fp:raise ValueError("Resume refused: input, code, plan or package version changed.")
        else:
            if any(p.name!=".workflow.lock" for p in out.iterdir()):raise ValueError("Select new empty workflow folder.")
            atomic(out/"plan.json",plan);atomic(m,{"fingerprints":fp,"created_utc":datetime.now(timezone.utc).isoformat(),"platform":platform.platform(),"original_inputs_unchanged":True})
        states=[]
        for j in jobs:
            if progress:progress(j["id"],len(states),len(jobs))
            sub=out/j["id"];sub.mkdir(exist_ok=True);status_path=sub/"job_status.json"
            if status_path.exists():
                s=json.loads(status_path.read_text(encoding="utf-8"))
                if s["worker_status"]=="completed":
                    if result_hashes(sub)!=s["outputs_sha256"]:raise ValueError("Completed output changed: "+j["id"])
                    states.append(s);continue
                # Keep previous failed artifacts; avoid mixing files on retry.
                archive=out/(j["id"]+"_attempt_"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ"))
                sub.rename(archive);sub.mkdir()
            elif any(sub.iterdir()):
                archive=out/(j["id"]+"_partial_"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ"))
                sub.rename(archive);sub.mkdir()
            req={**j["request"],"run_path":str(Path(run_path).resolve()),"model_path":str(Path(model_path).resolve())}
            if j["engine"]=="phase6":req["input_path"]=(evidence_map or {}).get(j["id"],req["input_path"])
            # Reject input edits made during workflow, before each new subprocess.
            if sha(model_path)!=fp["model_sha256"] or any(sha(Path(run_path)/n)!=v for n,v in fp["run_files"].items()):raise ValueError("Scientific inputs changed during workflow.")
            if j["engine"]=="phase6" and sha(req["input_path"])!=fp["evidence_sha256"][j["id"]]:raise ValueError("Evidence changed during workflow.")
            s=worker(j,req,sub)
            if sha(model_path)!=fp["model_sha256"] or any(sha(Path(run_path)/n)!=v for n,v in fp["run_files"].items()) or (j["engine"]=="phase6" and sha(req["input_path"])!=fp["evidence_sha256"][j["id"]]):s["worker_status"]="input_changed_during_execution"
            if s["worker_status"]=="completed" and not (sub/"result.json").is_file():s["worker_status"]="missing_result"
            s.update(id=j["id"],engine=j["engine"],mode=req["mode"],outputs_sha256=result_hashes(sub))
            if (sub/"result.json").is_file():
                r=json.loads((sub/"result.json").read_text(encoding="utf-8"))
                detail=r.get("result",{})
                s["scientific_status"]=str(detail.get("status",r.get("state","see_result"))) if isinstance(detail,dict) else "see_result"
                if isinstance(detail,dict):
                    for key in ("achieved_objective","value","primary_optimum"):
                        if isinstance(detail.get(key),(int,float)):s[key]=detail[key]
            atomic(status_path,s);states.append(s)
            write_summary(out,states,len(jobs))
            if s["worker_status"]!="completed" and not plan.get("continue_on_error",False):break
        write_summary(out,states,len(jobs))
        if progress:progress("finished",len(states),len(jobs))
        return states
    finally:lock.rmdir()
def write_summary(out,states,total):
    rows=[{k:v for k,v in x.items() if k!="outputs_sha256"} for x in states]
    save_result(out,{"workflow_summary":pd.DataFrame(rows)},{"state":"finished" if len(states)==total and all(s["worker_status"]=="completed" for s in states) else "partial_or_failed","completed_workers":sum(s["worker_status"]=="completed" for s in states),"total_jobs":total,"caution":"Completed worker means execution completed, not scientific optimality; inspect each result."})
def results_archive(out):
    out=Path(out).resolve();plan=json.loads((out/"plan.json").read_text(encoding="utf-8"))
    path=out/"workflow_results.zip"
    with zipfile.ZipFile(path,"w",zipfile.ZIP_DEFLATED) as z:
        for name in ("plan.json","workflow_manifest.json","result.json","workflow_summary.tsv"):
            if (out/name).is_file():z.write(out/name,name)
        for job in expand(plan):
            sub=out/job["id"]
            if not sub.is_dir():continue
            for p in sorted(sub.iterdir()):
                if p.is_file() and p.suffix in {".json",".tsv",".xml"} and p.name!="request.json":
                    z.write(p,job["id"]+"/"+p.name)
    return path
def export_plan(plan,run_path,model_path,dest):
    fp=fingerprint(plan,run_path,model_path)
    dest=Path(dest)
    with zipfile.ZipFile(dest,"w",zipfile.ZIP_DEFLATED) as z:
        z.writestr("plan.json",json.dumps(plan,indent=2));z.writestr("expected_fingerprints.json",json.dumps(fp,indent=2))
        z.writestr("run_workflow.cmd",'@echo off\r\nif "%~3"=="" exit /b 2\r\npython "%~1\\phase7_workflows.py" --plan "%~dp0plan.json" --expected "%~dp0expected_fingerprints.json" --run "%~2" --model "%~3" --output "%~dp0workflow_output" --resume\r\n')
        z.writestr("run_slurm.sh",'#!/bin/bash\n#SBATCH --job-name=imat_workflow\n#SBATCH --cpus-per-task=1\n#SBATCH --mem=16G\n#SBATCH --time=24:00:00\nset -euo pipefail\ncd "${SLURM_SUBMIT_DIR:-$(pwd)}"\npython "$1/phase7_workflows.py" --plan plan.json --expected expected_fingerprints.json --run "$2" --model "$3" --output workflow_output --resume\n')
        z.writestr("README.txt","Portable plan; requires matching iMAT source, installed environment, completed original run, verified model and any evidence files. No data/model/license is included. For relocated evidence use --evidence-map mapping.json (expanded job ID to new local path) with the CLI; bytes must match. Do not edit the plan; plan hash must match. Windows: run_workflow.cmd APP RUN MODEL. HPC: review SLURM resource settings; sbatch run_slurm.sh APP RUN MODEL. No automatic submission or remote credentials. Inspect dataset privacy before transfer.\n")
    return dest
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--plan",required=True,type=Path);p.add_argument("--run",required=True,type=Path);p.add_argument("--model",required=True,type=Path);p.add_argument("--output",required=True,type=Path);p.add_argument("--expected",type=Path);p.add_argument("--resume",action="store_true");p.add_argument("--evidence-map",type=Path);a=p.parse_args()
    states=execute(json.loads(a.plan.read_text(encoding="utf-8")),a.run,a.model,a.output,resume=a.resume,expected=json.loads(a.expected.read_text()) if a.expected else None,evidence_map=json.loads(a.evidence_map.read_text()) if a.evidence_map else None)
    sys.exit(0 if states and all(s["worker_status"]=="completed" for s in states) and len(states)==len(expand(json.loads(a.plan.read_text()))) else 1)
