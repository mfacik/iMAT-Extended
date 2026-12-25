"""One isolated Phase 5 worker, hard wall limit and verified output archive."""
from __future__ import annotations
import json,os,subprocess,sys
from pathlib import Path
from science_runtime import operation,folder,archive
from science_milp import save_result

def run_experiment(r,request,job_manager):
    wall=int(request.pop("wall_seconds",1800))
    if not 30<=wall<=7200:raise ValueError("Experiment wall limit 30–7200 seconds.")
    with operation(job_manager):
        out=folder(r,"phase_five_"+request["mode"])
        request={**request,"run_path":str(r.root)}
        p=out/"request.json";p.write_text(json.dumps(request,indent=2,ensure_ascii=False,allow_nan=False),encoding="utf-8")
        from science_solver_recovery import thread_count,report
        threads=thread_count(request.get("solver_threads",1));report(f"Phase 5 worker starting; requested solver threads={threads}")
        env=dict(os.environ,PYTHONUNBUFFERED="1",SYMPY_USE_CACHE="no",IMAT_SOLVER_THREADS=str(threads),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
        worker=Path(__file__).with_name("phase5_worker.py").resolve()
        with (out/"worker.log").open("w",encoding="utf-8") as log:
            try:
                status="completed" if subprocess.run([sys.executable,str(worker),"--request",str(p),"--output",str(out)],
                  cwd=worker.parent,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=wall).returncode==0 else "worker_failed"
            except subprocess.TimeoutExpired:status="wall_clock_limit"
        result=out/"result.json"
        meta=json.loads(result.read_text(encoding="utf-8")) if result.is_file() else {"operation":request["mode"],"state":"not_completed"}
        meta["worker_status"]=status;meta["wall_seconds"]=wall;meta["requested_solver_threads"]=threads
        if status!="completed":meta["warning"]="Worker did not complete. Only committed tables are available; see local worker.log. No optimality/feasibility claim for incomplete calculations."
        save_result(out,{},meta)
        return out,archive(out)
