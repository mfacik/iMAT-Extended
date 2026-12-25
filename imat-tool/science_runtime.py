"""Coordinate one scientific extension operation at a time, separately from the original job manager."""
from __future__ import annotations
from contextlib import contextmanager
from datetime import datetime,timezone
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import threading
from uuid import uuid4
import zipfile

gate=threading.RLock()
_busy=False

def busy():
    with gate:return _busy

@contextmanager
def operation(job_manager):
    global _busy
    with gate:
        if _busy or job_manager.busy:raise RuntimeError("Another analysis or scientific operation is running.")
        _busy=True
    try:yield
    finally:
        with gate:_busy=False

def folder(run,mode):
    from app_paths import RESULTS
    if not re.fullmatch(r"[a-z_]+",mode):raise ValueError("Invalid scientific operation.")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    p=RESULTS/"scientific_extension"/run.kind/run.name/(mode+"_"+stamp+"_"+uuid4().hex[:8])
    p.mkdir(parents=True,exist_ok=False)
    from science_progress import bind_current
    bind_current(p)
    return p

def write(output,run,mode,frames,meta):
    from science_milp import save_result
    metadata={"operation":mode,"run":run.label,"run_model_sha256":run.model_identity,
              "source_sha256":run.source_files,"warnings":run.warnings,**meta}
    save_result(output,frames,metadata)
    return metadata

def milp_worker(output,request,timeout):
    if not 30<=int(timeout)<=7200:raise ValueError("Wall-clock limit must be 30–7200 seconds.")
    req=output/"request.json";req.write_text(json.dumps(request,indent=2),encoding="utf-8")
    from science_solver_recovery import thread_count,report
    threads=thread_count(request.get("solver_threads",1))
    report(f"Starting isolated MILP worker; requested solver threads={threads}")
    env=dict(os.environ,PYTHONUNBUFFERED="1",SYMPY_USE_CACHE="no",IMAT_SOLVER_THREADS=str(threads),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    worker=Path(__file__).resolve().with_name("science_milp.py")
    with (output/"worker.log").open("w",encoding="utf-8") as log:
        try:
            finished=subprocess.run([sys.executable,str(worker),"--request",str(req),"--output",str(output)],
                                    cwd=worker.parent,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=int(timeout))
            status="completed" if finished.returncode==0 else "worker_failed"
        except subprocess.TimeoutExpired:status="wall_clock_limit"
    result=output/"result.json"
    if result.is_file():
        meta=json.loads(result.read_text(encoding="utf-8"))
    else:meta={"mode":request["mode"],"sample":request["sample"],"solver":request["solver"],"completed":0}
    meta["worker_status"]=status
    meta["requested_solver_threads"]=threads
    meta["worker_exit_code"]=finished.returncode if status!="wall_clock_limit" else None
    if status!="completed":
        meta["caution"]=str(meta.get("caution",""))+" Worker stopped; only previously written verified results are available. See local worker.log."
    from science_milp import save_result
    save_result(output,{},meta)
    return meta

def archive(output):
    path=output/"scientific_results.zip"
    with zipfile.ZipFile(path,"w",zipfile.ZIP_DEFLATED) as z:
        for p in sorted(output.iterdir()):
            if p.is_file() and p.name not in ("scientific_results.zip","worker.log","request.json","operation_error.json") and p.suffix in (".tsv",".json",".xml",".pdf",".html"):
                z.write(p,p.name)
    return path
