"""Local, non-secret UI preferences, named profiles and minimal support bundles."""
from __future__ import annotations
import importlib.metadata
import json
import platform
import re
import sys
from pathlib import Path
import tempfile
import zipfile
import os
from threading import RLock
from app_paths import CACHE

_LOCK=RLock()
PREF_PATH=CACHE/"ui_preferences_v1.json"
SOLVERS={"GUROBI","GUROBI_LIC","GLPK","SCIP","HIGHS","CBC","CPLEX","MOCK"}
def load(path=None):
    path=Path(path or PREF_PATH)
    try: raw=json.loads(path.read_text(encoding="utf-8"))
    except (OSError,ValueError): raw={}
    if not isinstance(raw,dict): raw={}
    return {"dark":raw.get("dark") is True,"language":"tr" if raw.get("language")=="tr" else "en",
            "profiles":raw.get("profiles") if isinstance(raw.get("profiles"),dict) else {}}
def save(data,path=None):
    path=Path(path or PREF_PATH); path.parent.mkdir(parents=True,exist_ok=True)
    with _LOCK:
        fd,temp=tempfile.mkstemp(prefix=".prefs_",dir=path.parent)
        try:
            with os.fdopen(fd,"w",encoding="utf-8") as f: json.dump(data,f,indent=2,ensure_ascii=False)
            os.replace(temp,path)
        finally:
            Path(temp).unlink(missing_ok=True)
def profile_values(solver,filter,workers):
    if solver not in SOLVERS or filter not in {"raw","bh"}: raise ValueError("Invalid solver or reaction filter.")
    if workers is not None and (isinstance(workers,bool) or not isinstance(workers,int) or not 1<=workers<=1024):
        raise ValueError("Invalid worker limit.")
    return {"solver":solver,"reaction_filter":filter,"workers":workers}
def save_profile(name,solver,filter,workers,path=None):
    name=str(name).strip()
    if not name or len(name)>60 or any(ord(x)<32 for x in name): raise ValueError("Use a profile name of 1–60 characters.")
    with _LOCK:
        prefs=load(path);prefs["profiles"][name]=profile_values(solver,filter,workers);save(prefs,path)
def get_profile(name,path=None):
    entry=load(path)["profiles"].get(name)
    if not isinstance(entry,dict): raise ValueError("Profile not found.")
    return profile_values(entry.get("solver"),entry.get("reaction_filter"),entry.get("workers"))
def delete_profile(name,path=None):
    with _LOCK:
        prefs=load(path);prefs["profiles"].pop(name,None);save(prefs,path)
def set_pref(name,value,path=None):
    if name=="dark": value=bool(value)
    elif name=="language" and value in {"en","tr"}: pass
    else: raise ValueError("Invalid preference.")
    with _LOCK:
        prefs=load(path);prefs[name]=value;save(prefs,path)
def support_bundle(job,folder):
    """Minimal diagnostic ZIP; deliberately no raw exception, logs, paths, credentials or data."""
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    error=str(getattr(job,"error","") or "")
    match=re.match(r"([A-Za-z_][A-Za-z0-9_]*(?:Error|Exception)):",error)
    category=match.group(1) if match else "Unspecified"
    packages={}
    for name in ("numpy","pandas","scipy","cobra","cobamp","troppo","optlang","nicegui","swiglpk","openpyxl","cplex","gurobipy","pyscipopt","highspy","mip"):
        try: packages[name]=importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError: packages[name]="not installed"
    info={"job_id":int(job.id),"kind":str(job.kind),"status":str(job.status),"stage":job.stage,
          "done":int(job.done),"total":int(job.total),"elapsed_s":round(job.elapsed,2),
          "error_kind":job.error_kind,"exception_category":category,
          "python":platform.python_version(),"os":platform.system(),"packages":packages}
    fd,name=tempfile.mkstemp(prefix=f"imat_support_{job.id}_",suffix=".zip",dir=folder);os.close(fd)
    result=Path(name)
    with zipfile.ZipFile(result,"w",zipfile.ZIP_DEFLATED) as z:
        z.writestr("diagnostics.json",json.dumps(info,indent=2))
        z.writestr("README.txt","Privacy-minimized diagnostics. Raw logs, tracebacks, input data, usernames and license files are excluded. Supply a reviewed error message separately if needed.\n")
    return result
