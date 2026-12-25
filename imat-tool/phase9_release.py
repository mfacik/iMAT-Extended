"""Local dependency/solver inventory and opt-in release discovery (never auto-execute updates)."""
from __future__ import annotations
import argparse,hashlib,importlib.metadata as md,json,platform,sys,urllib.request
from pathlib import Path
import re
VERSION="0.9.0rc1"
REPOSITORY="mfacik/iMAT-Extended"
ROOT=Path(__file__).resolve().parent
MODEL_SHA="53a74c4495ca4af1334ce67b74cc09fc1ab30c7648eef561f478cac2363f13ab"
SOLVERS={"GLPK":"swiglpk","GUROBI":"gurobipy","CPLEX":"cplex","SCIP":"pyscipopt","HIGHS":"highspy","CBC":"mip"}
def hash_file(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for data in iter(lambda:f.read(1024*1024),b""):h.update(data)
    return h.hexdigest()
def installed(name):
    try:return md.version(name)
    except md.PackageNotFoundError:return None
def inventory(root=ROOT):
    root=Path(root);required={}
    for raw in (root/"requirements.txt").read_text(encoding="utf-8").splitlines():
        line=raw.split("#",1)[0].strip()
        if "==" in line:
            name,pin=line.split("==",1);required[name.strip()]=pin.split(";",1)[0].strip()
    rows=[]
    for name,pin in required.items():
        v=installed(name);rows.append({"package":name,"expected":pin,"installed":v or "absent","status":"matched" if v==pin else "missing" if v is None else "version_mismatch"})
    solver_rows=[{"solver":name,"package":pkg,"installed_version":installed(pkg) or "absent","readiness":"not_tested"} for name,pkg in SOLVERS.items()]
    model=root/"model"/"Human-GEM-1.12.0.xml";digest=hash_file(model) if model.is_file() else None
    return {"version":VERSION,"python":platform.python_version(),"platform":platform.platform(),"architecture":platform.machine(),"model_sha256":digest,"model_verified":digest==MODEL_SHA,"dependencies":rows,
            "solvers":solver_rows,"optional":[{"package":p,"installed":installed(p) or "absent"} for p in ("anndata","openpyxl","psutil","memote")],"note":"Package presence is not a license/solver compatibility check. No package or license changed."}
def check_release(*,fetch=None):
    """User-initiated public release metadata only; no upload or execution."""
    from packaging.version import Version,InvalidVersion
    url="https://api.github.com/repos/"+REPOSITORY+"/releases/latest"
    if fetch is None:
        def fetch():
            q=urllib.request.Request(url,headers={"Accept":"application/vnd.github+json","User-Agent":"iMAT-Extended-release-check"})
            with urllib.request.urlopen(q,timeout=8) as r:
                if r.geturl()!=url:raise ValueError("Unexpected release metadata redirect.")
                data=r.read(1024*1024+1)
                if len(data)>1024*1024:raise ValueError("Release metadata exceeds limit.")
                return json.loads(data)
    d=fetch();tag=str(d.get("tag_name",""))
    if not re.fullmatch(r"v?[0-9]+\.[0-9]+\.[0-9]+(?:[-.]?(?:rc|a|b)[0-9]+)?",tag):raise ValueError("Release does not use a recognized version tag.")
    try:new=Version(tag.removeprefix("v"))>Version(VERSION)
    except InvalidVersion as exc:raise ValueError("Invalid release version.") from exc
    return {"current":VERSION,"latest_tag":tag,"update_available":new,"release_page":"https://github.com/"+REPOSITORY+"/releases","note":"Metadata only. Obtain approved package and checksum separately; no automatic install."}
def verify_archive(path,expected):
    if not re.fullmatch(r"[a-fA-F0-9]{64}",str(expected)):raise ValueError("Supply a SHA-256 from a trusted release source.")
    actual=hash_file(path)
    return {"filename":Path(path).name,"sha256":actual,"matches":actual==str(expected).lower()}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--release-check",action="store_true");p.add_argument("--verify",type=Path);p.add_argument("--sha256");a=p.parse_args()
    result=check_release() if a.release_check else verify_archive(a.verify,a.sha256) if a.verify else inventory()
    print(json.dumps(result,indent=2))
