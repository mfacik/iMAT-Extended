"""Build a reviewable source-only ZIP from committed Git blobs, not local results."""
import argparse,hashlib,json,subprocess,zipfile,re
from pathlib import Path,PurePosixPath
MODEL_SHA="53a74c4495ca4af1334ce67b74cc09fc1ab30c7648eef561f478cac2363f13ab"
def allowed(name):
    p=PurePosixPath(name)
    if not p.parts or ".." in p.parts or p.parts[0]!="imat-tool" or any(part.startswith(".") or part in {"results","uploads","__pycache__","solver_fix_backups","phase5_backups","phase67_backups","phase89_backups"} for part in p.parts[1:]):return False
    if len(p.parts)<2:return False
    r=p.parts[1:]
    if r[0]=="model":return r==("model","Human-GEM-1.12.0.xml")
    if r[0] in {"gui","tests","release_support","third_party_licenses"}:
        return p.suffix.lower() in {".py",".md",".txt",".json",".yaml",".yml",".cff",".cmd",".sh",".svg",".png",".html",".css"} or p.name=="Dockerfile"
    return len(r)==1 and p.suffix in {".py",".md",".txt"}
def build(repo,out):
    repo=Path(repo).resolve();out=Path(out).resolve()
    def git(*args):return subprocess.check_output(["git","-C",str(repo),*args])
    head=git("rev-parse","HEAD").decode().strip()
    if git("status","--porcelain"):raise ValueError("Source release requires a clean committed repo; do not package unreviewed local data.")
    names=git("ls-tree","-r","--name-only","-z",head).decode().split("\0")
    selected=[n for n in names if allowed(n)]
    license=next((n for n in ("LICENSE","LICENSE.md","LICENSE.txt") if n in names),None)
    if license is None or not any(n.startswith("imat-tool/third_party_licenses/") for n in selected):raise ValueError("Upstream and third-party license notices are required; do not publish without them.")
    model="imat-tool/model/Human-GEM-1.12.0.xml"
    if model not in selected or hashlib.sha256(git("show",head+":"+model)).hexdigest()!=MODEL_SHA:raise ValueError("Committed Human-GEM SHA mismatch.")
    entries={};out.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(out,"w",zipfile.ZIP_DEFLATED) as z:
        for n in [license,*sorted(selected)]:
            b=git("show",head+":"+n);z.writestr(n,b);entries[n]=hashlib.sha256(b).hexdigest()
        z.writestr("SOURCE_MANIFEST.json",json.dumps({"commit":head,"files_sha256":entries,"note":"Source-only reviewed allowlist; no runtime, results, private environment or solver licenses."},indent=2))
    return {"archive":str(out),"commit":head,"sha256":hashlib.sha256(out.read_bytes()).hexdigest(),"source_files":len(entries)}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--repo",required=True,type=Path);p.add_argument("--out",required=True,type=Path);a=p.parse_args();print(json.dumps(build(a.repo,a.out),indent=2))
