"""Read-only, descriptive visualization of recorded iMAT outputs.

No solver calls, pathway p-value recalculation, model mutation or inference.
"""
from __future__ import annotations

import csv
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

MAX_CELLS = 12_000_000
MAX_FISHER_ROWS = 250_000
MAX_TABLE_BYTES = 200 * 1024**2
MAX_HEATMAP_REACTIONS = 100
MAX_HEATMAP_SAMPLES = 100
MAX_PATHWAYS = 40

ARTIFACTS = {
    "matrix":"reaction_activity_matrix.tsv",
    "groups":"sample_groups.tsv",
    "samples":"sample_summary.tsv",
    "fisher":"statistics/fisher_all_reactions.tsv",
    "reporter":"reporter/reporter_like_all_pathways.tsv",
    "subsystem":"reaction_subsystem.tsv",
    "summary":"analysis_summary.tsv",
    "changes":"sample_reaction_changes.tsv",
    "run_info":"run_info.json",
}

def file_for(root, relative, *, required=True):
    root=Path(root).resolve()
    path=(root/relative).resolve()
    if not path.is_relative_to(root):
        raise ValueError("Run file points outside the run folder.")
    if not path.is_file():
        if required: raise ValueError(f"Missing recorded output: {relative}")
        return None
    if path.stat().st_size>MAX_TABLE_BYTES:
        raise ValueError(f"Recorded output exceeds the visualization size limit: {relative}")
    return path

def table(root,key,required=(),optional=False,limit=MAX_FISHER_ROWS):
    path=file_for(root,ARTIFACTS[key],required=not optional)
    if path is None: return None
    with path.open(encoding="utf-8-sig",newline="") as stream:
        reader=csv.reader(stream,delimiter="\t")
        header=next(reader,[])
        if not header or any(not h.strip() for h in header) or len(header)!=len(set(header)):
            raise ValueError(f"{key}: empty or repeated column header.")
    if not set(required).issubset(header):
        raise ValueError(f"{key}: missing required columns: {', '.join(sorted(set(required)-set(header)))}")
    try:
        df=pd.read_csv(path,sep="\t",dtype=str,keep_default_na=False,nrows=limit+1)
    except (ValueError,OSError) as exc:
        raise ValueError(f"{key}: cannot read recorded TSV.") from exc
    if len(df)>limit:
        raise ValueError(f"{key}: row limit exceeded.")
    if not isinstance(df.index,pd.RangeIndex):
        raise ValueError(f"{key}: invalid row width.")
    return df

def number(series,what,*,allow_missing=False,low=None,high=None):
    raw=series.astype(str).str.strip()
    missing=raw.str.casefold().isin({"","nan","na","n/a","null","none"})
    arr=pd.to_numeric(raw.mask(missing),errors="coerce").to_numpy(dtype=float)
    finite=np.isfinite(arr)
    if (~finite & ~missing.to_numpy()).any() or (not allow_missing and not finite.all()):
        raise ValueError(f"{what}: invalid or missing numeric values.")
    if low is not None and (arr[finite]<low).any() or high is not None and (arr[finite]>high).any():
        raise ValueError(f"{what}: values out of bounds.")
    return arr

def unique(series,what):
    ids=series.astype(str)
    if ids.str.strip().eq("").any() or ids.duplicated().any():
        raise ValueError(f"{what}: empty or duplicate identifiers.")
    return ids.tolist()

@dataclass
class RecordedRun:
    root: Path
    name: str
    control: str
    case: str
    solver: str
    kind: str
    reaction_filter: str
    model_identity: str|None
    info: dict
    matrix: pd.DataFrame
    groups: pd.Series
    fisher: pd.DataFrame|None
    reporter: pd.DataFrame|None
    subsystems: pd.DataFrame|None
    source_files: dict
    warnings: list
    @property
    def label(self): return f"{self.kind}/{self.name}"
    @property
    def control_mask(self): return self.groups.to_numpy()==self.control
    @property
    def case_mask(self): return self.groups.to_numpy()==self.case

def load_run(entry):
    """Validate completed run from the existing result browser. Never trust external table paths."""
    if not entry.get("complete") or entry.get("status","complete")!="complete":
        raise ValueError("Phase 3 requires a completed analysis. Partial runs are not visualized.")
    root=Path(entry["path"]).resolve()
    if not root.is_dir(): raise ValueError("Run folder does not exist.")
    identity_file=file_for(root,ARTIFACTS["run_info"],required=False)
    info={}
    if identity_file:
        info=json.loads(identity_file.read_text(encoding="utf-8"))
        if not isinstance(info,dict) or info.get("status","complete")!="complete":
            raise ValueError("Recorded run is not complete.")
    if not file_for(root,"summary.txt",required=False):
        raise ValueError("Completed run summary is missing.")
    summary=table(root,"summary",optional=True)
    if summary is not None and len(summary)==1:
        recorded=summary.iloc[0].to_dict()
    else: recorded={}
    control=str(info.get("control_label") or recorded.get("control_group") or entry.get("control_label") or "")
    case=str(info.get("case_label") or recorded.get("case_group") or entry.get("case_label") or "")
    if not control or not case or control==case: raise ValueError("Recorded group labels are missing or invalid.")
    solver=str(info.get("solver") or recorded.get("solver") or entry.get("solver") or "unknown")
    kind=str(info.get("kind") or entry.get("kind") or root.parent.name)
    if kind not in {"expression_only","target_zeroed"}:
        raise ValueError("Unrecognized run type.")
    rule=str(info.get("reaction_filter") or recorded.get("reaction_filter") or entry.get("reaction_filter") or "raw").lower()
    if rule not in {"raw","bh"}: raise ValueError("Unknown recorded reaction selection rule.")
    # Matrix is bounded before loading. Check strict dimensions and binary dtype.
    path=file_for(root,ARTIFACTS["matrix"])
    with path.open(encoding="utf-8-sig",newline="") as stream:
        reader=csv.reader(stream,delimiter="\t")
        header=next(reader,[])
        if not header or header[0]!="reaction_id" or len(header)<3 or len(header)!=len(set(header)):
            raise ValueError("Invalid matrix header; need unique sample identifiers and at least two samples.")
        n=0
        for row in reader:
            if len(row)!=len(header): raise ValueError("Matrix has an invalid row width.")
            n+=1
            if n*(len(header)-1)>MAX_CELLS:
                raise ValueError("Matrix is too large for interactive visualization. No downsampling of PCA is performed.")
    matrix_raw=table(root,"matrix",("reaction_id",),limit=MAX_CELLS//(len(header)-1))
    ids=unique(matrix_raw.reaction_id,"matrix reactions")
    raw=matrix_raw.drop(columns="reaction_id")
    if not len(ids) or not raw.isin(["0","1"]).all().all():
        raise ValueError("Reaction activity matrix must contain only recorded binary 0/1 values.")
    matrix=pd.DataFrame(raw.to_numpy(dtype=np.uint8),index=ids,columns=raw.columns)
    group_table=table(root,"groups",("sample_id","group"))
    samples=unique(group_table.sample_id,"sample groups")
    if set(samples)!=set(matrix.columns) or len(samples)!=len(matrix.columns):
        raise ValueError("Recorded group assignments do not exactly match matrix samples.")
    groups=group_table.set_index("sample_id").group.reindex(matrix.columns)
    if set(groups)!={control,case}:
        raise ValueError("Sample groups do not match the two recorded cohort labels.")
    fisher=table(root,"fisher",("reaction_id","p_value","p_adjusted_bh","case_minus_control_activity"),optional=True)
    warnings=[]
    if fisher is not None:
        unique(fisher.reaction_id,"Fisher reactions")
        if set(fisher.reaction_id)!=set(matrix.index):
            raise ValueError("Fisher reaction IDs differ from the recorded activity matrix.")
        for field in ("p_value","p_adjusted_bh"):
            fisher[field]=number(fisher[field],field,low=0,high=1)
        fisher["case_minus_control_activity"]=number(fisher.case_minus_control_activity,"activity difference",low=-1,high=1)
        expected=matrix.loc[:,groups.eq(case)].mean(axis=1)-matrix.loc[:,groups.eq(control)].mean(axis=1)
        if not np.allclose(fisher.case_minus_control_activity,expected.reindex(fisher.reaction_id),atol=1e-8,rtol=1e-8):
            raise ValueError("Recorded Fisher activity differences disagree with the matrix.")
        fisher=fisher.set_index("reaction_id",drop=False)
    else: warnings.append("Fisher results are unavailable.")
    reporter=table(root,"reporter",("subsystem","reporter_p_corrected"),optional=True)
    if reporter is not None:
        unique(reporter.subsystem,"reporter subsystems")
        for field in ("reporter_p_corrected","reporter_p_adjusted_bh"):
            if field in reporter: reporter[field]=number(reporter[field],field,allow_missing=True,low=0,high=1)
        if "reaction_count" in reporter:
            reporter["reaction_count"]=number(reporter.reaction_count,"reporter reaction count",allow_missing=True,low=0)
    else: warnings.append("Reporter-like pathway results are unavailable.")
    subsystem=table(root,"subsystem",("reaction_id","SUBSYSTEM"),optional=True)
    if subsystem is not None: subsystem=subsystem.drop_duplicates(subset=["reaction_id","SUBSYSTEM"])
    elif subsystem is None: warnings.append("Recorded reaction-to-subsystem mapping is unavailable.")
    if solver.upper()=="MOCK": warnings.append("MOCK solver output is simulated; not scientific evidence.")
    if root.parent.parent.name == "alzheimer_benchmark" and (root.parent.parent / "benchmark_manifest.json").is_file():
        warnings.append("Real-data Alzheimer pilot; exploratory model-based evidence, not clinical validation.")
    elif "example_results" in root.parts:
        warnings.append("Bundled synthetic example; not biological evidence.")
    if reporter is not None and not reporter.reporter_p_corrected.notna().any():
        warnings.append("No pathway has a defined reporter-like corrected p-value.")
    model=info.get("model_sha256")
    if not model and isinstance(info.get("model"),dict): model=info["model"].get("sha256")
    if not model: warnings.append("Run does not record a model SHA-256; model identity cannot be verified for comparisons.")
    used={}
    for k,relative in ARTIFACTS.items():
        p=file_for(root,relative,required=False)
        if p: used[relative]=hashlib.sha256(p.read_bytes()).hexdigest()
    return RecordedRun(root,root.name,control,case,solver,kind,rule,str(model) if model else None,info,
                       matrix,groups,fisher,reporter,subsystem,used,warnings)

def activity(run):
    return [{"sample":str(s),"group":str(run.groups[s]),"active":int(run.matrix[s].sum()),
             "fraction":float(run.matrix[s].mean())} for s in run.matrix.columns]

def pca(run):
    """Centered, unscaled PCA of binary reaction features; deterministic sign convention."""
    if len(run.matrix.columns)>500:
        return {"points":[],"variance":[0.0,0.0],"message":"PCA is limited to 500 samples to protect memory; no sample subset is silently used."}
    x=run.matrix.to_numpy(dtype=np.float64).T
    x-=x.mean(axis=0)
    if not np.any(x):
        return {"points":[],"variance":[0.0,0.0],"message":"All samples have identical reaction vectors."}
    # Smaller sample covariance avoids a reaction-by-reaction matrix and full SVD.
    gram=x@x.T
    vals,vecs=np.linalg.eigh(gram)
    order=np.argsort(vals)[::-1]
    vals=np.maximum(vals[order],0);vecs=vecs[:,order]
    coord=vecs[:,:2]*np.sqrt(vals[:2])
    for i in range(coord.shape[1]):
        if coord[np.argmax(np.abs(coord[:,i])),i]<0: coord[:,i]*=-1
    variance=vals[:2]/vals.sum()*100
    return {"points":[{"sample":str(s),"group":str(run.groups[s]),"pc1":float(coord[i,0]),"pc2":float(coord[i,1])}
                      for i,s in enumerate(run.matrix.columns)],
            "variance":variance.tolist(),"message":"Centered, unscaled binary reaction activity; exploratory, not a statistical test."}

def heatmap(run,top=40,ranking="variance",subsystem="",sample_limit=MAX_HEATMAP_SAMPLES):
    if not 1<=int(top)<=MAX_HEATMAP_REACTIONS or not 1<=int(sample_limit)<=MAX_HEATMAP_SAMPLES:
        raise ValueError("Heatmap limits exceeded.")
    matrix=run.matrix
    if subsystem:
        if run.subsystems is None: raise ValueError("No recorded subsystem mapping.")
        eligible=set(run.subsystems.loc[run.subsystems.SUBSYSTEM.eq(subsystem),"reaction_id"])
        matrix=matrix.loc[matrix.index.isin(eligible)]
    if ranking=="variance":
        p=matrix.mean(axis=1);rank=p*(1-p)
        ids=rank.sort_values(ascending=False,kind="stable").index[:top]
    elif ranking in ("raw","bh","effect"):
        if run.fisher is None: raise ValueError("Fisher results unavailable.")
        f=run.fisher.reindex(matrix.index)
        rank=f.case_minus_control_activity.abs() if ranking=="effect" else f["p_value" if ranking=="raw" else "p_adjusted_bh"]
        ids=rank.sort_values(ascending=ranking!="effect",kind="stable").index[:top]
    else: raise ValueError("Unknown ranking.")
    samples=[s for group in (run.control,run.case) for s in matrix.columns if run.groups[s]==group]
    if len(samples)>sample_limit and sample_limit>=2:
        ctrl=[s for s in samples if run.groups[s]==run.control]
        case=[s for s in samples if run.groups[s]==run.case]
        n_ctrl=min(len(ctrl),max(1,min(sample_limit-1,round(sample_limit*len(ctrl)/len(samples)))))
        n_case=min(len(case),sample_limit-n_ctrl)
        n_ctrl=min(len(ctrl),sample_limit-n_case)
        shown=ctrl[:n_ctrl]+case[:n_case]
    else:shown=samples[:sample_limit]
    data=matrix.loc[ids,shown]
    return {"reactions":data.index.tolist(),"samples":shown,"groups":[str(run.groups[s]) for s in shown],
            "values":data.to_numpy(dtype=int).tolist(),"total_samples":len(samples),"eligible_reactions":len(matrix),"ranking":ranking}

def volcano(run,mode="raw"):
    if run.fisher is None: raise ValueError("Fisher results unavailable.")
    if mode not in ("raw","bh"): raise ValueError("Unknown p-value field.")
    col="p_value" if mode=="raw" else "p_adjusted_bh"
    f=run.fisher
    vals=f[col].to_numpy()
    effect=f.case_minus_control_activity.to_numpy()
    y=-np.log10(np.maximum(vals,1e-300))
    return {"mode":mode,"points":[{"reaction":str(r),"effect":float(x),"p":float(p),"neglog":float(z),
                                  "significant":bool(p<.05)}
                                 for r,x,p,z in zip(f.reaction_id,effect,vals,y)],
            "zero_p_count":int((vals==0).sum()),"threshold":.05}

def pathway(run,mode="corrected",top=20):
    if run.reporter is None: raise ValueError("Reporter-like results unavailable.")
    if not 1<=int(top)<=MAX_PATHWAYS: raise ValueError("Pathway chart limit exceeded.")
    col={"corrected":"reporter_p_corrected","bh":"reporter_p_adjusted_bh"}.get(mode)
    if not col or col not in run.reporter: raise ValueError("Requested pathway p-value not recorded.")
    valid=run.reporter.dropna(subset=[col]).sort_values(col,kind="stable")
    rows=[]
    for _,r in valid.head(top).iterrows():
        count=r.get("reaction_count",np.nan)
        rows.append({"subsystem":str(r.subsystem),"p":float(r[col]),"neglog":float(-np.log10(max(float(r[col]),1e-300))),
                     "reaction_count":int(count) if pd.notna(count) else None,"significant":bool(r[col]<.05)})
    return {"mode":mode,"rows":rows,"total":len(run.reporter),"defined":len(valid),"undefined":len(run.reporter)-len(valid)}

def subsystem_activity(run,subsystem):
    if run.subsystems is None: raise ValueError("No recorded subsystem mapping.")
    ids=set(run.subsystems.loc[run.subsystems.SUBSYSTEM.eq(subsystem),"reaction_id"])
    subset=run.matrix.loc[run.matrix.index.isin(ids)]
    if subset.empty: raise ValueError("Subsystem has no recorded reactions.")
    return [{"sample":str(s),"group":str(run.groups[s]),"fraction":float(subset[s].mean()),"reactions":len(subset)}
            for s in subset.columns]

def compare(a,b):
    if (a.control,a.case)!=(b.control,b.case):
        raise ValueError("Comparison requires matching case/control labels and orientation.")
    if a.model_identity and b.model_identity and a.model_identity!=b.model_identity:
        raise ValueError("Recorded model hashes differ; comparison blocked.")
    shared=[s for s in a.matrix.columns if s in b.matrix.columns]
    ids=[r for r in a.matrix.index if r in b.matrix.index]
    if not shared or not ids: raise ValueError("No shared samples or reactions.")
    if any(a.groups[s]!=b.groups[s] for s in shared):
        raise ValueError("A shared sample has different group assignments.")
    aa=a.matrix.loc[ids,shared].to_numpy(dtype=np.int8)
    bb=b.matrix.loc[ids,shared].to_numpy(dtype=np.int8)
    rows=[]
    for i,s in enumerate(shared):
        gained=int(((aa[:,i]==0)&(bb[:,i]==1)).sum())
        lost=int(((aa[:,i]==1)&(bb[:,i]==0)).sum())
        rows.append({"sample":str(s),"group":str(a.groups[s]),"a_active":int(aa[:,i].sum()),"b_active":int(bb[:,i].sum()),
                     "gained":gained,"lost":lost,"net":gained-lost})
    warnings=["Descriptive comparison on common reaction and sample IDs, not a new significance test. Alternative optimal MILP solutions may differ."]
    if a.solver!=b.solver: warnings.append("Solver names differ.")
    if not a.model_identity or not b.model_identity: warnings.append("Model SHA-256 is missing from one or both runs; identity cannot be verified.")
    if len(shared)!=len(a.matrix.columns) or len(shared)!=len(b.matrix.columns): warnings.append("Non-shared samples were excluded.")
    if len(ids)!=len(a.matrix) or len(ids)!=len(b.matrix): warnings.append("Non-shared reactions were excluded.")
    if a.reaction_filter!=b.reaction_filter: warnings.append("Recorded reaction selection rules differ.")
    for warning in a.warnings+b.warnings:
        if warning not in warnings: warnings.append(warning)
    return {"a":a.label,"b":b.label,"shared_reactions":len(ids),"shared_samples":len(shared),"rows":rows,"warnings":warnings}
