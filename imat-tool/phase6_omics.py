"""Exploratory biological evidence, independent of the original iMAT scores."""
from __future__ import annotations
import csv
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from science_model import gpr_genes

SOURCES = {
    "KEGG":"https://www.kegg.jp/",
    "Reactome":"https://reactome.org/",
    "WikiPathways":"https://www.wikipathways.org/",
    "UniProt":"https://www.uniprot.org/",
    "Ensembl":"https://www.ensembl.org/",
    "ChEBI":"https://www.ebi.ac.uk/chebi/",
    "Human Protein Atlas":"https://www.proteinatlas.org/",
    "GTEx":"https://gtexportal.org/",
}
MAX_BYTES=100*1024**2
MAX_ROWS=250000
def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):h.update(block)
    return h.hexdigest()

def table(path,required,*,limit=MAX_ROWS):
    p=Path(path).expanduser().resolve()
    if not p.is_file() or p.stat().st_size>MAX_BYTES:raise ValueError("Select local CSV/TSV <=100 MiB.")
    sep={".tsv":"\t",".csv":","}.get(p.suffix.lower())
    if sep is None:raise ValueError("Use CSV or TSV.")
    with p.open(encoding="utf-8-sig",newline="") as f:
        rd=csv.reader(f,delimiter=sep);header=next(rd,[])
        if not header or len(header)!=len(set(header)) or not set(required)<=set(header):raise ValueError("Missing or duplicate columns: "+str(required))
        for i,row in enumerate(rd):
            if i>=limit or len(row)!=len(header):raise ValueError("Table row limit or row width invalid.")
    df=pd.read_csv(p,sep=sep,dtype=str,keep_default_na=False)
    if df.empty:raise ValueError("Empty table.")
    return df,sha(p)

def ids(s):
    s=s.astype(str).str.strip()
    if s.str.casefold().isin({"","nan","none","null","<na>"}).any() or s.str.contains(r"[\r\n\t]").any():raise ValueError("Empty/invalid identifier.")
    return s

def numeric(s,*,nonnegative=False,missing=False):
    x=pd.to_numeric(s.replace("",np.nan),errors="raise").astype(float)
    if np.isinf(x).any() or (not missing and x.isna().any()) or (nonnegative and (x<0).any()):raise ValueError("Invalid numeric evidence.")
    return x

def gene_lookup(model):
    lookup={k:k for k in model.genes};labels={}
    for k,v in model.genes.items():labels.setdefault(v,[]).append(k)
    for label,keys in labels.items():
        if len(keys)==1 and (label not in lookup or lookup[label]==keys[0]):lookup[label]=keys[0]
    # Explicit Ensembl version / G_ normalization only, with collision rejection.
    import re
    normalized={}
    for key,target in lookup.items():
        match=re.fullmatch(r"(?:G_)?(ENSG[0-9]+)(?:\.[0-9]+)?",key)
        if match:normalized.setdefault(match.group(1),set()).add(target)
    for key,targets in normalized.items():
        if len(targets)==1 and (key not in lookup or lookup[key] in targets):lookup[key]=next(iter(targets))
    return lookup

def map_gene(model,series):
    import re
    lookup=gene_lookup(model)
    def one(value):
        if value in lookup:return lookup[value]
        match=re.fullmatch(r"(?:G_)?(ENSG[0-9]+)(?:\.[0-9]+)?",value)
        return lookup.get(match.group(1)) if match else None
    return series.map(one)

def gene_values(model,frame):
    lookup=gene_lookup(model);f=frame.copy();f["gene_id"]=ids(f.gene_id)
    f["model_gene"]=map_gene(model,f.gene_id);f["value"]=numeric(f.value,nonnegative=True,missing=True)
    hit=f.dropna(subset=["model_gene"])
    if hit.model_gene.duplicated().any():raise ValueError("Multiple rows map to the same gene; resolve explicitly.")
    if hit.empty:raise ValueError("No gene IDs match model gene products or unique labels.")
    return hit.set_index("model_gene").value.to_dict(),f[["gene_id","model_gene","value"]]

def evaluate(tree,values,*,or_rule="max",and_rule="min",missing="strict"):
    """Return score and annotated tree. Missing genes are never silently zero."""
    if or_rule not in {"max","sum","mean"} or and_rule not in {"min","mean"} or missing not in {"strict","available","zero"}:raise ValueError("Unsupported scoring policy.")
    rows=[]
    def rec(node,depth,path):
        tag,v=node
        if tag=="gene":
            raw=values.get(v,np.nan);known=bool(np.isfinite(raw));score=float(raw) if known else (0. if missing=="zero" else np.nan)
            rows.append({"node":path,"depth":depth,"type":"gene","label":v,"score":score,"observed":known});return score
        pos=len(rows);rows.append({"node":path,"depth":depth,"type":tag.upper(),"label":tag.upper(),"score":np.nan,"observed":False})
        children=np.array([rec(child,depth+1,path+"."+str(i+1)) for i,child in enumerate(v)],float)
        observed=bool(np.isfinite(children).all());valid=children[np.isfinite(children)]
        score=np.nan
        if (observed or missing=="available") and len(valid):
            rule=or_rule if tag=="or" else and_rule
            score=float({"min":np.min,"max":np.max,"sum":np.sum,"mean":np.mean}[rule](valid))
        rows[pos].update(score=score,observed=observed)
        return score
    return (rec(tree,0,"1"),rows) if tree else (np.nan,[])

def rule_text(tree,labels):
    if tree is None:return "No GPR annotation"
    tag,v=tree
    return labels.get(v,v) if tag=="gene" else "("+(" "+tag.upper()+" ").join(rule_text(c,labels) for c in v)+")"

def explain(model,frame,reactions,missing="strict"):
    values,mapping=gene_values(model,frame)
    if not 1<=len(reactions)<=100 or len(set(reactions))!=len(reactions) or not set(reactions)<=set(model.reactions):raise ValueError("Select 1–100 unique model reactions.")
    scores=[];nodes=[]
    for rid in reactions:
        tree=model.gprs.get(rid);genes=gpr_genes(tree);score,rows=evaluate(tree,values,missing=missing)
        other,_=evaluate(tree,values,or_rule="sum",missing=missing)
        mean,_=evaluate(tree,values,or_rule="mean",and_rule="mean",missing=missing)
        scores.append({"reaction_id":rid,"rule":rule_text(tree,model.genes),"gene_count":len(genes),"observed_gene_count":sum(np.isfinite(values.get(g,np.nan)) for g in genes),
                       "min_and_max_or":score,"min_and_sum_or":other,"mean_and_mean_or":mean})
        for row in rows:
            row.update(reaction_id=rid,gene_label=model.genes.get(row["label"],row["label"]),tree_label="  "*row["depth"]+row["label"]);nodes.append(row)
    return pd.DataFrame(scores),pd.DataFrame(nodes),mapping

def fuse(model,frame,weights,min_layers=2):
    """Within-donor/sample and layer percentile evidence; not expression units."""
    if not isinstance(weights,dict) or len(weights)<2 or len(weights)>4 or not set(weights)<={"transcriptomics","proteomics","enzyme_abundance","other_gene_evidence"}:raise ValueError("Specify 2–4 gene-mapped evidence weights.")
    w={k:float(v) for k,v in weights.items()}
    if not all(np.isfinite(v) and v>0 for v in w.values()) or not 1<=int(min_layers)<=len(w):raise ValueError("Positive weights and valid minimum layer count required.")
    f=frame.copy();f["sample_id"]=ids(f.sample_id);f["gene_id"]=ids(f.gene_id);f["layer"]=ids(f.layer)
    if not set(f.layer)<=set(w):raise ValueError("Unknown gene-evidence layer; metabolite concentration is not gene expression.")
    f["model_gene"]=map_gene(model,f.gene_id);f["value"]=numeric(f.value,nonnegative=True,missing=True)
    unmatched=f[f.model_gene.isna()].copy();f=f.dropna(subset=["model_gene"])
    if f.empty or f.duplicated(["sample_id","model_gene","layer"]).any():raise ValueError("No matched evidence or duplicate sample/gene/layer.")
    f["percentile"]=f.groupby(["sample_id","layer"]).value.rank(method="average",pct=True)
    # Report singleton/constant layers as uninformative, not high evidence.
    distinct=f.groupby(["sample_id","layer"]).value.transform("nunique")
    f.loc[distinct<2,"percentile"]=np.nan
    f["weight"]=f.layer.map(w);f["weighted"]=f.percentile*f.weight;f["used_weight"]=f.weight.where(f.percentile.notna(),0)
    g=f.groupby(["sample_id","model_gene"],as_index=False).agg(layers_observed=("percentile","count"),weighted=("weighted","sum"),weight=("used_weight","sum"),min_rank=("percentile","min"),max_rank=("percentile","max"))
    g["rank_fusion"]=(g.weighted/g.weight).where(g.layers_observed>=int(min_layers));g["rank_disagreement"]=g.max_rank-g.min_rank
    return g.drop(columns=["weighted","weight"]),f,unmatched

def metabolite_evidence(model,frame):
    f=frame.copy();f["metabolite_id"]=ids(f.metabolite_id);f["sample_id"]=ids(f.sample_id);f["unit"]=ids(f.unit)
    f["value"]=numeric(f.value,nonnegative=True);f["in_model"]=f.metabolite_id.isin(model.species)
    if f.duplicated(["sample_id","metabolite_id","unit"]).any():raise ValueError("Duplicate metabolite evidence.")
    f["name"]=f.metabolite_id.map({k:v["name"] for k,v in model.species_info.items()})
    f["compartment"]=f.metabolite_id.map({k:v["compartment"] for k,v in model.species_info.items()})
    return f

def flux_agreement(model,frame):
    f=frame.copy();f["reaction_id"]=ids(f.reaction_id);f["unit"]=ids(f.unit)
    if not set(f.reaction_id)<=set(model.reactions) or f.reaction_id.duplicated().any() or f.unit.nunique()!=1:raise ValueError("Unique model reaction IDs and one matched unit required.")
    for c in ("measured","predicted","absolute_tolerance"):f[c]=numeric(f[c],nonnegative=c=="absolute_tolerance")
    f["difference"]=f.predicted-f.measured;f["within_tolerance"]=abs(f.difference)<=f.absolute_tolerance
    return f,{"n":len(f),"mae":float(abs(f.difference).mean()),"rmse":float(np.sqrt(np.square(f.difference).mean())),"within_tolerance":int(f.within_tolerance.sum())}

def annotations(model,frame):
    f=frame.copy()
    for c in ("model_id","source","accession","version"):f[c]=ids(f[c])
    if not set(f.source)<=set(SOURCES) or f.duplicated(["model_id","source","accession","version"]).any():raise ValueError("Unknown source or duplicate annotation.")
    f["entity_type"]=f.model_id.map({**{k:"gene" for k in model.genes},**{k:"reaction" for k in model.reactions},**{k:"metabolite" for k in model.species}}).fillna("unmatched")
    f["source_homepage"]=f.source.map(SOURCES);return f

def tissue_profiles(run,metadata,threshold=.9):
    f=metadata.copy()
    for c in ("sample_id","donor_id","tissue"):f[c]=ids(f[c])
    if f.sample_id.duplicated().any() or set(f.sample_id)!=set(run.matrix.columns):raise ValueError("Tissue metadata must exactly match sample IDs.")
    if not 0<float(threshold)<=1:raise ValueError("Core frequency must be >0 and <=1.")
    # Donors equally weighted; repeated samples per donor averaged first.
    by=[];summary=[]
    for tissue,group in f.groupby("tissue"):
        donors=[run.matrix[list(g.sample_id)].mean(axis=1) for _,g in group.groupby("donor_id")]
        mean=pd.concat(donors,axis=1).mean(axis=1)
        by.append(pd.DataFrame({"reaction_id":mean.index,"tissue":tissue,"donor_mean_activity":mean.to_numpy(),"frequency_core":mean.to_numpy()>=float(threshold)}))
        summary.append({"tissue":tissue,"samples":len(group),"donors":len(donors),"core_reactions":int((mean>=float(threshold)).sum())})
    return pd.concat(by,ignore_index=True),pd.DataFrame(summary)

def pseudobulk_array(X,obs,genes,donor_col,cell_col):
    """Aggregate raw counts per donor and cell type; cells are not independent replicates."""
    if not len(genes) or not len(obs) or len(genes)!=X.shape[1] or len(obs)!=X.shape[0] or len(set(genes))!=len(genes) or X.shape[0]>500000 or X.shape[1]>50000:raise ValueError("Invalid or excessive AnnData dimensions/duplicate genes.")
    donor=ids(obs[donor_col]);cell=ids(obs[cell_col])
    pairs=list(zip(donor,cell));unique=list(dict.fromkeys(pairs))
    if len(unique)>500 or len(unique)*len(genes)>5_000_000:raise ValueError("Pseudobulk output exceeds memory guard.")
    lookup={k:i for i,k in enumerate(unique)};index=np.array([lookup[x] for x in pairs])
    sums=np.zeros((len(unique),len(genes)),float);counts=np.bincount(index,minlength=len(unique))
    # Bound dense block allocation; backed h5ad can return dense or sparse slices.
    width=max(1,min(1000,2_000_000//max(1,len(genes))))
    for a in range(0,len(obs),width):
        block=X[a:a+width]
        if sparse.issparse(block):
            block=block.tocsr();v=block.data
        else:block=np.asarray(block);v=block
        if not np.isfinite(v).all() or (v<0).any() or not np.allclose(v,np.rint(v),atol=1e-8,rtol=0):raise ValueError("Select raw nonnegative integer counts, not normalized/log expression.")
        z=sparse.csr_matrix((np.ones(len(block) if not sparse.issparse(block) else block.shape[0]),(index[a:a+block.shape[0]],np.arange(block.shape[0]))),shape=(len(unique),block.shape[0]))
        part=z@block;sums+=part.toarray() if sparse.issparse(part) else part
    names=["PB_%04d"%(i+1) for i in range(len(unique))]
    matrix=pd.DataFrame(sums.T,columns=names);matrix.insert(0,"gene_id",genes)
    meta=pd.DataFrame({"sample_id":names,"donor_id":[x[0] for x in unique],"cell_type":[x[1] for x in unique],"cells":counts})
    return matrix,meta

def pseudobulk(path,donor_col,cell_col):
    try:import anndata
    except ImportError as exc:raise ValueError("Optional AnnData dependency missing. Use the exported raw-count matrix, or install compatible AnnData separately; no automatic package changes.") from exc
    p=Path(path).resolve()
    if not p.is_file() or p.suffix.lower()!=".h5ad" or p.stat().st_size>4*1024**3:raise ValueError("Select local .h5ad <=4 GiB.")
    a=anndata.read_h5ad(p,backed="r")
    try:
        if donor_col not in a.obs or cell_col not in a.obs:raise ValueError("Donor/cell type metadata columns not found.")
        return pseudobulk_array(a.X,a.obs,list(map(str,a.var_names)),donor_col,cell_col)
    finally:a.file.close()

def tissue_comparison(activity):
    rows=[]
    tissues=list(activity.tissue.unique())
    cores={t:set(activity.loc[(activity.tissue==t)&activity.frequency_core,"reaction_id"]) for t in tissues}
    for i,t in enumerate(tissues):
        for u in tissues[i+1:]:
            a,b=cores[t],cores[u];union=a|b
            rows.append({"tissue_a":t,"tissue_b":u,"shared_core":len(a&b),"a_only":len(a-b),"b_only":len(b-a),"jaccard":len(a&b)/len(union) if union else 1.})
    return pd.DataFrame(rows,columns=["tissue_a","tissue_b","shared_core","a_only","b_only","jaccard"])

def fused_reaction_scores(model,fused,sample):
    selected=fused.loc[fused.sample_id.eq(sample)]
    if selected.empty:raise ValueError("Choose a sample from the evidence table.")
    values=selected.set_index("model_gene").rank_fusion.to_dict()
    # Strict missing-gene policy avoids interpreting absent evidence as inactivity.
    return np.asarray([evaluate(model.gprs.get(r),values,missing="strict")[0] for r in model.reactions],float)
