"""Lossless, explicit import normalization for the GUI's canonical TSV pipeline."""
from __future__ import annotations
import csv
import gzip
import json
import re
from pathlib import Path
from uuid import uuid4
import numpy as np
import pandas as pd

ALIASES = {
    "gene_id": {"geneid","ensembl","ensemblid","ensemblgeneid","geneidentifier","geneaccession"},
    "gene_name": {"genename","genesymbol","symbol","hgncsymbol","hgnc"},
    "biotype": {"biotype","genebiotype","genetype","geneclass"},
    "sample_id": {"sampleid","sample","samplename","sampleidentifier"},
    "group": {"group","condition","class","phenotype","cohort","treatment"},
}
def key(value):
    return re.sub(r"[^a-z0-9]", "", str(value).strip().lower())

def read_table(path):
    path=Path(path)
    if not path.is_file():
        raise ValueError("Input file does not exist.")
    suffix=path.suffix.lower()
    if suffix==".xlsx":
        try:
            import openpyxl
        except ImportError as exc:
            raise ValueError("Excel support requires openpyxl. Install requirements-excel.txt in the tool's Python environment.") from exc
        try:
            book=openpyxl.load_workbook(path, read_only=True, data_only=False)
        except Exception as exc:
            raise ValueError("Excel workbook could not be opened; verify that it is a valid XLSX file.") from exc
        try:
            sheet=book.worksheets[0]
            source=sheet.iter_rows()
            first=next(source,())
            if any(c.data_type=="f" for c in first):
                raise ValueError("Excel formulas are not accepted in headers.")
            header=[str(c.value) if c.value is not None else "" for c in first]
            validate_header(header)
            records=[]
            for row in source:
                if any(c.data_type=="f" for c in row):
                    raise ValueError("Excel formulas are not accepted. Export calculated values first.")
                vals=[str(c.value) if c.value is not None else "" for c in row]
                if any(vals): records.append(vals)
            frame=pd.DataFrame(records,columns=header)
            return frame, {"format":"XLSX","worksheet":sheet.title}
        finally: book.close()
    if suffix not in {".csv",".tsv",".txt",".gz"}:
        raise ValueError("Supported formats: CSV, TSV, TXT, TSV.GZ, CSV.GZ, XLSX.")
    opener=gzip.open if suffix==".gz" else open
    logical=Path(path.stem).suffix.lower() if suffix==".gz" else suffix
    with opener(path,"rt",encoding="utf-8-sig",newline="") as stream:
        first=stream.readline()
        if not first: raise ValueError("Empty table.")
        sep="," if logical==".csv" else "\t"
        if logical==".txt":
            try: sep=csv.Sniffer().sniff(first,delimiters=",\t;").delimiter
            except csv.Error: raise ValueError("Cannot determine TXT delimiter; use CSV or TSV.")
        header=next(csv.reader([first],delimiter=sep))
        validate_header(header)
        stream.seek(0)
        try:
            for number,row in enumerate(csv.reader(stream,delimiter=sep,strict=True),1):
                if row and len(row)!=len(header):
                    raise ValueError(f"Row {number} has {len(row)} columns; expected {len(header)}.")
        except csv.Error as exc:
            raise ValueError("Malformed CSV/TSV input.") from exc
        stream.seek(0)
        frame=pd.read_csv(stream,sep=sep,dtype=str,keep_default_na=False,encoding="utf-8-sig")
    return frame, {"format":"CSV" if sep=="," else "TSV" if sep=="\t" else "TEXT"}

def validate_header(header):
    if not header or any(not str(h).strip() for h in header):
        raise ValueError("Empty column name.")
    if len(header)!=len(set(header)):
        raise ValueError("Duplicate column names; rename columns before importing.")

def columns(frame, roles):
    changes={}
    for role in roles:
        hits=[name for name in frame.columns if key(name) in ALIASES[role]]
        if len(hits)>1: raise ValueError(f"Ambiguous columns for {role}: {', '.join(hits)}")
        if hits: changes[hits[0]]=role
    frame=frame.rename(columns=changes)
    validate_header(list(frame.columns))
    return frame,changes

def gene_id(value):
    value=str(value).strip().removeprefix("G_")
    return re.sub(r"^(ENSG\d+)\.\d+$",r"\1",value,flags=re.I)

def mapping_table(path):
    frame,_=read_table(path)
    frame,_=columns(frame,("gene_id","gene_name","biotype"))
    if not {"gene_id","gene_name"}.issubset(frame.columns):
        raise ValueError("Gene mapping must contain gene_id and gene_name (optional biotype).")
    if not frame.gene_id.astype(str).str.strip().ne("").all() or not frame.gene_name.astype(str).str.strip().ne("").all():
        raise ValueError("Mapping has empty IDs or symbols.")
    frame["gene_id"]=frame.gene_id.map(gene_id)
    frame["gene_name"]=frame.gene_name.astype(str).str.strip()
    return frame

def unique_lookup(mapping, input_key, output_key):
    if output_key not in mapping: return {}
    out={}
    for name, rows in mapping.groupby(input_key):
        values=set(str(v).strip() for v in rows[output_key] if str(v).strip())
        if len(values)==1: out[name]=next(iter(values))
    return out

def quality(frame,samples):
    numeric=frame[samples].apply(pd.to_numeric,errors="coerce")
    values=numeric.to_numpy(dtype=float)
    missing=(frame[samples].astype(str).apply(lambda c:c.str.strip().str.casefold().isin({"","na","nan","n/a","null"}))).to_numpy()
    invalid=~np.isfinite(values)&~missing
    finite=values[np.isfinite(values)]
    stats={}
    if finite.size:
        q=np.percentile(finite,[0,25,50,75,100])
        counts, edges=np.histogram(finite,bins=20)
        stats={"min":float(q[0]),"q1":float(q[1]),"median":float(q[2]),"q3":float(q[3]),"max":float(q[4]),
               "negative_values":int((finite<0).sum()),"histogram":{"counts":counts.tolist(),"edges":edges.tolist()}}
    return {"missing_cells":int(missing.sum()),"invalid_cells":int(invalid.sum()),"distribution":stats}

def prepare_expression(path, folder, mapping_path=None, *, excluded_columns=(), model_genes=None):
    frame,report=read_table(path)
    frame,aliases=columns(frame,("gene_id","gene_name","biotype"))
    if frame.empty: raise ValueError("Expression table has no rows.")
    mapping=mapping_table(mapping_path) if mapping_path else None
    if "gene_id" not in frame:
        if "gene_name" not in frame or mapping is None:
            raise ValueError("Provide gene_id or a Gene Symbol column plus a gene mapping table.")
        lookup=unique_lookup(mapping,"gene_name","gene_id")
        frame["gene_id"]=frame.gene_name.astype(str).str.strip().map(lookup)
        if frame.gene_id.isna().any():
            raise ValueError(f"{int(frame.gene_id.isna().sum())} symbols are unmapped or ambiguous. Fix mapping; no genes were dropped.")
    original=frame.gene_id.astype(str)
    frame["gene_id"]=original.map(gene_id)
    if frame.gene_id.str.casefold().isin({"","na","nan","n/a","null"}).any(): raise ValueError("Missing gene identifier.")
    if frame.gene_id.str.contains(r"\s",regex=True).any(): raise ValueError("Gene IDs must not contain spaces.")
    if "biotype" not in frame:
        if mapping is None or "biotype" not in mapping:
            raise ValueError("Use a biotype column or a mapping table containing biotype. Protein-coding status is not inferred.")
        lookup=unique_lookup(mapping,"gene_id","biotype")
        frame["biotype"]=frame.gene_id.map(lookup)
        if frame.biotype.isna().any(): raise ValueError("Missing or ambiguous gene biotype in mapping.")
    if frame.biotype.astype(str).str.strip().str.casefold().isin({"","na","nan","n/a","null"}).any(): raise ValueError("Missing gene biotype.")
    frame["biotype"]=frame.biotype.astype(str).str.strip()
    reserved={"gene_id","gene_name","biotype"}
    excluded=set(excluded_columns)
    unknown=excluded-set(frame.columns)
    if unknown or excluded&reserved: raise ValueError("Excluded columns must match existing non-gene column names.")
    samples=[str(c) for c in frame.columns if c not in reserved and c not in excluded]
    if not samples: raise ValueError("No sample columns.")
    if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*",s) for s in samples):
        raise ValueError("Sample column names must be safe IDs with letters, digits, _, -, or .")
    coding=frame.loc[frame.biotype.eq("protein_coding")]
    if coding.empty: raise ValueError("No protein_coding genes. Verify biotype labels.")
    report.update({"rows":int(len(frame)),"samples":len(samples),"protein_coding_rows":int(len(coding)),
                   "normalized_ids":int((original!=frame.gene_id).sum()),
                   "duplicate_gene_rows":int(coding.gene_id.duplicated().sum()),
                   "duplicate_policy":"Existing pipeline averages repeated protein-coding gene IDs.",
                   "aliases":{str(k):v for k,v in aliases.items()},"excluded_columns":sorted(excluded),
                   "mapping_used":mapping is not None})
    if model_genes is not None:
        # Match the original pipeline's ID normalization when counting coverage.
        observed={gene_id(v).split(".",1)[0] for v in coding.gene_id}
        reference=set(model_genes)
        report["model_gene_coverage"]={"reference_genes":len(reference),"matched_genes":len(reference&observed),
                                      "missing_model_genes":len(reference-observed),"unmapped_input_genes":len(observed-reference),
                                      "scope":"Model index selected at import time; the model may be changed later."}
    report.update(quality(coding,samples))
    folder=Path(folder); folder.mkdir(parents=True,exist_ok=True)
    ident=uuid4().hex[:12]
    rp=folder/f"expression_quality_{ident}.json"
    rp.write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
    if report["missing_cells"] or report["invalid_cells"]:
        exc=ValueError(f"Protein-coding expression has {report['missing_cells']} missing and {report['invalid_cells']} invalid cells; correct inputs. No imputation performed.")
        exc.quality_path=rp
        raise exc
    output=folder/f"expression_normalized_{ident}.tsv"
    data=["gene_id"]+(["gene_name"] if "gene_name" in frame else [])+["biotype"]+samples
    frame[data].to_csv(output,sep="\t",index=False)
    return output,report,rp

def current_model_genes():
    try:
        from expression_step import model_gene_ids
        return model_gene_ids()
    except (ImportError,OSError,ValueError):
        return None

def prepare_metadata(path,folder):
    frame,report=read_table(path)
    frame,aliases=columns(frame,("sample_id","group"))
    if not {"sample_id","group"}.issubset(frame.columns):
        raise ValueError("Metadata must identify sample_id and group columns.")
    if set(frame.columns)!={"sample_id","group"}:
        raise ValueError("Metadata contains additional columns. Use the metadata editor or provide only sample_id and group.")
    frame=frame[["sample_id","group"]]
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    output=folder/f"metadata_normalized_{uuid4().hex[:12]}.tsv"
    frame.to_csv(output,sep="\t",index=False)
    return output

def prepare_targets(path,folder):
    frame,_=read_table(path)
    frame,_=columns(frame,("sample_id","gene_id"))
    if not {"sample_id","gene_id"}.issubset(frame.columns):
        raise ValueError("Target list needs sample_id and gene_id; reason is optional.")
    frame["gene_id"]=frame.gene_id.map(gene_id)
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    output=folder/f"targets_normalized_{uuid4().hex[:12]}.tsv"
    frame.to_csv(output,sep="\t",index=False)
    return output

def filter_runs(runs, query="", solver="", status="",kind=""):
    q=query.strip().casefold()
    def effective_status(r): return str(r.get("status") or ("complete" if r.get("complete") else "incomplete"))
    return [r for r in runs if (not solver or str(r.get("solver","")).upper()==solver.upper())
            and (not status or effective_status(r)==status)
            and (not kind or r.get("kind")==kind)
            and (not q or q in " ".join(str(r.get(k,"")) for k in ("path","case_label","control_label","solver","created","kind","status")).casefold())]
