"""Verified SBML-FBC steady-state model and isolated draft-network analyses.

Uses sparse SciPy HiGHS LP, not the selected iMAT MILP solver. No flux claims
are made without bounds and an explicit objective. Original model is immutable.
"""
from __future__ import annotations
from dataclasses import dataclass
import hashlib
import io
import json
from pathlib import Path
import re
import time
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linprog

DEFAULT_SHA="53a74c4495ca4af1334ce67b74cc09fc1ab30c7648eef561f478cac2363f13ab"
ESSENTIAL={"MAR09034":(None,-.01),"MAR09048":(None,-.01),"MAR13082":(.0001,None)}
MAX_BYTES=90*1024**2
FBC="http://www.sbml.org/sbml/level3/version1/fbc/version2"

def local(x):return x.rsplit("}",1)[-1]
def attrs(e):return {local(k):v for k,v in e.attrib.items()}
def finite(x):
    try:v=float(x)
    except (TypeError,ValueError):raise ValueError("Missing/invalid finite SBML numeric value.")
    if not np.isfinite(v):raise ValueError("Non-finite SBML value unsupported.")
    return v

def gpr_tree(node):
    tag=local(node.tag)
    if tag=="geneProductAssociation":
        if len(node)!=1:raise ValueError("Invalid GPR association.")
        return gpr_tree(node[0])
    if tag=="geneProductRef":
        gene=attrs(node).get("geneProduct")
        if not gene:raise ValueError("Invalid gene-product reference.")
        return ("gene",gene)
    if tag in ("and","or"):
        if not len(node):raise ValueError("Empty GPR logic.")
        return (tag,tuple(gpr_tree(c) for c in node))
    raise ValueError("Unsupported GPR element: "+tag)
def gpr_genes(tree):
    if tree is None:return set()
    tag,value=tree
    if tag=="gene":return {value}
    return set().union(*(gpr_genes(x) for x in value))
def gpr_active(tree,ko):
    if tree is None:return True
    tag,value=tree
    if tag=="gene":return value not in ko
    if tag=="and":return all(gpr_active(v,ko) for v in value)
    if tag=="or":return any(gpr_active(v,ko) for v in value)
    raise ValueError("Unknown GPR operator.")

@dataclass
class Model:
    path: Path
    sha: str
    species: list
    reactions: list
    names: dict
    species_info: dict
    S: sparse.csr_matrix
    lb: np.ndarray
    ub: np.ndarray
    gprs: dict
    genes: dict
    boundary: np.ndarray
    reference_only: bool=False
    @property
    def rxindex(self):return {r:i for i,r in enumerate(self.reactions)}
    @property
    def metindex(self):return {m:i for i,m in enumerate(self.species)}

def read_model(path,expected_sha,*,reference_only=False,apply_original_bounds=True):
    path=Path(path).expanduser().resolve()
    if not path.is_file() or path.stat().st_size>MAX_BYTES:raise ValueError("Select a local SBML-FBC file <=90 MiB.")
    content=path.read_bytes();sha=hashlib.sha256(content).hexdigest()
    if sha!=expected_sha:raise ValueError("SBML SHA-256 does not match the recorded analysis model.")
    if re.search(br"<!\s*(DOCTYPE|ENTITY)",content,re.I):raise ValueError("DTD/entity declarations are not supported.")
    species=[];species_info={};reactions=[];names={};parameters={};gprs={};genes={};refs=[];bound_refs=[];boundary=[]
    try:
        for _,node in ET.iterparse(io.BytesIO(content),events=("end",)):
            tag=local(node.tag);a=attrs(node)
            if tag=="sbml":
                if a.get("level")!="3":raise ValueError("Only SBML Level 3 FBC is supported.")
            if tag in ("listOfRules","listOfEvents","listOfInitialAssignments","stoichiometryMath"):
                if tag=="stoichiometryMath" or len(node):raise ValueError("Dynamic SBML constructs are unsupported for steady-state LP.")
            elif tag=="parameter":
                k=a.get("id")
                if k:
                    if k in parameters:raise ValueError("Duplicate SBML parameter ID.")
                    if a.get("constant","true") not in ("true","1"):raise ValueError("Nonconstant parameters unsupported.")
                    parameters[k]=finite(a.get("value"))
            elif tag=="species":
                sid=a.get("id")
                if not sid or sid in species_info:raise ValueError("Missing or duplicate species ID.")
                if a.get("boundaryCondition","false") in ("true","1"):raise ValueError("Boundary-condition species outside the verified steady-state scope.")
                species.append(sid);species_info[sid]={"name":a.get("name") or sid,"compartment":a.get("compartment",""),
                    "formula":a.get("chemicalFormula"),"charge":a.get("charge")}
                node.clear()
            elif tag=="geneProduct":
                gene=a.get("id")
                if not gene or gene in genes:raise ValueError("Missing/duplicate gene product ID.")
                genes[gene]=a.get("label") or gene;node.clear()
            elif tag=="reaction":
                rid=a.get("id")
                if not rid or rid in names:raise ValueError("Missing/duplicate reaction ID.")
                names[rid]=a.get("name") or rid;reactions.append(rid)
                if f"{{{FBC}}}lowerFluxBound" not in node.attrib or f"{{{FBC}}}upperFluxBound" not in node.attrib:
                    raise ValueError("Explicit FBC v2 bounds required for every reaction.")
                bound_refs.append((a["lowerFluxBound"],a["upperFluxBound"]))
                parts=[];sides=set()
                for child in node:
                    t=local(child.tag)
                    if t in ("listOfReactants","listOfProducts"):
                        sign=-1 if t=="listOfReactants" else 1
                        for ref in child:
                            if local(ref.tag)!="speciesReference":continue
                            d=attrs(ref)
                            if d.get("constant","true") not in ("true","1") or len(ref):raise ValueError("Variable stoichiometry unsupported.")
                            coef=finite(d.get("stoichiometry","1"))
                            if coef<=0:raise ValueError("Stoichiometry must be positive.")
                            parts.append((d["species"],sign*coef));sides.add(sign)
                    elif t=="geneProductAssociation":
                        gprs[rid]=gpr_tree(child)
                refs.append(parts);boundary.append(len(sides)<2);node.clear()
    except ET.ParseError as exc:raise ValueError("Invalid SBML XML.") from exc
    if not species or not reactions or len(species)>100000 or len(reactions)>50000:raise ValueError("Unsupported SBML dimensions.")
    mi={m:i for i,m in enumerate(species)}
    ri=[];ci=[];vv=[];lb=[];ub=[]
    for j,(parts,(lo,hi)) in enumerate(zip(refs,bound_refs)):
        if lo not in parameters or hi not in parameters:raise ValueError("Missing flux-bound parameter.")
        a,b=parameters[lo],parameters[hi]
        if apply_original_bounds and reactions[j] in ESSENTIAL:
            lower,upper=ESSENTIAL[reactions[j]]
            if lower is not None:a=lower
            if upper is not None:b=upper
        if a>b:raise ValueError("Invalid reaction bounds: "+reactions[j])
        lb.append(a);ub.append(b)
        for m,v in parts:
            if m not in mi:raise ValueError("Reaction references unknown species.")
            ri.append(mi[m]);ci.append(j);vv.append(v)
    if apply_original_bounds and not set(ESSENTIAL).issubset(names):
        raise ValueError("The recorded iMAT workflow requires all three original Human-GEM bound reactions.")
    for rid,tree in gprs.items():
        if not gpr_genes(tree).issubset(genes):raise ValueError("GPR references an undeclared gene product.")
    S=sparse.csr_matrix((vv,(ri,ci)),shape=(len(species),len(reactions)),dtype=float)
    S.sum_duplicates();S.eliminate_zeros()
    return Model(path,sha,species,reactions,names,species_info,S,np.array(lb),np.array(ub),gprs,genes,np.array(boundary,dtype=bool),reference_only)

def load_run_model(run,path,*,reference=False):
    if run.model_identity:
        m=read_model(path,run.model_identity)
        if set(m.reactions)!=set(run.matrix.index):
            raise ValueError("SBML reaction IDs differ from recorded reaction matrix.")
        return m
    if not reference:raise ValueError("This legacy run has no recorded model SHA. Enable explicit reference-only mode for generic Human-GEM QA.")
    return read_model(path,DEFAULT_SHA,reference_only=True)

def draft_bounds(model,run,sample=None):
    lb=model.lb.copy();ub=model.ub.copy()
    if sample in (None,""):
        return lb,ub,"reference template (original iMAT bounds)"
    if model.reference_only:raise ValueError("Sample-specific draft requires a verified run model SHA.")
    if sample not in run.matrix.columns:raise ValueError("Sample not found.")
    active=run.matrix[sample].reindex(model.reactions)
    if active.isna().any():raise ValueError("Reaction alignment failed.")
    off=active.to_numpy()==0
    conflicts=off&((lb>0)|(ub<0))
    if conflicts.any():raise ValueError("Inactive mask conflicts with nonzero mandatory bounds: "+", ".join(np.array(model.reactions)[conflicts][:10]))
    lb[off]=0;ub[off]=0
    return lb,ub,f"sample {sample}; inactive recorded reactions closed"

def lp(model,lb,ub,*,objective=None,direction="max",extra_S=None,extra_ub=None,A_ub=None,b_ub=None,seconds=30):
    lb=np.asarray(lb,dtype=float);ub=np.asarray(ub,dtype=float)
    if not (np.isfinite(lb).all() and np.isfinite(ub).all()) or (lb>ub).any():return {"status":"infeasible_bounds","value":None,"x":None}
    if not 1<=float(seconds)<=300:raise ValueError("LP time limit must be 1–300 seconds.")
    S=model.S;original=len(lb)
    if extra_S is not None:
        S=sparse.hstack([S,extra_S],format="csr")
        lb=np.r_[lb,np.asarray(extra_ub[0],dtype=float)];ub=np.r_[ub,np.asarray(extra_ub[1],dtype=float)]
    c=np.zeros(S.shape[1]) if objective is None else np.asarray(objective,dtype=float)
    if c.shape!=(S.shape[1],) or direction not in ("max","min"):raise ValueError("Invalid LP objective.")
    raw=linprog(-c if direction=="max" else c,A_eq=S,b_eq=np.zeros(S.shape[0]),bounds=list(zip(lb,ub)),
                A_ub=A_ub,b_ub=b_ub,method="highs",options={"time_limit":float(seconds)})
    status={0:"optimal",1:"limit",2:"infeasible",3:"unbounded",4:"numerical_error"}.get(raw.status,"unknown")
    if status!="optimal":return {"status":status,"value":None,"x":None}
    x=np.asarray(raw.x,float)
    error=float(np.max(np.abs(S@x))) if S.shape[0] else 0
    if not np.isfinite(x).all() or error>1e-6 or (x<lb-1e-6).any() or (x>ub+1e-6).any() or (A_ub is not None and (A_ub@x-np.asarray(b_ub)>1e-6).any()):
        return {"status":"verification_failed","value":None,"x":None}
    return {"status":"optimal","value":float(c@x),"x":x[:original],"residual":error}

def react_obj(model,reaction):
    if reaction not in model.rxindex:raise ValueError("Unknown reaction ID: "+str(reaction))
    c=np.zeros(len(model.reactions));c[model.rxindex[reaction]]=1.;return c

def fba(model,lb,ub,reaction,direction="max",seconds=30):
    s=lp(model,lb,ub,objective=react_obj(model,reaction),direction=direction,seconds=seconds)
    table=pd.DataFrame({"reaction_id":model.reactions,"flux":s["x"]}) if s["x"] is not None else pd.DataFrame(columns=["reaction_id","flux"])
    return table,{k:v for k,v in s.items() if k!="x"}

def fva(model,lb,ub,reactions,*,objective=None,fraction=1.,seconds=15,total_seconds=300):
    ids=list(dict.fromkeys(reactions))
    if not 1<=len(ids)<=500:raise ValueError("Select 1–500 reaction IDs per FVA batch.")
    if not 0<=fraction<=1:raise ValueError("FVA optimum fraction must be 0–1.")
    if any(r not in model.rxindex for r in ids):raise ValueError("Unknown reaction ID in FVA list.")
    base=lp(model,lb,ub,seconds=seconds)
    if base["status"]!="optimal":raise ValueError("Base model feasibility not established: "+base["status"])
    A=b=None;optimum=None
    if objective:
        c=react_obj(model,objective);opt=lp(model,lb,ub,objective=c,seconds=seconds)
        if opt["status"]!="optimal" or opt["value"] < -1e-6:raise ValueError("FVA objective must have a proven nonnegative maximum.")
        optimum=opt["value"];A=sparse.csr_matrix(-c.reshape(1,-1));b=[-max(0,optimum)*fraction]
    rows=[];start=time.monotonic()
    for rid in ids:
        if time.monotonic()-start>=total_seconds:break
        c=react_obj(model,rid)
        lo=lp(model,lb,ub,objective=c,direction="min",A_ub=A,b_ub=b,seconds=seconds)
        hi=lp(model,lb,ub,objective=c,direction="max",A_ub=A,b_ub=b,seconds=seconds)
        blocked=bool(max(abs(lo["value"]),abs(hi["value"]))<=1e-6) if lo["status"]==hi["status"]=="optimal" else None
        rows.append({"reaction_id":rid,"minimum":lo["value"],"maximum":hi["value"],"min_status":lo["status"],"max_status":hi["status"],"blocked_under_constraints":blocked})
    return pd.DataFrame(rows),{"requested":len(ids),"tested":len(rows),"objective":objective,"optimum":optimum,
                                "fraction":fraction if objective else None,"complete":len(rows)==len(ids),"flux_zero_tolerance":1e-6}

def formula(text):
    if not text:return None
    # Avoid pretending polymers / generic species have a known formula.
    tokens=re.findall(r"([A-Z][a-z]?)([0-9]*)",text)
    if not tokens or "".join(a+b for a,b in tokens)!=text:return None
    if any(e in {"R","X","D","T"} for e,_ in tokens):return None
    result={}
    for element,count in tokens:result[element]=result.get(element,0)+int(count or 1)
    return result

def structural_qc(model,lb,ub,seconds=30):
    S=model.S.tocsc();active=(np.abs(lb)>1e-12)|(np.abs(ub)>1e-12)
    rows=[]
    for j,rid in enumerate(model.reactions):
        if not active[j]:continue
        start,end=S.indptr[j:j+2];met=S.indices[start:end];coef=S.data[start:end]
        if model.boundary[j] or not len(met):
            rows.append({"reaction_id":rid,"mass_status":"boundary_or_empty","charge_status":"boundary_or_empty"});continue
        tally={};charge=0.;formula_ok=charge_ok=True
        for i,v in zip(met,coef):
            m=model.species_info[model.species[i]]
            f=formula(m["formula"])
            if f is None:formula_ok=False
            else:
                for key,count in f.items():tally[key]=tally.get(key,0.)+v*count
            try:charge+=v*finite(m["charge"])
            except ValueError:charge_ok=False
        mass="unknown" if not formula_ok else "balanced" if all(abs(v)<=1e-6 for v in tally.values()) else "imbalanced"
        ch="unknown" if not charge_ok else "balanced" if abs(charge)<=1e-6 else "imbalanced"
        rows.append({"reaction_id":rid,"mass_status":mass,"charge_status":ch,
                     "element_residual":json.dumps({k:round(v,8) for k,v in tally.items() if abs(v)>1e-6}) if formula_ok else "",
                     "charge_residual":charge if charge_ok else None})
    csr=model.S.tocsr()
    dead=[]
    for i,mid in enumerate(model.species):
        start,end=csr.indptr[i:i+2];idx=csr.indices[start:end];coef=csr.data[start:end]
        produce=((coef>0)&(ub[idx]>1e-12))|((coef<0)&(lb[idx]<-1e-12))
        consume=((coef<0)&(ub[idx]>1e-12))|((coef>0)&(lb[idx]<-1e-12))
        if produce.any()!=consume.any():
            dead.append({"metabolite":mid,"name":model.species_info[mid]["name"],"compartment":model.species_info[mid]["compartment"],
                         "has_possible_producer":bool(produce.any()),"has_possible_consumer":bool(consume.any())})
    feasibility=lp(model,lb,ub,seconds=seconds)
    df=pd.DataFrame(rows)
    return {"reaction_balance":df,"structural_dead_ends":pd.DataFrame(dead,columns=["metabolite","name","compartment","has_possible_producer","has_possible_consumer"])},{
        "reactions":len(model.reactions),"nonzero_bound_reactions":int(active.sum()),"zero_bound_reactions":int((~active).sum()),
        "mass_imbalanced":int(df.mass_status.eq("imbalanced").sum()) if not df.empty else 0,
        "mass_unknown":int(df.mass_status.eq("unknown").sum()) if not df.empty else 0,
        "charge_imbalanced":int(df.charge_status.eq("imbalanced").sum()) if not df.empty else 0,
        "charge_unknown":int(df.charge_status.eq("unknown").sum()) if not df.empty else 0,
        "structural_dead_ends":len(dead),"feasibility":feasibility["status"],
        "caution":"Not full MEMOTE. Structural dead ends are candidate topological gaps, not proof of flux blockage; use FVA for tested reactions. Unknown formulas/charges are not counted as balanced."}

def metabolic_tasks(model,lb,ub,tasks,seconds=20):
    if not isinstance(tasks,list) or not 1<=len(tasks)<=100:raise ValueError("Task JSON must be a list of 1–100 task objects.")
    rows=[];seen=set();rx=model.rxindex;mi=model.metindex
    base=lp(model,lb,ub,seconds=seconds)
    if base["status"]!="optimal":raise ValueError("Base draft is not verified feasible: "+base["status"])
    for t in tasks:
        name=str(t.get("id") or "").strip()
        if not name or name in seen:raise ValueError("Unique task IDs required.")
        seen.add(name);lo=lb.copy();hi=ub.copy()
        bounds=t.get("bounds",{})
        for r,limits in bounds.items():
            if r not in rx or not isinstance(limits,list) or len(limits)!=2:raise ValueError("Invalid task bound: "+r)
            i=rx[r]
            if limits[0] is not None:lo[i]=max(lo[i],finite(limits[0]))
            if limits[1] is not None:hi[i]=min(hi[i],finite(limits[1]))
        # Task-local constraints can only tighten the original sample/template bounds.
        required=t.get("required_fluxes",[])
        for requirement in required:
            r=requirement["reaction"];v=finite(requirement["minimum"]);direction=requirement["direction"]
            if r not in rx or v<=0 or direction not in ("forward","reverse"):raise ValueError("Invalid task reaction requirement.")
            i=rx[r]
            if direction=="forward":lo[i]=max(lo[i],v)
            else:hi[i]=min(hi[i],-v)
        demands=t.get("demands",[])
        if not required and not demands:raise ValueError("A task must define a positive reaction or metabolite demand.")
        if len(demands)>20:raise ValueError("At most 20 demands per task.")
        if demands:
            indices=[];values=[]
            for d in demands:
                if d["metabolite"] not in mi or finite(d["minimum"])<=0:raise ValueError("Invalid metabolite demand.")
                indices.append(mi[d["metabolite"]]);values.append(finite(d["minimum"]))
            add=sparse.csr_matrix((-np.ones(len(indices)),(indices,np.arange(len(indices)))),shape=(len(mi),len(indices)))
            s=lp(model,lo,hi,extra_S=add,extra_ub=(values,[max(1000,v) for v in values]),seconds=seconds)
        else:s=lp(model,lo,hi,seconds=seconds)
        rows.append({"task":name,"description":str(t.get("description","")),"status":"PASS" if s["status"]=="optimal" else "FAIL" if s["status"] in ("infeasible_bounds","infeasible") else "UNDETERMINED",
                     "solver_status":s["status"],"definition":json.dumps(t,ensure_ascii=False)})
    return pd.DataFrame(rows),{"tasks":len(rows),"scope":"Task-local feasibility; not a complete curated Human-GEM/RAVEN task suite. Bounds never widen. Added demand sinks are local to the task, not saved to model."}

def knockout(model,lb,ub,objective,*,genes=(),reactions=(),direction="max",seconds=30):
    ids=set(reactions);known=set(model.genes)
    aliases={}
    for key,label in model.genes.items():aliases.setdefault(label,set()).add(key)
    ko=set()
    for g in genes:
        if g in known:ko.add(g)
        elif len(aliases.get(g,[]))==1:ko.update(aliases[g])
        else:raise ValueError("Unknown or ambiguous gene product: "+g)
    if not ids.issubset(model.rxindex):raise ValueError("Unknown reaction KO ID.")
    ids.update(r for r,t in model.gprs.items() if not gpr_active(t,ko))
    if not ko and not ids:raise ValueError("Select at least one gene or reaction.")
    ref=lp(model,lb,ub,objective=react_obj(model,objective),direction=direction,seconds=seconds)
    if ref["status"]!="optimal":raise ValueError("Baseline objective not verified: "+ref["status"])
    lo=lb.copy();hi=ub.copy();conflicts=[]
    for r in sorted(ids):
        i=model.rxindex[r]
        if lo[i]>0 or hi[i]<0:conflicts.append(r)
        else:lo[i]=hi[i]=0
    if conflicts:
        pert={"status":"infeasible_mandatory_bounds","value":None,"x":None}
    else:pert=lp(model,lo,hi,objective=react_obj(model,objective),direction=direction,seconds=seconds)
    rows=[{"reaction_id":r,"inactivated_by_gpr_or_explicit_ko":True,"mandatory_bound_conflict":r in conflicts} for r in sorted(ids)]
    return pd.DataFrame(rows,columns=["reaction_id","inactivated_by_gpr_or_explicit_ko","mandatory_bound_conflict"]),{
        "objective":objective,"direction":direction,"genes":sorted(ko),"reference_status":ref["status"],"reference_value":ref["value"],
        "knockout_status":pert["status"],"knockout_value":pert["value"],
        "objective_difference":None if pert["value"] is None else pert["value"]-ref["value"],
        "caution":"Simulated GPR/reaction closure under fixed bounds, not expression zeroing or a clinical prediction."}

def export_sbml(model,lb,ub,destination,*,scope,seconds=30):
    """Export an explicitly bound-restricted model copy; do not prune annotations."""
    path=Path(destination)
    if path.resolve()==model.path or model.reference_only:
        raise ValueError("Export requires a verified run model and a different output path.")
    if path.exists():raise ValueError("Refusing to overwrite existing export.")
    status=lp(model,lb,ub,seconds=seconds)
    if status["status"]!="optimal":raise ValueError("Draft not verified feasible; SBML export blocked: "+status["status"])
    data=model.path.read_bytes()
    if hashlib.sha256(data).hexdigest()!=model.sha:raise ValueError("Original SBML changed after loading.")
    # Preserve standard namespace names where possible; original inputs remain untouched.
    for _,(prefix,uri) in ET.iterparse(io.BytesIO(data),events=("start-ns",)):
        if not re.fullmatch(r"ns\d+",prefix or ""):
            try:ET.register_namespace(prefix,uri)
            except ValueError:pass
    tree=ET.ElementTree(ET.fromstring(data))
    core_ns=tree.getroot().tag.split("}")[0]+"}"
    mod=next(x for x in tree.getroot() if local(x.tag)=="model")
    params=next((x for x in mod if local(x.tag)=="listOfParameters"),None)
    if params is None:raise ValueError("Original SBML has no parameter list.")
    existing={attrs(e).get("id") for e in tree.iter() if attrs(e).get("id")}
    byvalue={}
    def bound_id(value):
        value=float(value)
        if value not in byvalue:
            n=len(byvalue);key=f"iMATEXT_SCI_BOUND_{n}"
            while key in existing:n+=1;key=f"iMATEXT_SCI_BOUND_{n}"
            existing.add(key);byvalue[value]=key
            ET.SubElement(params,core_ns+"parameter",{"id":key,"value":repr(value),"constant":"true"})
        return byvalue[value]
    idx=model.rxindex
    for e in tree.iter():
        if local(e.tag)!="reaction":continue
        i=idx[e.get("id")]
        e.set(f"{{{FBC}}}lowerFluxBound",bound_id(lb[i]))
        e.set(f"{{{FBC}}}upperFluxBound",bound_id(ub[i]))
    path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_suffix(".tmp")
    try:
        tree.write(temporary,encoding="utf-8",xml_declaration=True)
        newsha=hashlib.sha256(temporary.read_bytes()).hexdigest()
        checked=read_model(temporary,newsha,apply_original_bounds=False)
        if checked.reactions!=model.reactions or checked.species!=model.species or (checked.S!=model.S).nnz or not np.array_equal(checked.lb,lb) or not np.array_equal(checked.ub,ub):
            raise ValueError("Export round-trip model structure/bounds mismatch.")
        if checked.gprs!=model.gprs:raise ValueError("Export round-trip GPR mismatch.")
        temporary.replace(path)
    finally:temporary.unlink(missing_ok=True)
    return {"file":path.name,"sha256":newsha,"source_model_sha256":model.sha,"scope":scope,
            "feasibility":"optimal","inactive_bounds_0":int(((lb==0)&(ub==0)).sum()),
            "caution":"Bound-restricted draft retains all reactions and annotations; does not claim unique or biologically validated personalized physiology."}


# Clearly labeled, Human-GEM 1.12.0-specific examples; not the official RAVEN list.
BUILTIN_TASKS=[
 {"id":"ATP_hydrolysis","description":"Can cytosolic ATP phosphohydrolase carry positive flux under existing bounds?","required_fluxes":[{"reaction":"MAR03964","direction":"forward","minimum":.001}]},
 {"id":"glucose_phosphorylation","description":"Can cytosolic ATP-dependent glucose phosphorylation carry positive flux?","required_fluxes":[{"reaction":"MAR04394","direction":"forward","minimum":.001}]},
 {"id":"net_glutathione_demand","description":"Can cytosolic GSH support a task-local net demand under existing exchange bounds?","demands":[{"metabolite":"MAM02026c","minimum":.001}]},
 {"id":"net_glutamine_demand","description":"Can cytosolic glutamine support a task-local net demand under existing exchange bounds?","demands":[{"metabolite":"MAM01975c","minimum":.001}]},
 {"id":"net_citrate_demand","description":"Can cytosolic citrate support a task-local net demand?","demands":[{"metabolite":"MAM01587c","minimum":.001}]},
 {"id":"net_palmitate_demand","description":"Can cytosolic palmitate support a task-local net demand?","demands":[{"metabolite":"MAM02674c","minimum":.001}]},
 {"id":"net_GTP_demand","description":"Can cytosolic GTP support a task-local net demand?","demands":[{"metabolite":"MAM02034c","minimum":.001}]}
]
