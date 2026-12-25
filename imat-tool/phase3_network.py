"""Verified local SBML reaction-metabolite neighbourhood. Never treats activity as flux."""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import hashlib
import io
from pathlib import Path
import re
import xml.etree.ElementTree as ET

MAX_MODEL_BYTES=90*1024**2
DEFAULT_SHA="53a74c4495ca4af1334ce67b74cc09fc1ab30c7648eef561f478cac2363f13ab"

@dataclass
class MetabolicModel:
    sha256: str
    name: str
    species: dict
    reactions: dict
    neighbours: dict
    reference_only: bool

def local(tag): return tag.rsplit("}",1)[-1]

def load_model(path,run,*,allow_reference=False):
    path=Path(path).expanduser()
    if not path.is_file() or path.stat().st_size>MAX_MODEL_BYTES:
        raise ValueError("Select a local SBML file smaller than 90 MiB.")
    content=path.read_bytes()
    sha=hashlib.sha256(content).hexdigest()
    if run.model_identity:
        if sha!=run.model_identity: raise ValueError("SBML SHA-256 differs from the recorded analysis model; overlay blocked.")
    elif not (allow_reference and sha==DEFAULT_SHA):
        raise ValueError("This older run has no model hash. Only the verified bundled Human-GEM reference can be viewed explicitly; no activity overlay is asserted.")
    # XML declarations and external entity resolution are not needed for standard SBML.
    if re.search(br"<!\s*(DOCTYPE|ENTITY)",content,re.I):
        raise ValueError("DTD/entity declarations are not supported.")
    species={};reactions={};neighbours=defaultdict(set);name=path.name
    try:
        for _,node in ET.iterparse(io.BytesIO(content),events=("end",)):
            tag=local(node.tag)
            if tag=="species":
                key=node.get("id")
                if key:
                    if key in species:raise ValueError("Duplicate SBML species ID.")
                    species[key]={"name":node.get("name") or key,"compartment":node.get("compartment") or ""}
                node.clear()
            elif tag=="reaction":
                key=node.get("id")
                if not key:raise ValueError("SBML reaction lacks ID.")
                if key in reactions:raise ValueError("Duplicate SBML reaction ID.")
                parts=[]
                for child in node:
                    side={"listOfReactants":"reactant","listOfProducts":"product"}.get(local(child.tag))
                    if not side:continue
                    for ref in child:
                        if local(ref.tag)!="speciesReference":continue
                        sid=ref.get("species")
                        if not sid:continue
                        # No assumption on missing/nonconstant stoichiometry.
                        coeff=ref.get("stoichiometry")
                        if any(local(c.tag)=="stoichiometryMath" for c in ref):coeff=None
                        parts.append({"species":sid,"side":side,"coefficient":coeff})
                        neighbours[sid].add(key)
                reactions[key]={"name":node.get("name") or key,"reversible":node.get("reversible"),"parts":parts}
                node.clear()
            elif tag=="model":
                name=node.get("id") or name
            if len(species)>100_000 or len(reactions)>50_000:
                raise ValueError("SBML model is too large for the local network viewer.")
    except ET.ParseError as exc:
        raise ValueError("Invalid SBML XML.") from exc
    if not species or not reactions:raise ValueError("SBML model has no species or reactions.")
    return MetabolicModel(sha,name,species,reactions,dict(neighbours),not bool(run.model_identity))

def model_reaction(model,run_id):
    # Standard COBRA SBML files may encode reaction IDs with an R_ prefix.
    if run_id in model.reactions:return run_id
    candidate="R_"+run_id
    if candidate in model.reactions:return candidate
    raise ValueError("Reaction does not exist in the selected SBML model.")

def network(model,run,focus,neighbour_limit=0):
    if not 0<=int(neighbour_limit)<=15:raise ValueError("Neighbour limit must be 0–15.")
    fid=model_reaction(model,str(focus))
    focus_species={p["species"] for p in model.reactions[fid]["parts"]}
    candidates=set().union(*(model.neighbours.get(s,set()) for s in focus_species))-{fid}
    ranked=sorted(candidates,key=lambda r:(-len(focus_species & {p["species"] for p in model.reactions[r]["parts"]}),r))
    selected=[fid]+ranked[:int(neighbour_limit)]
    nodes=[];links=[];details=[];seen=set()
    # Never overlay data from unverifiable old runs, even for matching IDs.
    for r in selected:
        meta=model.reactions[r]
        candidate=r if r in run.matrix.index else r.removeprefix("R_")
        effect=None;cmean=None;amean=None
        if not model.reference_only and candidate in run.matrix.index:
            row=run.matrix.loc[candidate]
            cmean=float(row[run.control_mask].mean());amean=float(row[run.case_mask].mean());effect=amean-cmean
        nodes.append({"id":"r:"+r,"name":r,"category":0,"description":meta["name"],"focus":r==fid,
                      "effect":effect,"control":cmean,"case":amean,"reversible":meta["reversible"]})
        for p in meta["parts"]:
            s=p["species"]
            if s not in model.species:raise ValueError("SBML reaction references an undefined metabolite.")
            sp=model.species[s]
            if s not in seen:
                nodes.append({"id":"m:"+s,"name":s,"category":1,"description":sp["name"],"compartment":sp["compartment"]})
                seen.add(s)
            source,target=("m:"+s,"r:"+r) if p["side"]=="reactant" else ("r:"+r,"m:"+s)
            links.append({"source":source,"target":target,"coefficient":p["coefficient"],"reversible":meta["reversible"]})
            details.append({"reaction":r,"reaction_name":meta["name"],"side":p["side"],"metabolite":s,
                            "name":sp["name"],"compartment":sp["compartment"],"coefficient":p["coefficient"],
                            "reversible":meta["reversible"],"control_fraction":cmean,"case_fraction":amean})
    if len(nodes)>400 or len(links)>800:raise ValueError("Neighbourhood is too large. Reduce neighbour count.")
    return {"focus":fid,"nodes":nodes,"links":links,"details":details,"shown_neighbours":len(selected)-1,
            "available_neighbours":len(ranked),"reference_only":model.reference_only,"model_sha256":model.sha256,
            "description":"SBML reactant/product connectivity. Arrows are structural orientation, not measured flux. Neighbours share at least one metabolite; common cofactors may create many links."}
