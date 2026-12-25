"""Phase 6 isolated operations, explicit inputs and auditable outputs."""
from __future__ import annotations
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from phase3_analysis import load_run,file_for
from science_model import load_run_model,draft_bounds,metabolic_tasks,knockout
from science_milp import save_result
from phase6_omics import *

MODES=("gpr","fusion","fusion_imat","metabolites","flux_agreement","annotations","tissue","tissue_tasks","tissue_knockout","pseudobulk")

def execute(req,out):
    from science_solver_recovery import report
    report("Loading completed run and validating operation inputs")
    mode=req["mode"]
    if mode not in MODES:raise ValueError("Unknown Phase 6 operation.")
    r=load_run({"path":Path(req["run_path"]),"complete":True})
    if r.solver.upper()=="MOCK":raise ValueError("Scientific evidence operations cannot use MOCK runs.")
    meta={"operation":mode,"state":"finished","run":r.label,"source_sha256":r.source_files,"run_model_sha256":r.model_identity,
          "original_inputs_unchanged":True,"interpretation":"Exploratory evidence, not experimentally verified biology."}
    p=Path(req["input_path"]).expanduser().resolve()
    if not p.is_file():raise ValueError("Input file not found.")
    report("Reading local evidence: "+mode)
    if mode=="pseudobulk":
        if p.stat().st_size>4*1024**3:raise ValueError("AnnData exceeds 4 GiB guard.")
        a,b=pseudobulk(p,req["donor_column"],req["cell_type_column"])
        meta.update(input_sha256=sha(p),note="Raw count sums. Add verified biotype annotations and suitable normalization before iMAT. Donor is biological replicate; no automatic model reconstruction.")
        save_result(out,{"pseudobulk_counts":a,"pseudobulk_metadata":b},meta);return
    m=load_run_model(r,req["model_path"],reference=bool(req.get("reference",False)))
    meta.update(model_sha256=m.sha,reference_only=m.reference_only)
    fields={"gpr":["gene_id","value"],"fusion":["sample_id","gene_id","layer","value"],"fusion_imat":["sample_id","gene_id","layer","value"],"metabolites":["sample_id","metabolite_id","value","unit"],
      "flux_agreement":["reaction_id","measured","predicted","unit","absolute_tolerance"],"annotations":["model_id","source","accession","version"],
      "tissue":["sample_id","donor_id","tissue"],"tissue_tasks":["sample_id","donor_id","tissue"],"tissue_knockout":["sample_id","donor_id","tissue"]}
    f,digest=table(p,fields[mode]);meta["input_sha256"]=digest
    report("Input schema validated; running "+mode)
    if mode=="gpr":
        a,b,c=explain(m,f,req["reactions"],req.get("missing_policy","strict"))
        # Historical class from exact original recorded scores and cutoffs, separately from alternate scoring.
        sample=req.get("sample")
        if sample:
            if m.reference_only or sample not in r.matrix.columns:raise ValueError("Recorded classification requires matching model and sample.")
            sp=file_for(r.root,"reaction_scores.tsv");cp=file_for(r.root,"expression_cutoffs.tsv")
            d=pd.read_csv(sp,sep="\t",usecols=["reaction_id",sample],dtype={"reaction_id":str})
            if d.reaction_id.duplicated().any() or set(d.reaction_id)!=set(m.reactions):raise ValueError("Recorded score IDs mismatch.")
            cuts=pd.read_csv(cp,sep="\t").set_index("metric").value;low=float(cuts["low_cutoff"]);high=float(cuts["high_cutoff"])
            if not np.isfinite([low,high]).all() or low>high:raise ValueError("Invalid cutoffs.")
            a["recorded_score"]=a.reaction_id.map(pd.to_numeric(d.set_index("reaction_id")[sample],errors="raise"))
            a["recorded_class"]=np.select([a.recorded_score.ge(high),a.recorded_score.ge(0)&a.recorded_score.lt(low)],["high","low"],default="unclassified")
            a["recorded_activity"]=a.reaction_id.map(r.matrix[sample])
            meta.update(recorded_sample=sample,recorded_low=low,recorded_high=high,recorded_score_file_sha256=sha(sp),cutoff_file_sha256=sha(cp))
        frames={"gpr_scores":a,"gpr_tree":b,"gene_mapping":c};meta["note"]="Alternate scores are descriptive; original class is from recorded scores, not inferred from uploaded evidence."
    elif mode in {"fusion","fusion_imat"}:
        a,b,c=fuse(m,f,req["weights"],req.get("min_layers",2));frames={"gene_rank_fusion":a,"layer_evidence":b,"unmatched_genes":c}
        meta["note"]="Within-sample/layer percentile ranks. Not calibrated expression; not automatically fed to the original iMAT pipeline."
        if mode=="fusion_imat":
            from troppo.methods.reconstruction.imat import IMAT
            from science_milp import construct,solve
            low,high,epsilon=map(float,(req["low"],req["high"],req["epsilon"]))
            solver=req["solver"].upper();seconds=int(req.get("solve_seconds",300))
            if not 0<=low<high<=1 or not 1<=seconds<=7200 or solver not in ("GLPK","SCIP","HIGHS","CBC","CPLEX","GUROBI"):raise ValueError("Explicit rank cutoffs 0<=low<high<=1, valid solver/time required.")
            scores=fused_reaction_scores(m,a,req["evidence_sample"])
            problem,counts=construct(IMAT.generate_imat_problem,m.S,m.lb,m.ub,scores,low,high,epsilon)
            x,status=solve(problem,solver,seconds,strict_mip=True)
            frames["fused_reaction_scores"]=pd.DataFrame({"reaction_id":m.reactions,"rank_score":scores})
            meta.update(solver=solver,status=status,rank_low=low,rank_high=high,epsilon=epsilon,evidence_sample=req["evidence_sample"],**counts)
            if x is not None:
                flux=x[:len(m.reactions)]
                frames["experimental_activity"]=pd.DataFrame({"reaction_id":m.reactions,"flux":flux,"active":(abs(flux)>=1e-8).astype(int)})
                meta["objective"]=float(problem.c@x)
            meta["note"]="EXPERIMENTAL rank-fusion iMAT, original sparse TROPPO formulation and explicit thresholds. Missing evidence remains unclassified; not original calibrated expression or validated multi-omics method."
    elif mode=="metabolites":
        frames={"metabolite_evidence":metabolite_evidence(m,f)};meta["note"]="Exact user-mapped species IDs and measured units. No concentration-to-flux conversion."
    elif mode=="flux_agreement":
        if not req.get("confirm_same_units"):raise ValueError("Confirm matched flux units, sign convention, condition and reaction identities.")
        a,b=flux_agreement(m,f);frames={"flux_agreement":a};meta.update(b,note="User-supplied measured and predicted fluxes under explicitly matched conditions.")
    elif mode=="annotations":
        frames={"database_annotations":annotations(m,f)};meta["note"]="Local/versioned user exports only. No database scraping or automatic identifier guesses."
    else:
        a,b=tissue_profiles(r,f,req.get("threshold",.9));frames={"tissue_activity":a,"tissue_summary":b,"tissue_core_comparison":tissue_comparison(a)}
        meta["note"]="Donor-equal descriptive activity profiles; not tissue physiological measurements or a feasible consensus model."
        if mode!="tissue":
            selected=req["samples"]
            if m.reference_only or not 1<=len(selected)<=10 or len(set(selected))!=len(selected) or not set(selected)<=set(r.matrix.columns):raise ValueError("Select 1–10 verified personalized sample models.")
            f=f.copy()
            for field in ("sample_id","donor_id","tissue"):f[field]=ids(f[field])
            lookup=f.set_index("sample_id");rows=[]
            seconds=int(req.get("seconds",20))
            if not 1<=seconds<=60:raise ValueError("LP limit 1–60 s.")
            if mode=="tissue_tasks" and not 1<=len(req["tasks"])<=10:raise ValueError("1–10 explicit metabolic tasks.")
            if mode=="tissue_knockout" and not 1<=len(req["genes"])<=10:raise ValueError("1–10 explicit genes.")
            for s in selected:
                l,u,_=draft_bounds(m,r,s)
                common={"sample_id":s,"donor_id":str(lookup.loc[s,"donor_id"]),"tissue":str(lookup.loc[s,"tissue"])}
                if mode=="tissue_tasks":
                    try:
                        d,_=metabolic_tasks(m,l,u,req["tasks"],seconds)
                        rows.extend([{**common,**x} for x in d.to_dict("records")])
                    except ValueError as exc:rows.append({**common,"status":"UNDETERMINED","error":str(exc)})
                else:
                    for gene in req["genes"]:
                        try:
                            _,d=knockout(m,l,u,req["objective_reaction"],genes=[gene],seconds=seconds)
                            rows.append({**common,"gene":gene,**{k:d[k] for k in ("reference_value","knockout_value","knockout_status","objective_difference")}})
                        except ValueError as exc:rows.append({**common,"gene":gene,"knockout_status":"UNDETERMINED","error":str(exc)})
            frames["tissue_simulations"]=pd.DataFrame(rows)
    save_result(out,frames,meta)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--request",type=Path,required=True);p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    try:execute(json.loads(a.request.read_text(encoding="utf-8")),a.output)
    except Exception as exc:
        save_result(a.output,{},{"state":"failed","error":str(exc)});raise
