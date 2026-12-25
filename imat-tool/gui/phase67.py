"""Integrated biological interpretation and workflow manager in Results."""
from __future__ import annotations
import json
from pathlib import Path
from nicegui import run,ui
from gui.science_widgets import number,select,text_input,textarea,checkbox,Status,summary,guidance,TaskBuilder,JsonOptions,module_selector
from gui.jobs import JOBS
from gui.phase3 import language,mini_table
from phase3_analysis import load_run
from model_source import DEFAULT_MODEL
from science_runtime import operation,folder,archive
from phase5_environment import template
from phase7_workflows import expand,execute,export_plan,worker,results_archive,MODES
from phase6_omics import SOURCES
import pandas as pd

CONFIG={
 "gpr":{"reactions":[],"missing_policy":"strict","sample":""},
 "fusion":{"weights":{"transcriptomics":1,"proteomics":1},"min_layers":2},
 "fusion_imat":{"weights":{"transcriptomics":1,"proteomics":1},"min_layers":2,"evidence_sample":"","low":.2,"high":.8,"epsilon":1,"solver":"GLPK","solve_seconds":300},
 "metabolites":{},"flux_agreement":{"confirm_same_units":False},"annotations":{},
 "tissue":{"threshold":.9},"tissue_tasks":{"threshold":.9,"samples":[],"tasks":[],"seconds":20},
 "tissue_knockout":{"threshold":.9,"samples":[],"genes":[],"objective_reaction":"","seconds":20},
 "pseudobulk":{"donor_column":"donor","cell_type_column":"cell_type"},
}
LABELS={"gpr":"Advanced GPR analysis","fusion":"Multi-omics gene evidence","fusion_imat":"Experimental rank-fusion iMAT","metabolites":"Metabolomics evidence","flux_agreement":"Measured flux comparison","annotations":"Versioned database annotation","tissue":"Tissue / cell-type activity profiles","tissue_tasks":"Tissue metabolic task validation","tissue_knockout":"Tissue gene dependency screen","pseudobulk":"Single-cell donor pseudobulk (.h5ad)"}
COLUMNS={"gpr":"gene_id,value","fusion":"sample_id,gene_id,layer,value","fusion_imat":"sample_id,gene_id,layer,value","metabolites":"sample_id,metabolite_id,value,unit","flux_agreement":"reaction_id,measured,predicted,unit,absolute_tolerance","annotations":"model_id,source,accession,version","tissue":"sample_id,donor_id,tissue","tissue_tasks":"sample_id,donor_id,tissue","tissue_knockout":"sample_id,donor_id,tissue","pseudobulk":"AnnData X: raw counts; obs: donor and cell type columns; var_names: unique genes."}
def obj(s):
    x=json.loads(s)
    if not isinstance(x,dict):raise ValueError("Expected JSON object.")
    return x
def model_default(r):
    info=r.info.get("model") or {}
    return str((info.get("path") if isinstance(info,dict) else None) or DEFAULT_MODEL)
def show_tables(path):
    for f in sorted(path.glob("*.tsv")):
        with ui.expansion(f.name+" · preview").classes("w-full"):
            try:
                cols=list(pd.read_csv(f,sep="\t",nrows=0).columns)[:15]
                mini_table(pd.read_csv(f,sep="\t",usecols=cols,nrows=50,dtype=str,keep_default_na=False).to_dict("records"))
            except pd.errors.EmptyDataError:ui.label("No rows.")
def run_biology(r,req):
    with operation(JOBS):
        p=folder(r,"phase_six_"+req["mode"])
        status=worker({"engine":"phase6","wall_seconds":int(req.pop("wall_seconds"))},{**req,"run_path":str(r.root)},p)
        (p/"execution_status.json").write_text(json.dumps(status,indent=2),encoding="utf-8")
        return p,archive(p),status
def phase6(r, fixed_mode=None):
    ui.label(language("Evidence layers are kept separate from original iMAT scores.","Kanıt katmanları özgün iMAT skorlarından ayrı tutulur.")).classes("t-small")
    if r.solver.upper()=="MOCK":ui.label("MOCK results cannot support scientific analysis.");return
    model=text_input("Verified SBML path",value=model_default(r)).classes("w-full")
    with ui.expansion(language("Legacy model settings","Eski model ayarları"),value=False).classes("w-full"):
        ref=checkbox("Allow reference-only model for legacy run")
    mode=module_selector(LABELS,default="gpr",label="Analysis",fixed_mode=fixed_mode)
    if fixed_mode is None: guidance(mode)
    path=text_input("Local CSV/TSV or H5AD input path").classes("w-full")
    schema=ui.label("Required columns / data: "+COLUMNS[mode.value]).classes("t-small whitespace-normal")
    cfg=JsonOptions("Analysis options",json.dumps(CONFIG[mode.value],indent=2))
    def update():
        cfg.value=json.dumps(CONFIG[mode.value],indent=2);schema.set_text("Required columns / data: "+COLUMNS[mode.value])
    mode.on_value_change(lambda _:update())
    if fixed_mode is None or fixed_mode=="annotations":
        with ui.expansion("Database sources / local versioned annotations").classes("w-full"):
            ui.label("Download authorized exports independently; normalize to model_id, source, accession, version. No automatic upload or network request.")
            for name,url in SOURCES.items():ui.link(name,url,new_tab=True)
    with ui.expansion(language("Advanced computational settings","İleri hesaplama ayarları"),value=False).classes("w-full"):
        wall=number("Hard worker wall-clock limit (seconds)",value=1800,min=30,max=7200)
    result=ui.column().classes("w-full gap-2")
    async def go():
        button.disable();result.clear()
        with result:status=ui.label("Running isolated biological evidence worker…");progress=Status()
        try:
            req=obj(cfg.value);req.update(mode=mode.value,input_path=path.value,model_path=model.value,reference=bool(ref.value),wall_seconds=int(wall.value))
            if not 30<=req["wall_seconds"]<=7200:raise ValueError("Wall limit 30–7200 seconds.")
            p,z,s=await progress.execute(run_biology,r,req)
            with result:
                status.set_text(s["worker_status"]);ui.label(str(p)).classes("t-small break-all")
                ui.button("Download evidence ZIP",on_click=lambda:ui.download.file(z),icon="download")
                if (p/"result.json").is_file():
                    meta=json.loads((p/"result.json").read_text(encoding="utf-8"));summary(meta)
                    with ui.expansion("Technical methods / provenance"):ui.label(json.dumps(meta,indent=2)).style("white-space:pre-wrap;overflow-wrap:anywhere")
                tree_path=p/"gpr_tree.tsv"
                if tree_path.is_file():
                    try:
                        data=pd.read_csv(tree_path,sep="\t",dtype=str,keep_default_na=False)
                        roots=[]
                        for rid,group in data.groupby("reaction_id",sort=False):
                            root={"id":rid,"label":rid,"children":[]};nodes={}
                            for row in group.to_dict("records"):
                                node={"id":rid+":"+row["node"],"label":row["type"]+" · "+row["gene_label"]+" | "+(row["score"] or "missing"),"children":[]}
                                nodes[row["node"]]=node
                                parent=row["node"].rsplit(".",1)[0] if "." in row["node"] else None
                                (nodes[parent]["children"] if parent else root["children"]).append(node)
                            roots.append(root)
                        with ui.expansion("GPR AND / OR tree",value=True).classes("w-full"):
                            ui.tree(roots,node_key="id",label_key="label").classes("w-full")
                    except pd.errors.EmptyDataError:pass
                show_tables(p)
        except Exception as exc:status.set_text(str(exc));ui.notify(str(exc),type="negative")
        finally:
            with result:progress.diagnostics()
            button.enable()
    button=ui.button("Run biological interpretation",on_click=go,icon="play_arrow")

def default_request(engine,mode,r):
    if engine=="phase6":return {"mode":mode,"input_path":"","reference":False,**CONFIG[mode]}
    if engine=="phase4":
        return {"mode":mode,"sample":str(r.matrix.columns[0]),"solver":r.solver,"solve_seconds":60,**({"count":3} if mode=="alternatives" else {"scenarios":[{"low":1,"high":3,"epsilon":1}]})}
    q={"mode":mode,"sample":"","reference":False,"profile":template(),"objective":{},"direction":"max","solver":r.solver,"seconds":30,"solver_seconds":300,"genes":[],"reactions":[]}
    extras={"fva":{"ids":[],"fraction":1},"pfba":{"fraction":1},"loopless":{"potential_bound":1000,"potential_epsilon":.01},
            "sampling":{"sampling_method":"sparse","fraction":1,"count":50,"warmup":24,"burn":100,"thin":5,"seed":1},
            "compare":{"comparison_method":"pfba","comparison_profile":template()},
            "moma":{"moma_method":"linear"},"room":{"room_delta":.03,"room_epsilon":.001},
            "rescue":{"target":0,"candidate_limit":100,"candidates":[],"rescue_profiles":[],"tasks":[]},
            "gapfill":{"target":0,"candidates":[],"penalties":{},"confirm_gapfill":False,"export_rescued":False}}
    return {**q,**extras.get(mode,{})}
def batch(r,plan,model,previous=None,progress=None):
    with operation(JOBS):
        out=Path(previous).resolve() if previous else folder(r,"phase_seven_workflow")
        from science_progress import bind_current
        if previous:
            # Only explicitly selected workflow directories for current run from manager.
            if out not in history(r):raise ValueError("Choose a workflow for this completed run.")
            bind_current(out)
        states=execute(plan,r.root,model,out,resume=bool(previous),progress=progress)
        return out,states,results_archive(out)
def history(r):
    from app_paths import RESULTS
    base=RESULTS/"scientific_extension"/r.kind/r.name
    return sorted((p.resolve() for p in base.glob("phase_seven_workflow_*") if (p/"workflow_manifest.json").is_file()),reverse=True)
def package(r,plan,model):
    with operation(JOBS):
        path=folder(r,"phase_seven_export")/"portable_workflow.zip"
        return export_plan(plan,r.root,model,path)
def phase7(r):
    if r.solver.upper()=="MOCK":ui.label("MOCK results cannot support scientific workflows.");return
    ui.label("Build independent scientific jobs on this completed run. Original data and model remain unchanged. Grid sweeps are descriptive; no automatic scientific objective selection.").classes("t-small")
    model=text_input("Verified SBML path",value=model_default(r)).classes("w-full")
    plan_summary=ui.label("No jobs added yet.").classes("t-small whitespace-normal")
    with ui.expansion("Advanced workflow plan (JSON)",value=False).classes("w-full"):
        plan=textarea("Workflow plan (JSON)",value=json.dumps({"name":"Scientific workflow","jobs":[],"continue_on_error":False},indent=2)).classes("w-full")
    def describe_plan(_=None):
        try:
            p=obj(plan.value)
            jobs=p["jobs"]
            plan_summary.set_text(f"{len(jobs)} job definitions · "+", ".join(str(j.get("name","Unnamed")) for j in jobs) if jobs else "No jobs added yet.")
        except (ValueError,KeyError,TypeError,AttributeError):
            plan_summary.set_text("Invalid or incomplete workflow JSON; review before starting.")
    plan.on_value_change(describe_plan)
    with ui.expansion("Add job / parameter grid",value=True).classes("w-full"):
        name=text_input("Unique job ID",value="experiment_1")
        engine=select(list(MODES),value="phase5",label="Engine")
        mode=select(sorted(MODES["phase5"]),value="fba",label="Operation")
        request=textarea("Job request",value=json.dumps(default_request("phase5","fba",r),indent=2)).classes("w-full")
        grid=textarea("Optional parameter grid, e.g. {\"fraction\":[0.8,0.9,1]}",value="{}").classes("w-full")
        wall=number("Wall seconds / job",value=1800,min=30,max=7200)
        def change():
            if mode.value not in MODES[engine.value]:mode.set_options(sorted(MODES[engine.value]),value=sorted(MODES[engine.value])[0])
            request.value=json.dumps(default_request(engine.value,mode.value,r),indent=2)
        engine.on_value_change(lambda _:change());mode.on_value_change(lambda _:change())
        def add():
            try:
                p=obj(plan.value);p["jobs"].append({"name":name.value,"engine":engine.value,"request":obj(request.value),"grid":obj(grid.value),"wall_seconds":int(wall.value)})
                n=len(expand(p));plan.value=json.dumps(p,indent=2);ui.notify(f"{n} expanded jobs.")
            except Exception as exc:ui.notify(str(exc),type="negative")
        ui.button("Add job",on_click=add,icon="add")
    previous=select({"":"New workflow",**{str(p):p.name for p in history(r)}},label="Experiment manager / resume",value="").classes("w-full")
    def load():
        try:
            if previous.value:plan.value=(Path(previous.value)/"plan.json").read_text(encoding="utf-8")
        except Exception as exc:ui.notify(str(exc),type="negative")
    previous.on_value_change(lambda _:load())
    out=ui.column().classes("w-full")
    async def run_batch():
        start.disable();export.disable();out.clear()
        with out:status=ui.label("Running workflow…");meter=Status()
        try:
            def progress(job,done,total):meter.tracker.progress(job,done,total)
            p,states,z=await meter.execute(batch,r,obj(plan.value),model.value,previous.value or None,progress)
            with out:
                status.set_text(f"{sum(s['worker_status']=='completed' for s in states)}/{len(expand(obj(plan.value)))} completed workers")
                ui.label(str(p)).classes("t-small break-all");show_tables(p)
                ui.button("Download workflow summary",on_click=lambda:ui.download.file(p/"workflow_summary.tsv"))
                ui.button("Download workflow results ZIP",on_click=lambda:ui.download.file(z))
            previous.set_options({"":"New workflow",**{str(x):x.name for x in history(r)}},value=str(p))
        except Exception as exc:status.set_text(str(exc));ui.notify(str(exc),type="negative")
        finally:
            with out:meter.diagnostics()
            start.enable();export.enable()
    async def pack():
        start.disable();export.disable()
        try:
            p=await run.io_bound(package,r,obj(plan.value),model.value);ui.download.file(p)
        except Exception as exc:ui.notify(str(exc),type="negative")
        finally:start.enable();export.enable()
    with ui.row():
        start=ui.button("Run / resume workflow",on_click=run_batch,icon="play_arrow")
        export=ui.button("Export portable CLI / Slurm plan",on_click=pack,icon="download").props("outline")

def panel(entry):
    if not entry.get("complete") or entry.get("status","complete")!="complete":return
    for title,display in [(language("Multi-Omics & Biological Interpretation · Phase 6","Multi-Omics ve Biyolojik Yorumlama · Faz 6"),phase6),
                          (language("Automation & Reproducibility · Phase 7","Otomasyon ve Tekrarlanabilirlik · Faz 7"),phase7)]:
        with ui.expansion(title,icon="science").classes("w-full panel panel-tight"):
            body=ui.column().classes("w-full gap-3")
            def build(body=body,display=display):
                body.clear()
                with body:
                    try:display(load_run(entry))
                    except Exception as exc:ui.label(str(exc))
            ui.button("Open workspace",on_click=build).props("outline")
