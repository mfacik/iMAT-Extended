"""Scientific extension panel; operates on completed analyses without editing them."""
from __future__ import annotations
import json
from pathlib import Path
from nicegui import run,ui
from gui.science_widgets import number,select,text_input,textarea,checkbox,Status,summary,guidance,TaskBuilder,JsonOptions,module_selector
from gui.jobs import JOBS
from gui.backend import core, RESULTS_ROOT
from gui.phase3 import mini_table,language
from model_source import DEFAULT_MODEL
from phase3_analysis import load_run,file_for
import science_runtime as runtime

MODES={
 "qc":"01 · Automated model QC", "tasks":"02 · Metabolic task validation",
 "alternatives":"03 · Alternative optimal solutions", "consensus":"04 · Cohort consensus / core network",
 "differential":"05 · Advanced differential reaction analysis", "pathways":"06 · Pathway permutation",
 "metabolites":"07 · Reporter metabolite analysis", "threshold":"08 · Threshold customization",
 "sensitivity":"09 · Sensitivity analysis", "sbml":"10 · Personalized SBML export",
 "fba":"11a · Flux balance analysis", "fva":"11b · Flux variability analysis",
 "knockout":"12 · Gene and reaction knockout"
}
REPLAY={"alternatives","threshold","sensitivity"}
LP={"qc","tasks","sbml","fba","fva","knockout"}
TR={"qc":"Model kalite kontrolü","tasks":"Metabolik görev doğrulama","alternatives":"Alternatif optimumlar","consensus":"Kohort konsensüsü","differential":"Gelişmiş diferansiyel analiz","pathways":"Yolak permütasyonu","metabolites":"Reporter metabolit","threshold":"Eşik özelleştirme","sensitivity":"Duyarlılık analizi","sbml":"Kişiselleştirilmiş SBML","fba":"Akı denge analizi","fva":"Akı değişkenlik analizi","knockout":"Gen ve reaksiyon knockout"}
def split(s):return list(dict.fromkeys(str(s or "").replace(","," ").split()))
def process(r,mode,c):
    from science_model import load_run_model,draft_bounds,structural_qc,metabolic_tasks,fba,fva,knockout,export_sbml
    from science_statistics import consensus,independent,paired,pathway_features,permutation,reporter_metabolites,covariate_logistic,pathway_overrepresentation
    import pandas as pd
    import hashlib
    if r.solver.upper()=="MOCK":raise ValueError("MOCK results are simulated and cannot be used in Scientific Extension.")
    with runtime.operation(JOBS):
        out=runtime.folder(r,mode)
        frames={};meta={}
        if mode in REPLAY:
            pick={k:c[k] for k in ("sample","solver","model_path","solve_seconds")};pick.update(mode=mode,run_path=str(r.root),solver_threads=int(c.get("solver_threads",1)))
            if mode=="alternatives":pick["count"]=int(c["count"])
            else:pick["scenarios"]=[{"low":c["low"],"high":c["high"],"epsilon":c["epsilon"]}] if mode=="threshold" else json.loads(c["scenarios"])
            runtime.milp_worker(out,pick,int(c["timeout"]))
        elif mode=="consensus":
            frames["consensus"]=consensus(r,c["core"],c["absent"]);meta={"core_frequency":c["core"],"low_frequency":c["absent"],"category_counts":{str(k):int(v) for k,v in frames["consensus"].category.value_counts().items()},"interpretation":"Descriptive binary reaction activity; not a flux-feasible consensus model."}
        elif mode=="differential":
            if not c["confirmed"]:raise ValueError("Confirm the statistical design before running.")
            if c["design"]=="independent":frames["differential"]=independent(r);meta={"method":"Fisher exact, Newcombe risk difference 95% CI, approximate OR CI, BH"}
            elif c["design"]=="paired":
                other=load_run({"path":Path(c["prior"]),"complete":True,"status":"complete"})
                if other.solver.upper()=="MOCK":raise ValueError("MOCK comparison not supported.")
                frames["paired"]=paired(other,r,group=c["group"] or None);meta={"method":"Exact McNemar, matched sample IDs","before":other.label,"before_source_sha256":other.source_files,"group":c["group"]}
            else:
                from data_management import read_table
                path=Path(c["covariates"]);digest=hashlib.sha256(path.read_bytes()).hexdigest()
                cov,_=read_table(path);cov["sample_id"]=cov["sample_id"].astype(str)
                frames["adjusted"],meta=covariate_logistic(r,cov,split(c["ids"]));meta["covariate_sha256"]=digest
        elif mode in {"pathways","metabolites"}:
            if not c["confirmed"]:raise ValueError("Confirm independent and exchangeable biological samples.")
            settings=dict(min_size=int(c["min_size"]),max_size=int(c["max_size"]),permutations=int(c["permutations"]),seed=int(c["seed"]))
            if mode=="pathways":
                features=pathway_features(r)
                frames["pathways"],meta=permutation(r,features,**settings)
                frames["pathway_enrichment"],meta["overrepresentation"]=pathway_overrepresentation(r,features,alpha=float(c["alpha"]),min_effect=float(c["effect"]),min_size=settings["min_size"],max_size=settings["max_size"])
            else:
                from phase3_network import load_model
                model=load_model(Path(c["model_path"]),r,allow_reference=False)
                frames["reporter_metabolites"],meta=reporter_metabolites(r,model,**settings)
        elif mode in LP:
            m=load_run_model(r,Path(c["model_path"]),reference=c.get("reference",False))
            lb,ub,scope=draft_bounds(m,r,c["sample"])
            common={"scope":scope,"source_model_sha256":m.sha,"reference_only":m.reference_only,"lp_engine":"Native highspy when available, with SciPy HiGHS/CPLEX numerical recovery (see progress.log)","lp_seconds_per_call":c["seconds"]}
            seconds=int(c["seconds"])
            if mode=="qc":
                frames,meta=structural_qc(m,lb,ub,seconds)
                if split(c["ids"]):
                    if meta["feasibility"]=="optimal":
                        try:
                            frames["tested_flux_ranges"],detail=fva(m,lb,ub,split(c["ids"]),seconds=seconds)
                            meta["targeted_flux_range"]=detail
                        except (RuntimeError,ValueError) as exc:meta["targeted_flux_range"]={"status":"not_established","error":str(exc)}
                    else:meta["targeted_flux_range"]={"status":"skipped","reason":"Base model feasibility not established"}
            elif mode=="tasks":frames["tasks"],meta=metabolic_tasks(m,lb,ub,json.loads(c["tasks"]),seconds)
            elif mode=="fba":
                frames["fluxes"],meta=fba(m,lb,ub,c["objective"],c["direction"],seconds);meta.update(objective=c["objective"],direction=c["direction"])
            elif mode=="fva":
                frames["flux_ranges"],meta=fva(m,lb,ub,split(c["ids"]),objective=c["objective"] or None,fraction=float(c["fraction"]),seconds=seconds)
            elif mode=="knockout":frames["knockout_reactions"],meta=knockout(m,lb,ub,c["objective"],genes=split(c["genes"]),reactions=split(c["ids"]),direction=c["direction"],seconds=seconds)
            elif mode=="sbml":
                if not c["sample"]:raise ValueError("Select a sample for personalized export.")
                meta=export_sbml(m,lb,ub,out/"personalized_model.xml",scope=scope,seconds=seconds)
            meta.update(common)
        else:raise ValueError("Unknown extension operation.")
        for name,table in frames.items():
            if "p_bh" in table.columns:
                meta.setdefault("statistical_summary",{})[name]={"features":len(table),"BH_le_0.05":int(table["p_bh"].le(.05).sum()),"undefined_BH":int(table["p_bh"].isna().sum())}
        if mode not in REPLAY:runtime.write(out,r,mode,frames,meta)
        pack=runtime.archive(out)
        return out,pack

def panel(entry):
    if not entry.get("complete") or entry.get("status","complete")!="complete":return
    with ui.expansion(language("Scientific Extension · Phase 4","Bilimsel Genişletme · Phase 4"),icon="science").classes("w-full panel panel-tight"):
        ui.label(language("Separate, reproducible scientific experiments on completed runs. Original results remain unchanged.","Tamamlanan analizlerde ayrı bilimsel deneyler. Orijinal sonuçlar değişmez.")).classes("t-small")
        content=ui.column().classes("w-full gap-3")
        async def start():
            opener.disable()
            try:r=await run.io_bound(load_run,entry)
            except Exception as exc:ui.notify(str(exc),type="negative");opener.enable();return
            with content:dashboard(r)
            opener.set_visibility(False)
        opener=ui.button(language("Open scientific workspace","Bilimsel çalışma alanını aç"),on_click=start,icon="science").props("outline")

def dashboard(r, fixed_mode=None):
    import pandas as pd
    from science_model import BUILTIN_TASKS
    if r.solver.upper()=="MOCK":
        ui.label("MOCK run: simulated data is not supported by this scientific workspace.");return
    ui.label(f"{r.label} · {len(r.matrix)} reactions · {len(r.matrix.columns)} samples · {r.solver}").classes("t-small")
    if not r.model_identity:ui.label("Legacy run: no recorded model SHA. Only generic reference-template LP and recorded activity statistics are available.").classes("t-small")
    options={k:language(v,TR[k]) for k,v in MODES.items()}
    mode=module_selector(options,default="qc",label=language("Scientific module","Bilimsel modül"),fixed_mode=fixed_mode)
    if fixed_mode is None: guidance(mode)
    form=ui.column().classes("w-full gap-2")
    output=ui.column().classes("w-full gap-2")
    widgets={}
    def add(key,element):widgets[key]=element;return element
    def redraw():
        form.clear();widgets.clear()
        m=mode.value
        with form:
            if m in LP|REPLAY|{"metabolites"}:
                model=r.info.get("model") or {}
                path=model.get("path") if isinstance(model,dict) else None
                add("model_path",text_input("SBML path",value=str(path or DEFAULT_MODEL)).classes("w-full"))
            if m in LP|REPLAY:
                sample_options={str(s):str(s) for s in r.matrix.columns}
                if m in LP and m!="sbml":sample_options={"":"Reference template",**sample_options}
                initial="" if "" in sample_options else str(r.matrix.columns[0])
                add("sample",select(sample_options,value=initial,label="Sample / template",with_input=True).classes("w-full"))
                if m in LP:
                    with ui.expansion(language("Advanced computational settings","İleri hesaplama ayarları"),value=False).classes("w-full"):
                        add("reference",checkbox("Allow generic reference-only QA for legacy runs",value=False))
                        add("seconds",number("LP time limit per call (seconds)",value=30,min=1,max=300,step=1))
                        ui.label("LP prefers native highspy; SciPy HiGHS and CPLEX are logged recovery engines on numerical failure; original bounds and checks are unchanged.").classes("t-small")
            if m in REPLAY:
                with ui.expansion(language("Solver & computational limits","Çözücü ve hesaplama sınırları"),value=False).classes("w-full"):
                    solvers=["GLPK","SCIP","HIGHS","CBC","GUROBI","CPLEX"]
                    add("solver",select(solvers,value=r.solver.upper() if r.solver.upper() in solvers else "GLPK",label="Installed iMAT solver"))
                    add("solve_seconds",number("Solver limit per call where supported (seconds)",value=300,min=1,max=7200))
                    add("solver_threads",number("Solver threads requested",value=1,min=1,max=min(32,__import__("os").cpu_count() or 1),step=1))
                    add("timeout",number("Hard experiment wall limit (seconds)",value=1800,min=30,max=7200))
                ui.label("One isolated process; partial completed results retained. Exact optimality required.").classes("t-small")
                if m=="alternatives":add("count",number("Maximum distinct indicator assignments",value=5,min=2,max=20,step=1))
                else:
                    try:
                        cut=pd.read_csv(file_for(r.root,"expression_cutoffs.tsv"),sep="\t").set_index("metric").value
                        low,high=float(cut["low_cutoff"]),float(cut["high_cutoff"])
                    except Exception:low,high=1.,3.
                    if m=="threshold":
                        for key,v in [("low",low),("high",high),("epsilon",1.)]:add(key,number(key,value=v,format="%.8g"))
                    else:add("scenarios",textarea("Scenarios JSON (1–12)",value=json.dumps([{"low":low*f,"high":high*f,"epsilon":1.} for f in (1.,.8,1.2)],indent=2)).classes("w-full"))
                    ui.label("Selected sample only; this does not change the main pipeline thresholds.").classes("t-small")
            if m=="consensus":
                add("core",number("Core frequency",value=.75,min=0,max=1,step=.05))
                add("absent",number("Low frequency",value=.25,min=0,max=1,step=.05))
            if m=="differential":
                add("design",select({"independent":"Independent cohorts","paired":"Matched run comparison","adjusted":"Adjusted logistic regression"},value="independent",label="Design"))
                with ui.column().classes("w-full gap-2") as paired_fields:
                    add("prior",text_input("Prior completed run folder (paired only)").classes("w-full"))
                    add("group",select(["",r.control,r.case],value="",label="Paired sample group (blank = all)"))
                with ui.column().classes("w-full gap-2") as adjusted_fields:
                    add("covariates",text_input("Covariates CSV/TSV/XLSX path (adjusted only)").classes("w-full"))
                    add("ids",textarea("Reaction IDs (comma/space separated; adjusted only)",value="").classes("w-full"))
                def show_design(_=None):
                    paired_fields.set_visibility(widgets["design"].value=="paired")
                    adjusted_fields.set_visibility(widgets["design"].value=="adjusted")
                    widgets["confirmed"].value=False
                widgets["design"].on_value_change(show_design)
                add("confirmed",checkbox("I confirm the selected design and biological independence/pairing."))
            if m in {"pathways","metabolites"}:
                add("min_size",number("Minimum member reactions",value=2,min=2,max=500))
                add("max_size",number("Maximum member reactions",value=30 if m=="metabolites" else 10000,min=2,max=20000))
                add("permutations",number("Monte Carlo draws (exact when small)",value=1000,min=100,max=10000))
                add("seed",number("Random seed",value=20261225,min=0,max=2147483647))
                if m=="pathways":
                    add("alpha",number("Enrichment reaction BH cutoff",value=.05,min=.0001,max=1,step=.01))
                    add("effect",number("Enrichment minimum activity difference",value=.25,min=0,max=1,step=.05))
                add("confirmed",checkbox("Biological samples are independent and group labels exchangeable."))
            if m=="tasks":
                add("tasks",TaskBuilder(BUILTIN_TASKS))
                ui.label("These are example tasks, not the complete curated RAVEN task set.").classes("t-small")
            if m in {"fba","fva","knockout"}:
                add("objective",text_input("Objective reaction ID"+(" (optional)" if m=="fva" else ""),value="" if m=="fva" else "MAR03964").classes("w-full"))
                if m!="fva":add("direction",select(["max","min"],value="max",label="Direction"))
                else:add("fraction",number("Retained maximum objective fraction",value=1.,min=0,max=1,step=.05))
            if m=="differential": show_design()
            if m in {"qc","fva","knockout"}:
                add("ids",textarea("Reaction IDs (comma/space separated; optional for QC)",value="").classes("w-full"))
            if m=="knockout":add("genes",textarea("Gene product IDs or unique labels").classes("w-full"))
    mode.on_value_change(lambda _:redraw());redraw()
    async def execute():
        button.disable();mode.disable();form.set_visibility(False);output.clear()
        with output:status=ui.label("Running scientific operation…");progress=Status()
        try:
            config={k:v.value for k,v in widgets.items()}
            path,pack=await progress.execute(process,r,mode.value,config)
            with output:
                meta=json.loads((path/"result.json").read_text(encoding="utf-8"))
                status.set_text("Operation returned. Review outcome below.")
                summary(meta)
                ui.label(str(path)).classes("t-small break-all")
                ui.button("Download scientific results ZIP",icon="download",on_click=lambda:ui.download.file(pack))
                with ui.expansion("Methods / provenance / solver status",value=False).classes("w-full"):
                    ui.label(json.dumps(meta,ensure_ascii=False,indent=2)).style("white-space:pre-wrap;overflow-wrap:anywhere")
                for f in sorted(path.glob("*.tsv")):
                    with ui.expansion(f.name+" · first 50 rows").classes("w-full"):
                        try:mini_table(pd.read_csv(f,sep="\t",dtype=str,keep_default_na=False,nrows=50).to_dict("records"))
                        except pd.errors.EmptyDataError:ui.label("No rows available for this result.")
        except Exception as exc:status.set_text("Operation stopped: "+str(exc));ui.notify(str(exc),type="negative")
        finally:
            with output:progress.diagnostics()
            button.enable();mode.enable();form.set_visibility(True)
    button=ui.button(language("Run scientific operation","Bilimsel işlemi başlat"),icon="play_arrow",on_click=execute)
