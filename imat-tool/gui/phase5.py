"""Environment editor and isolated advanced flux workspace for completed runs."""
from __future__ import annotations
import json
from pathlib import Path
from nicegui import run,ui
from gui.science_widgets import number,select,text_input,textarea,checkbox,Status,summary,guidance,TaskBuilder,JsonOptions,module_selector
from gui.jobs import JOBS
from gui.phase3 import language,mini_table
from phase3_analysis import load_run
from model_source import DEFAULT_MODEL
from phase5_environment import template,exchange_catalog
from phase5_runtime import run_experiment

MODES={"environment":"Environment & objective editor","fba":"Environment-aware FBA","fva":"Environment-aware FVA",
       "pfba":"Parsimonious FBA","loopless":"Loopless FBA (MILP)","sampling":"Flux sampling",
       "compare":"Flux distribution comparison","moma":"MOMA (linear / quadratic)","room":"ROOM",
       "rescue":"Metabolic rescue & candidate screening","gapfill":"Controlled reference gap-filling"}
TR={"environment":"Ortam ve hedef düzenleyicisi","fba":"Ortamlı FBA","fva":"Ortamlı FVA","pfba":"Parsimonious FBA","loopless":"Loopless FBA",
    "sampling":"Akı örnekleme","compare":"Akı dağılımı karşılaştırması","moma":"MOMA (lineer / kuadratik)","room":"ROOM",
    "rescue":"Metabolik kurtarma ve aday taraması","gapfill":"Kontrollü referans gap-filling"}

def split(value):return list(dict.fromkeys(str(value or "").replace(","," ").split()))
def json_object(value,label):
    x=json.loads(value)
    if not isinstance(x,dict):raise ValueError(label+" must be a JSON object.")
    return x
def inventory(r,path,sample,reference,compartments):
    from science_model import load_run_model,draft_bounds
    m=load_run_model(r,path,reference=reference);lb,ub,_=draft_bounds(m,r,sample)
    d=exchange_catalog(m,compartments);idx=m.rxindex
    d=d[d.is_external_exchange].copy()
    d["lower"]=d.reaction_id.map(lambda x:float(lb[idx[x]]));d["upper"]=d.reaction_id.map(lambda x:float(ub[idx[x]]))
    return d.to_dict("records")

def panel(entry):
    if not entry.get("complete") or entry.get("status","complete")!="complete":return
    with ui.expansion(language("Advanced Metabolic Simulation · Phase 5","Gelişmiş Metabolik Simülasyon · Phase 5"),icon="biotech").classes("w-full panel panel-tight"):
        content=ui.column().classes("w-full gap-3")
        async def start():
            opener.disable()
            try:
                r=await run.io_bound(load_run,entry)
                with content:dashboard(r)
                opener.set_visibility(False)
            except Exception as exc:ui.notify(str(exc),type="negative");opener.enable()
        opener=ui.button(language("Open metabolic simulation workspace","Metabolik simülasyon alanını aç"),icon="biotech",on_click=start).props("outline")

def dashboard(r, fixed_mode=None):
    import pandas as pd
    if r.solver.upper()=="MOCK":ui.label("MOCK runs do not support scientific simulation.");return
    ui.label(f"{r.label} · {len(r.matrix)} reactions · {len(r.matrix.columns)} samples").classes("t-small")
    ui.label("Separate scenarios; original model and iMAT results remain unchanged. No tissue objective is assumed.").classes("t-small")
    if not r.model_identity:ui.label("Legacy run: enable explicit reference-only mode. Personalized operations need a recorded model SHA.").classes("t-small")
    info=r.info.get("model") or {}
    model_path=text_input("Verified local SBML path",value=str((info.get("path") if isinstance(info,dict) else None) or DEFAULT_MODEL)).classes("w-full")
    sample=select({"":"Reference template",**{str(x):str(x) for x in r.matrix.columns}},value="",with_input=True,label="Model scope").classes("w-full")
    with ui.expansion(language("Legacy model settings","Eski model ayarları"),value=False).classes("w-full"):
        reference=checkbox("Allow verified reference-only template for legacy run")
    modes=module_selector({k:language(v,TR[k]) for k,v in MODES.items()},default="environment",label="Simulation mode",fixed_mode=fixed_mode)
    if fixed_mode is None: guidance(modes)
    with ui.expansion("Environment / reusable nutrient profile",value=False).classes("w-full"):
        ui.label("Bounds are signed reaction fluxes. Uptake direction is determined by the external metabolite coefficient. No medium is implicitly assumed.").classes("t-small")
        profile_name=text_input("Profile name",value="Original bounds").classes("w-full")
        compartments=text_input("External compartment IDs (comma separated)",value="e").classes("w-full")
        close_other=checkbox("Close uptake for external exchanges not explicitly listed")
        widen=checkbox("Allow explicit widening of existing external exchanges")
        mandatory=checkbox("Allow explicit relaxation of mandatory exchange flux (e.g. glucose / O2 anoxia scenario)")
        with ui.expansion("Advanced signed bounds JSON",value=False).classes("w-full"):
            exchange_json=textarea("Exchange bounds JSON (reaction ID: [lower, upper], null keeps old bound)",value="{}").classes("w-full")
            internal_json=textarea("Additional reaction bounds JSON (tightening only)",value="{}").classes("w-full")
        profile_summary=ui.label("Original bounds; no added constraints").classes("w-full whitespace-normal")
        def show_profile():
            try:profile_summary.set_text(f"{len(json_object(exchange_json.value,'Exchanges'))} exchange overrides; {len(json_object(internal_json.value,'Other bounds'))} reaction overrides")
            except Exception:profile_summary.set_text("Invalid bounds JSON; correct before running")
        exchange_json.on_value_change(lambda _:show_profile());internal_json.on_value_change(lambda _:show_profile())
        def reset_profile():
            profile_name.value="Original bounds";compartments.value="e"
            close_other.value=widen.value=mandatory.value=False
            exchange_json.value=internal_json.value="{}"
        ui.button("Reset to original bounds",on_click=reset_profile).props("outline")
        path=text_input("Load a saved profile.json (local path)").classes("w-full")
        def cfg():
            return {"name":profile_name.value,"external_compartments":split(compartments.value),"close_unlisted_uptake":bool(close_other.value),
                    "allow_exchange_widening":bool(widen.value),"allow_mandatory_override":bool(mandatory.value),
                    "exchange_bounds":json_object(exchange_json.value,"Exchanges"),"reaction_bounds":json_object(internal_json.value,"Other bounds")}
        def load_profile():
            try:
                p=Path(path.value)
                if not p.is_file() or p.stat().st_size>1024*1024:raise ValueError("Choose a local profile JSON <=1 MiB.")
                d=json_object(p.read_text(encoding="utf-8"),"Profile")
                if set(d)-set(template()):raise ValueError("Unknown profile fields.")
                d={**template(),**d}
                profile_name.value=d["name"];compartments.value=", ".join(d["external_compartments"]);close_other.value=d["close_unlisted_uptake"]
                widen.value=d["allow_exchange_widening"];mandatory.value=d["allow_mandatory_override"]
                exchange_json.value=json.dumps(d["exchange_bounds"],indent=2);internal_json.value=json.dumps(d["reaction_bounds"],indent=2)
                ui.notify("Profile loaded; validate by running the experiment.")
            except Exception as exc:ui.notify(str(exc),type="negative")
        ui.button("Load saved profile",on_click=load_profile).props("outline")
        catalog={}
        picker=select({},label="Search verified external exchange",with_input=True).classes("w-full")
        description=ui.label("Load exchange inventory first.").classes("t-small")
        lower=number("Signed lower bound (blank = existing)",value=None)
        upper=number("Signed upper bound (blank = existing)",value=None)
        capacity=number("Uptake capacity (positive magnitude)",value=None,min=0)
        def selected():
            item=catalog.get(picker.value)
            if item:
                lower.value=item["lower"];upper.value=item["upper"]
                description.set_text(f'{item["metabolite_name"]} · {item["compartment"]} · uptake {item["uptake_direction"]}; base [{item["lower"]}, {item["upper"]}]')
        picker.on_value_change(lambda _:selected())
        async def fetch():
            load_button.disable()
            try:
                rows=await run.io_bound(inventory,r,model_path.value,sample.value,bool(reference.value),split(compartments.value))
                catalog.clear();catalog.update({x["reaction_id"]:x for x in rows})
                picker.set_options({x["reaction_id"]:f'{x["reaction_id"]} — {x["metabolite_name"]} ({x["uptake_direction"]})' for x in rows},value=None)
                description.set_text(f"{len(rows)} verified external exchange reactions. Search glucose or O2 to choose uptake limits.")
            except Exception as exc:ui.notify(str(exc),type="negative")
            finally:load_button.enable()
        load_button=ui.button("Load exchange inventory",on_click=fetch,icon="search").props("outline")
        def edit(use_capacity=False):
            try:
                item=catalog.get(picker.value)
                if not item:raise ValueError("Select a verified exchange reaction.")
                a,b=lower.value,upper.value
                if use_capacity:
                    v=float(capacity.value)
                    if v<0:raise ValueError("Use a nonnegative uptake cap.")
                    a,b=item["lower"],item["upper"]
                    if item["uptake_direction"]=="negative":
                        a=-v
                        if a>b and mandatory.value:b=a
                    else:
                        b=v
                        if b<a and mandatory.value:a=b
                    if a>b:raise ValueError("Conflicts with mandatory bounds; adjust cap or explicitly authorize override.")
                d=json_object(exchange_json.value,"Exchanges");d[item["reaction_id"]]=[a,b]
                exchange_json.value=json.dumps(d,indent=2);ui.notify("Exchange profile edited; changes apply to this scenario only.")
            except Exception as exc:ui.notify(str(exc),type="negative")
        with ui.row().classes("flex-wrap"):
            ui.button("Set signed exchange bounds",on_click=lambda:edit()).props("outline")
            ui.button("Set uptake cap",on_click=lambda:edit(True)).props("outline")
    with ui.expansion("Objective and perturbation",value=True).classes("w-full"):
        ui.label("Enter explicit reaction weights, e.g. a verified user-defined ATP/demand/exchange reaction. No default biomass objective.").classes("t-small")
        with ui.expansion("Advanced objective weights JSON",value=False).classes("w-full"):
            obj=textarea("Objective JSON (reaction ID: coefficient); blank {} = feasibility only",value="{}").classes("w-full")
        objective_summary=ui.label("No objective selected (environment feasibility only)").classes("w-full whitespace-normal break-words")
        def show_objective():
            try:
                d=json_object(obj.value,"Objective")
                objective_summary.set_text("Objective weights: "+", ".join(f"{k}: {v}" for k,v in d.items()) if d else "No objective selected (environment feasibility only)")
            except Exception:objective_summary.set_text("Invalid objective JSON; correct before running")
        obj.on_value_change(lambda _:show_objective())
        objective_id=text_input("Objective reaction ID (e.g. MAR03964)",value="")
        coefficient=number("Objective coefficient",value=1.)
        def add_objective():
            try:
                rid=objective_id.value.strip()
                if not rid or float(coefficient.value)==0:raise ValueError("Enter reaction ID and nonzero coefficient.")
                d=json_object(obj.value,"Objective");d[rid]=float(coefficient.value);obj.value=json.dumps(d,indent=2)
            except Exception as exc:ui.notify(str(exc),type="negative")
        with ui.row().classes("w-full flex-wrap"):
            ui.button("Add objective reaction",on_click=add_objective).props("outline")
            ui.button("Clear objective",on_click=lambda:setattr(obj,"value","{}")).props("outline")
            ui.button("Use ATP hydrolysis example",on_click=lambda:setattr(obj,"value",'{"MAR03964": 1}')).props("outline")
        direction=select(["max","min"],value="max",label="Objective direction")
        with ui.expansion(language("Gene / reaction perturbation","Gen / reaksiyon pertürbasyonu"),
                          value=fixed_mode in {"moma","room","compare","rescue","gapfill"}).classes("w-full"):
            genes=textarea("Optional gene KO IDs / unique labels").classes("w-full")
            reactions=textarea("Optional reaction KO IDs").classes("w-full")
    form=ui.column().classes("w-full gap-2");out=ui.column().classes("w-full gap-2");fields={}
    solvers=["GLPK","SCIP","HIGHS","CBC","GUROBI","CPLEX"]
    def add(k,w):fields[k]=w;return w
    def redraw():
        form.clear();fields.clear();m=modes.value
        with form:
            with ui.expansion(language("Solver & computational limits","Çözücü ve hesaplama sınırları"),value=False).classes("w-full"):
                add("seconds",number("LP time per call (s)",value=30,min=1,max=300,step=1))
                add("wall_seconds",number("Hard experiment wall-clock limit (s)",value=1800,min=30,max=7200,step=1))
                if m in {"loopless","room","gapfill","moma","sampling"}:
                    add("solver",select(solvers,value=r.solver.upper() if r.solver.upper() in solvers else "GLPK",label="Installed native / COBRA solver"))
                    add("solver_threads",number("Solver threads requested",value=1,min=1,max=min(32,__import__("os").cpu_count() or 1),step=1))
                    add("solver_seconds",number("MILP limit where supported (s)",value=300,min=1,max=7200))
            if m in {"fva","pfba","sampling"}:add("fraction",number("Retained primary objective fraction",value=1.,min=0,max=1,step=.05))
            if m=="fva":add("ids",textarea("Target reaction IDs (1–500)").classes("w-full"))
            if m=="loopless":
                add("potential_bound",number("Artificial potential bound",value=1000,min=1,max=100000))
                add("potential_epsilon",number("Potential separation",value=.01,min=.0001,max=1))
                ui.label("Sparse MILP with a finite artificial chemical-potential certificate; not physical thermodynamics.").classes("t-small")
            if m=="sampling":
                add("sampling_method",select({"sparse":"Sparse exploratory warm-up-span","achr":"COBRApy ACHR (≤1500 active reactions)"},value="sparse",label="Method"))
                for key,val,mi,ma in (("count",50,10,500),("warmup",24,4,128),("burn",100,0,2000),("thin",5,1,1000),("seed",20261225,0,2147483647)):
                    add(key,number(key,value=val,min=mi,max=ma,step=1))
                ui.label("Warmup-span sampling is not full-space uniform sampling. ACHR uses a dense-memory guard.").classes("t-small")
            if m=="compare":
                add("comparison_profile",textarea("Second profile JSON (KO applied only to second case)",value=json.dumps(template(),indent=2)).classes("w-full"))
                add("comparison_method",select({"pfba":"Compare two pFBA flux vectors","sampling":"Compare exploratory sampled distributions"},value="pfba",label="Comparison method"))
                add("fraction",number("Objective retention (sampling only)",value=1.,min=0,max=1,step=.05))
                for key,val,mi,ma in (("count",50,10,500),("warmup",24,4,128),("burn",100,0,2000),("thin",5,1,1000),("seed",20261225,0,2147483647)):
                    add(key,number(key+" (sampling only)",value=val,min=mi,max=ma,step=1))

            if m=="moma":add("moma_method",select({"linear":"Linear MOMA (L1, LP)","quadratic":"Quadratic MOMA (CPLEX/GUROBI)"},value="linear",label="Method"))
            if m=="room":
                add("room_delta",number("Relative tolerance",value=.03,min=0,max=1,step=.01))
                add("room_epsilon",number("Absolute tolerance",value=.001,min=.00000001,max=1000))
            if m in {"rescue","gapfill"}:
                add("target",number("Required functional objective target (explicit)",value=None))
                add("candidate_limit",number("Ranked reference candidate list size",value=100,min=1,max=500))
                add("candidates",textarea("Reference reaction IDs (rescue: ≤20 screens; gap-filling: 1–500 explicit candidates)",value="").classes("w-full"))
                if m=="rescue":
                    add("rescue_profiles",textarea("Nutrient rescue profiles JSON (list, max 12)",value="[]").classes("w-full"))
                    add("tasks",textarea("Optional metabolic task definitions JSON (list, max 20; Phase 4 task format)",value="[]").classes("w-full"))
                else:
                    add("penalties",textarea("Optional candidate penalties JSON (reaction: positive cost)",value="{}").classes("w-full"))
                    add("confirm_gapfill",checkbox("I authorize testing explicit inactive reference reactions; original model is not edited"))
                    add("export_rescued",checkbox("Export a separate verified rescued SBML copy (requires recorded model SHA)"))
                ui.label("KO reactions and deliberately closed profile reactions are excluded. Ranking is structural, not a causal interpretation.").classes("t-small")
    modes.on_value_change(lambda _:redraw());redraw()
    async def execute():
        launch.disable();out.clear()
        with out:status=ui.label("Running isolated Phase 5 experiment…");progress=Status()
        try:
            req={k:v.value for k,v in fields.items()};req.update(mode=modes.value,model_path=model_path.value,sample=sample.value,reference=bool(reference.value),
                profile=cfg(),objective=json_object(obj.value,"Objective"),direction=direction.value,genes=split(genes.value),reactions=split(reactions.value))
            for k in ("candidates","ids"):
                if k in req:req[k]=split(req[k])
            for k in ("comparison_profile","rescue_profiles","penalties","tasks"):
                if k in req:req[k]=json.loads(req[k])
            path,pack=await progress.execute(run_experiment,r,req,JOBS)
            meta=json.loads((path/"result.json").read_text(encoding="utf-8"))
            with out:
                status.set_text("Experiment "+str(meta.get("worker_status","unknown"))+" · "+str(meta.get("state","")))
                summary(meta);summary(meta.get("result",{}))
                ui.label(str(path)).classes("t-small break-all")
                ui.button("Download experiment ZIP",icon="download",on_click=lambda:ui.download.file(pack))
                with ui.expansion("Status, methods and provenance",value=False).classes("w-full"):
                    ui.label(json.dumps(meta,ensure_ascii=False,indent=2)).style("white-space:pre-wrap;overflow-wrap:anywhere")
                for f in sorted(path.glob("*.tsv")):
                    with ui.expansion(f.name+" · up to 25 rows and 12 columns").classes("w-full"):
                        columns=list(pd.read_csv(f,sep="\t",nrows=0).columns)[:12]
                        mini_table(pd.read_csv(f,sep="\t",usecols=columns,nrows=25,dtype=str,keep_default_na=False).to_dict("records"))
        except Exception as exc:status.set_text("Stopped: "+str(exc));ui.notify(str(exc),type="negative")
        finally:
            with out:progress.diagnostics()
            launch.enable()
    launch=ui.button(language("Run metabolic simulation","Metabolik simülasyonu çalıştır"),icon="play_arrow",on_click=execute)
