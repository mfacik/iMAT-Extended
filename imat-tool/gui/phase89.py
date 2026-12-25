"""Scientific benchmarking workspace and release/dependency diagnostics."""
from __future__ import annotations
import json,sys,zipfile
from pathlib import Path
from nicegui import run,ui
from gui.science_widgets import number,select,text_input,textarea,checkbox,Status,summary,guidance,TaskBuilder,JsonOptions,module_selector
import pandas as pd
from gui.jobs import JOBS
from gui.phase3 import language,mini_table
from phase3_analysis import load_run
from science_runtime import operation,folder
from model_source import DEFAULT_MODEL
from phase5_environment import template
from phase8_benchmark import benchmark,process,SOLVERS
from phase9_release import inventory,check_release,verify_archive,VERSION
MODES={"solver_benchmark":"Solver benchmark dashboard","gimme":"GIMME-inspired objective-retaining LP","reconstruction_comparison":"Imported reconstruction comparison","model_qc":"Model quality checks","essentiality":"Experimental gene essentiality","task_validation":"Versioned metabolic task / phenotype validation","memote":"External MEMOTE validation"}
OPTIONS={
    "solver_benchmark":{"scope":"recorded","solvers":["GLPK","SCIP","HIGHS","CBC","GUROBI","CPLEX"],"seconds":300,"repeats":1},
    "gimme":{"objective":{},"threshold":0,"fraction":.9,"seconds":30,"profile":template()},
    "reconstruction_comparison":{"objective":{},"input_path":"","seconds":30,"profile":template()},
    "model_qc":{"seconds":30,"profile":template()},
    "essentiality":{"input_path":"","objective_reaction":"","remaining_fraction":.1,"seconds":30,"profile":template()},
    "task_validation":{"input_path":"","seconds":30,"profile":template()},
    "memote":{"memote_executable":"","confirm_memote":False,"memote_seconds":600,"seconds":30,"profile":template()},
}
def package(path):
    z=path/"validation_results.zip"
    with zipfile.ZipFile(z,"w",zipfile.ZIP_DEFLATED) as f:
        for p in sorted(path.rglob("*")):
            if p.is_file() and p!=z and p.name not in {"request.json","operation_error.json"} and p.suffix in (".json",".tsv",".xml",".html",".npz"):
                f.write(p,p.relative_to(path))
    return z
def perform(r,req,progress):
    with operation(JOBS):
        mode=req["mode"];out=folder(r,"phase_eight_"+mode);req={**req,"run_path":str(r.root)}
        if mode=="solver_benchmark":benchmark(req,out,progress)
        else:
            request=out/"request.json";request.write_text(json.dumps(req,indent=2),encoding="utf-8")
            # MEMOTE has its own lower timeout; give its controlling worker enough time for export and cleanup.
            wall=max(30,min(7200,int(req.get("wall_seconds",1800))))
            if mode=="memote":wall=max(wall,int(req.get("memote_seconds",600))+int(req.get("seconds",30))+90)
            s=process([sys.executable,str(Path(__file__).resolve().parents[1]/"phase8_worker.py"),"--request",str(request),"--output",str(out)],out/"worker.log",wall)
            (out/"execution_status.json").write_text(json.dumps(s,indent=2),encoding="utf-8")
        return out,package(out)
def show_table(path):
    try:
        d=pd.read_csv(path,sep="\t",nrows=50,dtype=str,keep_default_na=False)
        mini_table(d.iloc[:,:16].to_dict("records"))
    except pd.errors.EmptyDataError:ui.label("No data.")
def dashboard(r, fixed_mode=None):
    if r.solver.upper()=="MOCK":ui.label("MOCK analyses cannot be scientifically validated.");return
    info=r.info.get("model") or {}
    model=text_input("Verified local SBML path",value=str((info.get("path") if isinstance(info,dict) else None) or DEFAULT_MODEL)).classes("w-full")
    sample=select({"":"Reference template",**{str(s):str(s) for s in r.matrix.columns}},value="",label="Recorded sample / model scope",with_input=True).classes("w-full")
    with ui.expansion(language("Legacy model settings","Eski model ayarları"),value=False).classes("w-full"):
        reference=checkbox("Allow verified reference-only model for legacy run")
    mode=module_selector(MODES,default="solver_benchmark",label="Validation mode",fixed_mode=fixed_mode)
    if fixed_mode is None: guidance(mode)
    config=JsonOptions("Options",json.dumps(OPTIONS[mode.value],indent=2))
    mode.on_value_change(lambda _:setattr(config,"value",json.dumps(OPTIONS[mode.value],indent=2)))
    if mode.value=="solver_benchmark":
        ui.label("First smoke test: Scope = toy, Repeats = 1; select only installed solvers. Recorded scope requires a real recorded sample, not Reference template.").classes("t-small whitespace-normal")
    elif mode.value=="reconstruction_comparison":
        ui.label("External masks require exact reaction IDs and declared sample/model SHA.").classes("t-small")
    with ui.expansion(language("Advanced computational settings","İleri hesaplama ayarları"),value=False).classes("w-full"):
        wall=number("Other validation worker hard wall time (s)",value=1800,min=30,max=7200)
    out=ui.column().classes("w-full")
    async def go():
        start.disable();out.clear()
        with out:status=ui.label("Preparing validation…");meter=Status()
        def progress(trial,done,total):meter.tracker.progress(trial,done,total)
        try:
            d=json.loads(config.value)
            if not isinstance(d,dict):raise ValueError("Options must be an object.")
            d.update(mode=mode.value,model_path=model.value,sample=sample.value,reference=bool(reference.value),wall_seconds=int(wall.value))
            p,z=await meter.execute(perform,r,d,progress)
            with out:
                runtime=p/"execution_status.json";state=json.loads(runtime.read_text()).get("worker_status") if runtime.is_file() else "benchmark trials finished"
                status.set_text(str(state));ui.label(str(p)).classes("t-small break-all")
                ui.button("Download validation results ZIP",icon="download",on_click=lambda:ui.download.file(z))
                if (p/"result.json").is_file():
                    meta=json.loads((p/"result.json").read_text(encoding="utf-8"));summary(meta);summary(meta.get("result",{}))
                    with ui.expansion("Technical methods / provenance"):ui.label(json.dumps(meta,indent=2)).style("white-space:pre-wrap;overflow-wrap:anywhere")
                for f in sorted(p.glob("*.tsv")):
                    with ui.expansion(f.name,value=f.name=="solver_benchmark.tsv").classes("w-full"):show_table(f)
                if (p/"solver_benchmark.tsv").is_file():
                    df=pd.read_csv(p/"solver_benchmark.tsv",sep="\t");good=df[df.status.eq("optimal")]
                    if len(good):
                        ui.echart({"tooltip":{"trigger":"axis"},"xAxis":{"type":"category","data":good.trial.tolist()},"yAxis":{"type":"value","name":"Wall seconds"},"series":[{"type":"bar","data":good.wall_seconds.tolist()}]}).classes("w-full h-72")
                if (p/"memote_report.html").is_file():ui.button("Download original MEMOTE report",on_click=lambda:ui.download.file(p/"memote_report.html"))
        except Exception as exc:status.set_text(str(exc));ui.notify(str(exc),type="negative")
        finally:
            with out:meter.diagnostics()
            start.enable()
    start=ui.button("Run scientific validation",icon="play_arrow",on_click=go)
def panel(entry):
    if not entry.get("complete") or entry.get("status","complete")!="complete":return
    with ui.expansion(language("Scientific Benchmarking & Validation · Phase 8","Bilimsel Karşılaştırma ve Doğrulama · Faz 8"),icon="science").classes("w-full panel panel-tight"):
        body=ui.column().classes("w-full")
        async def build():
            body.clear()
            try:
                r=await run.io_bound(load_run,entry)
                with body:dashboard(r)
            except Exception as exc:ui.notify(str(exc),type="negative")
        ui.button("Open validation workspace",on_click=build).props("outline")
def release_panel():
    with ui.expansion(language("Distribution, updates & system diagnostics","Dağıtım, güncelleme ve sistem tanılama"),icon="settings").classes("w-full"):
        ui.label(f"iMAT-Extended {VERSION} · local release candidate").classes("t-small")
        body=ui.column().classes("w-full")
        async def inspect():
            body.clear()
            try:
                d=await run.io_bound(inventory)
                with body:
                    ui.label(f"Python {d['python']} · {d['platform']} · model SHA verified: {d['model_verified']}")
                    mini_table(d["dependencies"]);mini_table(d["solvers"]);mini_table(d["optional"])
                    ui.label(d["note"])
            except Exception as exc:ui.notify(str(exc),type="negative")
        ui.button("Inspect installed dependencies",on_click=inspect)
        ui.label("Solver compatibility and explicit optional installation are still available in the main Solver step. Package presence is not readiness.").classes("t-small")
        status=ui.label("")
        async def updates():
            try:
                d=await run.io_bound(check_release);status.set_text(json.dumps(d,ensure_ascii=False))
            except Exception as exc:status.set_text("Release check unavailable: "+str(exc))
        ui.button("Check GitHub releases (metadata only)",on_click=updates).props("outline")
        ui.link("Official fork releases","https://github.com/mfacik/iMAT-Extended/releases",new_tab=True)
        p=text_input("Local update ZIP path").classes("w-full");h=text_input("Trusted expected SHA-256").classes("w-full")
        async def verify():
            try:d=await run.io_bound(verify_archive,p.value,h.value);status.set_text(json.dumps(d))
            except Exception as exc:status.set_text(str(exc))
        ui.button("Verify local update archive",on_click=verify)
