"""Shared readable scientific forms and live status (NiceGUI)."""
from __future__ import annotations
import copy,json,math
from nicegui import ui,run
from science_progress import Tracker,tracked
HELP={
 "one ID per line":"Enter exact identifiers, one per line. Empty means no selection unless the method requires a list.",
 "Maximum distinct":"Upper bound on distinct indicator assignments; finding fewer can be a valid outcome.",
 "Minimum positive":"Positive flux or demand requirement in the model's units; not a measured metabolite abundance.",
 "Input path":"Use the local prepared evidence file matching this module's displayed columns; not the original raw instrument file.",

 "SBML":"Use the exact verified Human-GEM source recorded by the original analysis; never a different draft.",
 "Sample":"Reference template keeps original bounds. A sample closes its inactive recorded reactions; that draft may be infeasible.",
 "Model scope":"Reference template is the safest first check. Choose a verified sample for personalized bounds.",
 "legacy":"Only for older runs with no recorded model SHA. Leave unchecked for verified runs.",
 "Solver limit":"Per solve budget in seconds; does not promise an optimum. Start at 300–600.",
 "MILP limit":"Per solve budget in seconds; native solver and hard wall limit still apply.",
 "LP time":"Seconds per LP call, including numerical recovery. Start at 30–60; no automatic bound changes.",
 "Hard":"Overall wall-clock limit, including loading and all solves. Start at 1800; larger experiments may need more time.",
 "thread":"Requested solver threads. Start at 1; 2–5 for a single local experiment if hardware allows. BLAS remains limited.",
 "Objective":"Explicit model reaction and sign. No universal biomass objective is assumed. MAR03964 is an illustrative ATP hydrolysis target.",
 "Reaction IDs":"Verified Human-GEM IDs separated by spaces or commas; QC optional, FVA requires targets. Start with MAR09034, MAR09048, MAR04394, MAR03964.",
 "Target reaction":"Start with four verified reactions; each FVA reaction requires minimum and maximum solves.",
 "Gene":"Gene product IDs or unique labels; OR isoenzymes may compensate for a single-gene knockout.",
 "Core frequency":"Fraction of cohort/donor activity required to call a reaction core; start at 0.75. Not a feasible metabolic reconstruction.",
 "Low frequency":"Low activity frequency threshold; start at 0.25, strictly below the core threshold.",
 "fraction":"Retained fraction of proven primary optimum; choose 0.9 for exploratory FVA, 1 for full retention.",
 "threshold":"Explicit threshold in input expression or rank units; baseline values must match the actual recorded run.",
 "epsilon":"Positive minimum active flux used by iMAT; retain original 1 for baseline replay.",
 "exchangeable":"Only confirm independent samples and exchangeable labels if justified by design. Batch/paired designs may require different permutations.",
 "confirm":"Review the design assumption before checking. This is not a software acknowledgement.",
 "Minimum member":"Minimum count of eligible member reactions, usually 2.",
 "Maximum member":"Upper count of member reactions; reporter metabolite degree cap reduces ubiquitous cofactors.",
 "Monte Carlo":"Requested draws; exact enumeration is used for small label spaces. Start at 1000.",
 "Random seed":"Repeatable randomness; keep 20261225 for example runs.",
 "Enrichment":"BH cutoff and effect threshold apply to exploratory overrepresentation; no selected reactions is a valid result.",
 "Covariates":"Numeric covariates table with exact sample IDs. Use only for prespecified adjusted analyses.",
 "Prior completed":"Used for paired comparisons only; must match model, sample identities and groups.",
 "Potential":"Artificial finite potential parameters; not measured thermodynamics. Retain defaults 1000 and 0.01.",
 "Uptake":"Positive magnitude; exchange direction is determined from the verified stoichiometry.",
 "Signed":"Use signed bounds; blank retains original. Never widen or relax mandatory bounds implicitly.",
 "External compartment":"Human-GEM external compartment e; check actual model if custom model.",
 "Close uptake":"Explicitly closes uptake of unlisted exchanges; leave off for original bounds.",
 "widen":"Leave unchecked unless deliberately testing a documented wider environment.",
 "mandatory":"Leave unchecked except explicit scenario with mandatory exchange relaxation; changes are reported.",
 "Profile name":"Name the independent scenario; original run and model remain unchanged.",
 "Direction":"Choose max/min based on explicit scientific question. Use max for initial objective retention.",
 "Sampling":"Sparse warmup-span is exploratory and not uniform full space. ACHR limited to small active models.",
 "count":"Sample count; start with 50. Samples are model draws, not biological replicates.",
 "warmup":"Number of exploratory warmup LPs; start 24, or smaller for a smoke check.",
 "burn":"Initial iterations discarded; start 100. Not evidence of convergence.",
 "thin":"Keep every nth step; start 5.",
 "seed":"Fixed random seed for reproducibility.",
 "candidate":"Explicit reference candidates; do not add reactions solely to force a desired result.",
 "target":"Required function target must be scientifically specified; first establish baseline and perturbation feasibility.",
 "Room":"Relative and absolute thresholds define flux changes; use defaults for first run.",
 "Local":"Select a local data file matching the documented columns; no automatic upload.",
 "Input path":"Select a local evidence file with the required schema.",
 "weights":"Positive weights for 2–4 gene-mapped evidence layers; equal weights are a neutral starting point.",
 "min layers":"Require at least two observed independent layer types for rank fusion; missing evidence is not zero.",
 "evidence sample":"Exact sample ID in the evidence table.",
 "Options":"Edit typed options below. Advanced JSON is optional; confirm all assumptions before running.",
 "Workflow":"Review each job and input; resume requires matching recorded identities and result hashes.",
 "grid":"Optional explicit parameter grid; each combination is a separate experiment.",
 "Unique job":"Use a distinct job identifier for each workflow experiment.",
 "scope":"Toy scope for solver smoke test; recorded scope captures the verified sample's original MILP.",
 "repeats":"1–3 repeats; first run one trial per installed solver.",
 "solvers":"Select installed and licensed solvers only. No automatic substitution.",
 "memory":"Start with conservative settings; measured solver usage may exceed estimates."
}
def help_for(label):
    text=str(label or "")
    if text.casefold() in {"low","high"}:
        return "Expression cutoff in recorded input units (or rank units for rank fusion); low must be less than high."
    for key,value in HELP.items():
        if key.casefold() in text.casefold():return value
    return "Use the documented parameter for this operation. Begin with the displayed default; review the result status and methods."
def heading(label):
    if not label:return
    with ui.row().classes("w-full items-start gap-2 no-wrap"):
        ui.label(str(label)).classes("text-sm font-medium whitespace-normal break-words flex-1 min-w-0")
        ui.icon("help_outline").classes("text-slate-500 shrink-0").tooltip(help_for(label))
def _field(factory,label,*args,**kwargs):
    with ui.column().classes("w-full min-w-0 gap-1"):
        heading(label)
        w=factory(*args,label=None,**kwargs).classes("w-full min-w-0")
        # External label is not clipped by Quasar input width.
        if label:w.props('aria-label="'+str(label).replace('"',"'")+'"')
        return w
def number(label=None,**kwargs):return _field(ui.number,label,**kwargs)
def text_input(label=None,**kwargs):return _field(ui.input,label,**kwargs)
def textarea(label=None,**kwargs):return _field(ui.textarea,label,**kwargs)
def select(options,*,label=None,**kwargs):return _field(ui.select,label,options,**kwargs)
def module_selector(options, *, default, label, fixed_mode=None):
    """A fixed-mode workspace already displays its method name in navigation.
    Retain an actual select value for all existing dispatch callbacks."""
    if fixed_mode is None:
        return select(options, value=default, label=label).classes("w-full")
    if fixed_mode not in options:
        raise ValueError("Unsupported module: " + str(fixed_mode))
    widget = ui.select({fixed_mode: options[fixed_mode]}, value=fixed_mode)
    widget.set_visibility(False)
    return widget

def checkbox(text,**kwargs):
    with ui.column().classes("w-full min-w-0 gap-1"):
        w=ui.checkbox(text,**kwargs).classes("w-full")
        ui.label(help_for(text)).classes("text-xs whitespace-normal text-slate-500")
        return w
MODE_HELP={
"qc":"Checks annotation balance, structural gaps and numerical steady-state feasibility. Optional reaction IDs add FVA; a numerical error is not proven infeasibility.",
"tasks":"Use predefined tasks or add requirements in the table. PASS means mathematically feasible under this model's bounds, not experimental proof.",
"alternatives":"Locks the original optimal objective and finds distinct indicator assignments. Requires verified optimum, may be slow.",
"consensus":"Compare descriptive cohort-level binary activity; core frequency 0.75, low 0.25 are useful initial thresholds.",
"differential":"Independent cohorts, paired runs or prespecified adjusted regression. Raw and adjusted significance are different; no significance is valid.",
"pathways":"Sample-label permutations test group differences in mean binary pathway activity. Only confirm exchangeability if justified.",
"metabolites":"Reporter neighbourhood or imported metabolite evidence (depending on panel). Does not infer measured concentrations.",
"threshold":"One new original iMAT solution using explicit cutoffs. Baseline results remain unchanged.",
"sensitivity":"Runs separate iMAT experiments; each scenario uses a distinct parameter set.",
"sbml":"Exports a separate bound-restricted sample model only if feasible; infeasible drafts are not exported.",
"fba":"Begin on Reference template, explicit objective and original bounds; verify before personalized simulations.",
"fva":"Calculate signed min/max flux under same bounds; start with 4 reactions and 90% retained objective.",
"knockout":"Apply gene/reaction closure to a separate draft. Reference objective must be verified.",
"environment":"Use empty bounds and objective for baseline feasibility. Add signed exchange caps only for a declared scenario.",
"pfba":"Primary optimum plus smallest total absolute flux; keep fraction 1 initially.",
"loopless":"Computationally costly finite artificial-potential MILP, not thermodynamic validation.",
"sampling":"Start with Sparse exploratory sampling; not uniform whole-space inference.",
"compare":"Compare original and explicitly changed profile under same objective; pFBA comparison is a useful first check.",
"moma":"Reference and perturbed flux distance; linear MOMA is the initial smoke test.",
"room":"Count significant flux changes under tolerance rules; MILP with proven solution required.",
"rescue":"Investigate loss of a defined function. Establish baseline, knockout and target first.",
"gapfill":"Explicit inactive reference candidates only; no silent additions or original model editing.",
"gpr":"Use gene_id,value for one sample; choose 1–100 known reaction IDs. Strict missing policy is safest.",
"fusion":"Long table sample_id,gene_id,layer,value; use equal positive weights and two layers initially.",
"fusion_imat":"Experimental rank-score reconstruction, not calibrated transcriptomic iMAT; choose a single evidence sample.",
"tissue":"Match all sample IDs and donor IDs. Core frequency describes activity, not a physiological tissue model.",
"tissue_tasks":"Select verified sample drafts and task definitions; only established feasible models support interpretation.",
"tissue_knockout":"Requires explicit gene IDs, objective and sample drafts. No clinical essentiality inference.",
"pseudobulk":"Raw nonnegative integer counts in H5AD; aggregate by donor and cell type; cells are not independent subjects.",
"solver_benchmark":"Start with toy scope and one repeat. Only explicitly selected installed solvers are attempted.",
"gimme":"GIMME-inspired LP; explicit positive objective and threshold, not canonical GIMME.",
"reconstruction_comparison":"Requires complete versioned masks from external methods for identical sample and model SHA.",
"model_qc":"Structural and steady-state checks; not full MEMOTE.",
"essentiality":"Requires independent versioned truth labels; unknown solver outcomes stay unknown.",
"task_validation":"Requires independent expected outcomes and versioned task suite.",
"memote":"Select a trusted local executable and authorize it. Report actual external output, not an invented score."
}
def guidance(mode):
    label=ui.label(MODE_HELP.get(mode.value,"Review the selected module and source data.")).classes("w-full whitespace-normal text-sm bg-slate-100 text-slate-800 rounded p-2")
    mode.on_value_change(lambda _:label.set_text(MODE_HELP.get(mode.value,"Review module inputs and methods.")))
    return label

class Status:
    def __init__(self):
        self.tracker=Tracker()
        self.label=ui.label("Preparing…").classes("text-sm font-medium w-full")
        self.bar=ui.linear_progress(value=0).props("indeterminate").classes("w-full")
        self.log=ui.textarea(value="",placeholder="Operation log").props("readonly autogrow=false").classes("w-full font-mono text-xs").style("max-height: 240px; overflow:auto")
        self.log.props('rows=7')
        self.timer=ui.timer(.75,self.refresh)
    def refresh(self):
        snap=self.tracker.snapshot()
        total=snap["total"];done=snap["done"]
        self.label.set_text(("Stopped" if self.tracker.failed else "Operation returned" if self.tracker.finished else "Running")+f" · Elapsed {snap['elapsed']} s"+(f" · {done}/{total} completed" if total else " · Solver/stage progress (percentage unavailable)"))
        if total:
            self.bar.props(remove="indeterminate");self.bar.set_value(min(1,max(0,done/total)))
        self.log.value="\n".join(snap["events"][-90:])
    async def execute(self,fn,*args):
        try:return await run.io_bound(tracked,self.tracker,fn,*args)
        finally:
            self.timer.deactivate();self.refresh();self.bar.props(remove="indeterminate")
            # Preserve final measured counts, including partial work; no fabricated 100%.
    def diagnostics(self):
        self.timer.deactivate();self.bar.props(remove="indeterminate")
        if self.tracker.path:
            async def export():
                p=await run.io_bound(self.tracker.diagnostics)
                if p:ui.download.file(p)
            ui.button("Download local diagnostic ZIP (review before sharing)",icon="bug_report",on_click=export).props("outline")
def summary(meta):
    if not isinstance(meta,dict):return
    keys=("worker_status","status","state","feasibility","value","objective","core_frequency","low_frequency","method","features_tested","draws","indicator_assignments","distinct_activity_masks","completed","stop_reason","engine","tasks","tested","requested","reference_status","reference_value","knockout_status","knockout_value","mass_imbalanced","mass_unknown","structural_dead_ends","error")
    with ui.column().classes("w-full gap-1"):
        for k in keys:
            if k in meta:ui.label(f"{k.replace('_',' ').capitalize()}: {meta[k]}").classes("w-full whitespace-normal text-sm")
        if isinstance(meta.get("targeted_flux_range"),dict):
            t=meta["targeted_flux_range"];ui.label("Targeted FVA: "+str(t.get("status",f"{t.get('tested',0)} reactions tested"))+(" — "+str(t.get("reason",t.get("error",""))) if t.get("reason") or t.get("error") else "")).classes("text-sm whitespace-normal")
        if meta.get("caution"):ui.label(str(meta["caution"])).classes("text-sm whitespace-normal")
        if meta.get("interpretation"):ui.label(str(meta["interpretation"])).classes("text-sm whitespace-normal")
        for name,count in meta.get("task_status_counts",{}).items():
            ui.label(f"{name}: {count} tasks").classes("text-sm whitespace-normal")
        for category,count in meta.get("category_counts",{}).items():
            ui.label(f"{category.replace('_',' ').capitalize()}: {count} reactions").classes("text-sm whitespace-normal")
        for name,counts in meta.get("statistical_summary",{}).items():
            ui.label(f"{name}: {counts['features']} features; BH ≤ 0.05: {counts['BH_le_0.05']}; undefined: {counts['undefined_BH']}.").classes("text-sm whitespace-normal")
        if isinstance(meta.get("overrepresentation"),dict):
            x=meta["overrepresentation"];ui.label(f"BH-selected reactions: case {x.get('selected_case',0)} / control {x.get('selected_control',0)}. Zero is a valid result.").classes("text-sm")
        if meta.get("worker_status") not in (None,"completed") or meta.get("status") not in (None,"optimal","completed","finished") or meta.get("feasibility") not in (None,"optimal"):
            ui.label("Review status and diagnostic log before interpreting this result. A worker returning is not proof of feasibility or optimality.").classes("text-orange-700 text-sm")

class JsonOptions:
    """Typed top-level options; JSON remains available for advanced configurations."""
    def __init__(self,label,value):
        heading(label);self.form=ui.column().classes("w-full gap-2")
        with ui.expansion("Advanced JSON — paste / edit and apply",value=False).classes("w-full"):
            self.raw=textarea("Advanced options JSON",value=value)
            ui.button("Apply JSON to form",on_click=self.apply).props("outline")
        self.rebuild(json.loads(value))
    @property
    def value(self):return self.raw.value
    @value.setter
    def value(self,text):
        self.raw.value=text;self.rebuild(json.loads(text))
    def apply(self):
        try:self.rebuild(json.loads(self.raw.value))
        except Exception as exc:ui.notify(str(exc),type="negative")
    def rebuild(self,data):
        if not isinstance(data,dict):raise ValueError("Options must be a JSON object.")
        self.form.clear();self.fields={}
        with self.form:
            for k,v in data.items():
                label=k.replace("_"," ").capitalize()
                kind="original"
                if k=="scope" and v in ("toy","recorded"):
                    w=select({"toy":"Toy — small solver check","recorded":"Recorded — replay original MILP"},label=label,value=v)
                elif k=="solvers" and isinstance(v,list) and all(isinstance(x,str) for x in v):
                    # Preserve unknown/custom values so applying JSON is lossless.
                    available=list(dict.fromkeys(["GLPK","SCIP","HIGHS","CBC","GUROBI","CPLEX",*v]))
                    w=select(available,label=label,value=v,multiple=True).props("use-chips")
                    kind="list"
                elif k in {"reactions","genes","samples","ids"} and isinstance(v,list) and all(isinstance(x,str) and x.strip()==x and "\n" not in x and x for x in v):
                    w=textarea(label+" (one ID per line)",value="\n".join(v))
                    kind="lines"
                elif isinstance(v,bool):w=checkbox(label,value=v)
                elif isinstance(v,int):w=number(label,value=v,step=1)
                elif isinstance(v,float):w=number(label,value=v)
                elif isinstance(v,str):w=text_input(label,value=v)
                elif k=="profile" and isinstance(v,dict):
                    with ui.expansion("Environment profile (advanced JSON)",value=False).classes("w-full"):
                        w=textarea(label+" (structured value)",value=json.dumps(v,indent=2))
                else:w=textarea(label+" (structured value)",value=json.dumps(v,indent=2))
                self.fields[k]=(w,v,kind)
                w.on_value_change(lambda _:self.sync())
    def sync(self):
        try:
            data={}
            for k,(w,old,kind) in self.fields.items():
                v=w.value
                if kind=="list":data[k]=list(v or [])
                elif kind=="lines":data[k]=[x.strip() for x in str(v or "").splitlines() if x.strip()]
                elif isinstance(old,bool):data[k]=bool(v)
                elif isinstance(old,int):
                    if int(v)!=v:raise ValueError("Integer required")
                    data[k]=int(v)
                elif isinstance(old,float):data[k]=float(v)
                elif isinstance(old,str):data[k]=str(v or "")
                else:data[k]=json.loads(v)
            self.raw.value=json.dumps(data,indent=2)
        except (ValueError,TypeError):
            # Invalid draft cannot silently run the previously valid options.
            self.raw.value="INVALID FORM: correct the highlighted numeric/structured field"

class TaskBuilder:
    """Simple visual tasks, with a lossless advanced JSON path for multi-requirement tasks."""
    def __init__(self,tasks):
        self.default=copy.deepcopy(tasks);self.tasks=copy.deepcopy(tasks)
        heading("Metabolic task definitions")
        ui.label("Choose existing tasks, add a reaction flux or metabolite demand, or use advanced JSON for multiple requirements / task-local bounds.").classes("text-sm w-full whitespace-normal")
        self.list=ui.column().classes("w-full gap-1")
        with ui.expansion("Add custom task",value=False).classes("w-full"):
            self.ident=text_input("Task ID",value="")
            self.desc=text_input("Description",value="")
            self.kind=select(["Reaction flux","Metabolite demand"],label="Task type",value="Reaction flux")
            self.entity=text_input("Reaction or metabolite ID",value="")
            self.direction=select(["forward","reverse"],label="Direction (reaction only)",value="forward")
            self.minimum=number("Minimum positive flux / demand",value=.001,min=.00000001)
            ui.button("Add task",icon="add",on_click=self.add).props("outline")
        with ui.row().classes("w-full flex-wrap"):
            ui.button("Restore seven example tasks",on_click=self.reset).props("outline")
            ui.button("Clear task list",on_click=self.clear).props("outline")
        with ui.expansion("Advanced task JSON",value=False).classes("w-full"):
            self.raw=textarea("Task definitions JSON",value=json.dumps(self.tasks,indent=2))
            ui.button("Apply JSON to task list",on_click=self.apply).props("outline")
        self.draw()
    @property
    def value(self):return self.raw.value
    def draw(self):
        self.list.clear()
        with self.list:
            for i,t in enumerate(self.tasks):
                with ui.row().classes("w-full items-start border rounded p-2 gap-2"):
                    detail="; ".join([str(x.get("reaction"))+" "+str(x.get("direction"))+" ≥ "+str(x.get("minimum")) for x in t.get("required_fluxes",[])]+[str(x.get("metabolite"))+" demand ≥ "+str(x.get("minimum")) for x in t.get("demands",[])])
                    with ui.column().classes("flex-1 min-w-0 gap-0"):
                        ui.label(str(t.get("id",""))).classes("font-medium whitespace-normal")
                        ui.label(detail).classes("text-xs whitespace-normal break-words")
                    ui.button(icon="delete_outline",on_click=lambda _,idx=i:self.remove(idx)).props("flat dense").tooltip("Remove this task")
        self.raw.value=json.dumps(self.tasks,indent=2)
    def remove(self,i):self.tasks.pop(i);self.draw()
    def reset(self):self.tasks=copy.deepcopy(self.default);self.draw()
    def clear(self):self.tasks=[];self.draw()
    def apply(self):
        try:
            tasks=json.loads(self.raw.value)
            if not isinstance(tasks,list) or not all(isinstance(t,dict) for t in tasks):raise ValueError("Expected a list of task objects.")
            # Advanced constraints are preserved exactly; model validation occurs before solve.
            self.tasks=tasks;self.draw()
        except Exception as exc:ui.notify(str(exc),type="negative")
    def add(self):
        try:
            name=str(self.ident.value or "").strip();entity=str(self.entity.value or "").strip();amount=float(self.minimum.value)
            if not name or not entity or not math.isfinite(amount) or amount<=0 or any(t.get("id")==name for t in self.tasks):raise ValueError("Unique task ID, model entity ID and positive amount required.")
            t={"id":name,"description":self.desc.value or name}
            if self.kind.value=="Reaction flux":t["required_fluxes"]=[{"reaction":entity,"direction":self.direction.value,"minimum":amount}]
            else:t["demands"]=[{"metabolite":entity,"minimum":amount}]
            self.tasks.append(t);self.draw()
        except Exception as exc:ui.notify(str(exc),type="negative")
