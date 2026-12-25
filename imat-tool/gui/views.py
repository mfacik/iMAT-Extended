"""Reusable UI pieces: callouts, format examples, results view, run list, live run panel."""
from __future__ import annotations

import html
from pathlib import Path
from typing import Callable

from nicegui import run, ui

from gui import util
from gui.backend import UPLOADS_ROOT, core, IS_FAKE
from gui.jobs import JOBS, STAGE_NAMES, SESSION, Job
import user_preferences as prefs

P_FORMAT = ("v => (v === null || v === undefined || v === '') ? '—' : (typeof v !== 'number' ? v : "
            "(v !== 0 && Math.abs(v) < 1e-3 ? v.toExponential(2) : v.toFixed(4)))")
F_FORMAT = ("v => (v === null || v === undefined || v === '') ? '—' : (typeof v !== 'number' ? v : "
            "(!isFinite(v) ? (v > 0 ? '∞' : '−∞') : v.toFixed(3)))")
I_FORMAT = "v => (v === null || v === undefined || v === '') ? '—' : (typeof v !== 'number' ? v : v.toLocaleString('en-US'))"


# --------------------------------------------------------------------------- small pieces

def note(kind: str, body: str, *, title: str | None = None, icon: str | None = None) -> ui.row:
    icons = {"info": "info", "warn": "warning_amber", "error": "error_outline", "ok": "check_circle"}
    with ui.row().classes(f"note note-{kind} items-start no-wrap gap-3") as row:
        ui.icon(icon or icons[kind])
        with ui.column().classes("gap-1 min-w-0"):
            text = (f"<b>{html.escape(title)}</b><br>" if title else "") + body
            ui.html(text, sanitize=False).classes("min-w-0")
    return row


def tag(text: str, kind: str = "") -> ui.html:
    return ui.html(f'<span class="tag {("tag-" + kind) if kind else ""}">{html.escape(text)}</span>', sanitize=False)


def example_table(headers: tuple[str, ...], rows: tuple[tuple[str, ...], ...]) -> None:
    head = "".join(f"<th>{html.escape(h)}</th>" for h in headers)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(c)}</td>" for c in row) + "</tr>" for row in rows)
    ui.html(f'<table class="example-table"><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>',
            sanitize=False)


# Same examples as the terminal tool (patient_specific_imat_run.show_introduction).
EXPRESSION_EXAMPLE = (
    ("gene_id", "gene_name", "biotype", "control_001", "control_002", "ad_001", "ad_002"),
    (("ENSG00000000003", "TSPAN6", "protein_coding", "12.4", "11.8", "14.2", "13.7"),
     ("ENSG00000000005", "TNMD", "protein_coding", "8.9", "9.1", "9.4", "10.2"),
     ("ENSG00000139618", "BRCA2", "protein_coding", "5.1", "5.4", "6.0", "5.7")),
)
METADATA_EXAMPLE = (
    ("sample_id", "group"),
    (("control_001", "control"), ("control_002", "control"), ("ad_001", "ad"), ("ad_002", "ad")),
)
TARGETS_EXAMPLE = (
    ("sample_id", "gene_id", "reason"),
    (("ad_001", "ENSG00000000003", "splicing"), ("ad_002", "ENSG00000139618", "pathogenicity")),
)


def format_examples(include_targets: bool = True) -> None:
    with ui.column().classes("gap-2 w-full"):
        ui.label("Expression matrix (expression.tsv or .tsv.gz)").classes("t-h3")
        example_table(*EXPRESSION_EXAMPLE)
        ui.label("Tab-separated, one gene per row. gene_id (Ensembl) and biotype are required; gene_name is "
                 "optional. Sample columns must be numeric. Only protein_coding rows are kept. These rows are "
                 "format examples only.").classes("t-small")
        ui.label("Sample metadata (metadata.tsv)").classes("t-h3 q-mt-md")
        example_table(*METADATA_EXAMPLE)
        ui.label("Exactly two columns, sample_id and group. Each sample_id must be unique and match an expression "
                 "column exactly (letters, digits, _, - or .). Use one control group and one case group; the case "
                 "label can be any disease name, \"ad\" is only the demo's example.").classes("t-small")
        if include_targets:
            ui.label("Optional target list (low_targets.tsv)").classes("t-h3 q-mt-md")
            example_table(*TARGETS_EXAMPLE)
            ui.label("Each row names one case sample expression value to set to 0. The reason column is optional. "
                     "Control samples cannot be targets.").classes("t-small")


def column(name: str, label: str, kind: str = "text", align: str | None = None) -> dict:
    col = {"name": name, "field": name, "label": label, "sortable": True,
           "align": align or ("left" if kind == "text" else "right")}
    if kind == "p":
        col[":format"] = P_FORMAT
    elif kind == "float":
        col[":format"] = F_FORMAT
    elif kind == "int":
        col[":format"] = I_FORMAT
    return col


def data_table(columns: list[dict], rows: list[dict], row_key: str, per_page: int = 10) -> ui.table:
    return (ui.table(columns=columns, rows=rows, row_key=row_key, pagination={"rowsPerPage": per_page})
            .classes("data-table").props("flat dense wrap-cells=false"))


# --------------------------------------------------------------------------- results view

def _labels(run_info: dict) -> tuple[str, str]:
    return str(run_info.get("control_label") or "control"), str(run_info.get("case_label") or "case")


def readout(cells: list[tuple[str, str, bool]]) -> None:
    with ui.element("div").classes("readout"):
        for value, label, accent in cells:
            with ui.element("div").classes("readout-cell"):
                ui.label(value).classes("readout-num" + (" accent" if accent else ""))
                ui.label(label).classes("readout-label")


async def _download(path: Path) -> None:
    notification = ui.notification("Packing the results folder…", spinner=True, timeout=None)
    try:
        archive = await run.io_bound(util.zip_folder, path, SESSION.upload_folder() / "exports")
    except OSError as exc:
        notification.dismiss()
        ui.notify(f"Could not create the zip file: {exc}", type="negative")
        return
    notification.dismiss()
    ui.download.file(archive)


def _open(path: Path) -> None:
    try:
        util.open_folder(path)
        ui.notify("Opening the results folder in your file manager.")
    except OSError as exc:
        ui.notify(f"Could not open the folder: {exc}. Its location is shown above.", type="warning")


def results_actions(path: Path) -> None:
    with ui.row().classes("gap-2 flex-wrap"):
        ui.button("Open results folder", icon="folder_open", on_click=lambda: _open(path)).props("outline")
        ui.button("Download zip", icon="download", on_click=lambda: _download(path)).props("outline")


def sample_counts(run_info: dict) -> tuple[int | None, int | None]:
    analysis = run_info.get("analysis") or {}
    return analysis.get("control_samples"), analysis.get("case_samples")


def reaction_filter(run_info: dict) -> str:
    """Altered-reaction selection a run used; runs without the field used the original raw filter."""
    value = (run_info.get("analysis") or {}).get("reaction_filter") or run_info.get("reaction_filter") or "raw"
    return "bh" if str(value).strip().lower() == "bh" else "raw"


def results_view(run_info: dict, *, show_header: bool = True, example: bool = False) -> None:
    """Everything about one finished (or partial) run: key numbers, plots, tables, files."""
    path = Path(run_info["path"])
    control, case = _labels(run_info)
    analysis = run_info.get("analysis") or {}
    tables = run_info.get("tables") or {}
    target = run_info.get("kind") == "target_zeroed"
    n_control, n_case = sample_counts(run_info)

    with ui.column().classes("gap-5 w-full"):
        if show_header:
            with ui.row().classes("items-start justify-between w-full gap-3 flex-wrap"):
                with ui.column().classes("gap-1 min-w-0"):
                    title = "Target-zeroed results" if target else "Expression-only results"
                    ui.label(f"{title}, {path.name}").classes("t-h2")
                    with ui.row().classes("gap-2 items-center flex-wrap"):
                        if run_info.get("solver"):
                            tag(f"Solver {run_info['solver']}")
                        status = run_info.get("status") or ("complete" if run_info.get("complete") else "incomplete")
                        if status == "running" and not JOBS.busy:
                            status = "interrupted"
                        tag(status.capitalize(), "ok" if status == "complete" else "warn")
                        tag("Altered reactions: BH p < 0.05" if reaction_filter(run_info) == "bh"
                            else "Altered reactions: raw p < 0.05", "warn" if reaction_filter(run_info) == "bh" else "")
                        ui.label(util.fmt_created(run_info.get("created"))).classes("t-small")
                results_actions(path)
        with ui.element("dl").classes("kv"):
            with ui.element("dt"):
                ui.label("Groups")
            with ui.element("dd"):
                ui.html(f'<span class="swatch sw-control"></span> {html.escape(control)}'
                        f'{f" ({n_control})" if n_control is not None else ""} &nbsp;versus&nbsp; '
                        f'<span class="swatch sw-case"></span> {html.escape(case)}'
                        f'{f" ({n_case})" if n_case is not None else ""}', sanitize=False)
            with ui.element("dt"):
                ui.label("Folder")
            with ui.element("dd"):
                ui.label(str(path)).classes("t-path")

        if not run_info.get("complete"):
            note("warn", "This run did not finish, so some files may be missing. "
                 "Finished sample checkpoints are kept and are reused by a new run with the same samples.",
                 title="Incomplete run")

        if analysis:
            cells = []
            if target:
                cells += [(util.fmt_int(analysis.get("target_pairs")), "Target pairs (sample, gene)", False),
                          (util.fmt_int(analysis.get("changed_expression_cells")), "Expression values set to 0", False),
                          (util.fmt_int(analysis.get("case_reactions_changed_in_any_sample")),
                           f"Reactions changed in at least one {case} sample", True)]
            else:
                total = (n_control or 0) + (n_case or 0)
                cells += [(util.fmt_int(total or analysis.get("samples")), f"Samples ({n_control} {control}, {n_case} {case})", False),
                          (util.fmt_int(analysis.get("reactions")), "Reactions in Human-GEM", False)]
            bh = reaction_filter(run_info) == "bh"
            cells.append((util.fmt_int(analysis.get("fisher_raw_p_lt_0_05")), "Reactions with Fisher raw p < 0.05", not bh))
            if bh:
                cells.append((util.fmt_int(analysis.get("fisher_bh_p_lt_0_05")), "Reactions with BH-adjusted p < 0.05", True))
            cells.append((util.fmt_int(analysis.get("reporter_corrected_p_lt_0_05")),
                          "Pathways with reporter-like corrected p < 0.05", True))
            if bh and analysis.get("reporter_bh_p_lt_0_05") is not None:
                cells.append((util.fmt_int(analysis.get("reporter_bh_p_lt_0_05")), "Pathways with reporter-like BH p < 0.05", False))
            readout(cells)
            # Example runs explain this once, above the illustrative panel (gui.app.run_page).
            if (analysis.get("reporter_corrected_p_lt_0_05") == 0 and not example
                    and not (bh and analysis.get("fisher_bh_p_lt_0_05") == 0)):
                sizes = (f"With only {n_control} vs {n_case} samples, no" if n_control and n_case else "No")
                note("info", f"{sizes} pathway reached reporter-like corrected p &lt; 0.05. Larger cohorts are "
                     "typically needed for pathway-level signals; reaction-level Fisher results are still "
                     "available in the tables below.", title="No significant pathways")
            if bh and analysis.get("fisher_bh_p_lt_0_05") == 0:
                note("warn", "No reaction passed BH-adjusted Fisher p &lt; 0.05, so the pathway analysis had no "
                     "altered reactions to work with. The recommended raw p &lt; 0.05 selection usually keeps "
                     "enough reactions with small cohorts.", title="No altered reactions after BH correction")
            if n_control and n_case:
                floor = util.min_fisher_p(int(n_case), int(n_control))
                if floor >= 0.05:
                    note("warn", f"With {n_control} {html.escape(control)} and {n_case} {html.escape(case)} samples the "
                         f"smallest possible Fisher p-value is {floor:.3g}, so no reaction can reach p &lt; 0.05. "
                         "Add samples to each group for a meaningful test.", title="Too few samples for significance")

        if not path.is_dir():
            note("error", "This run folder no longer exists (it was moved or deleted). Its results cannot be shown.",
                 title="Run folder missing")
            return
        figures = [Path(f) for f in run_info.get("figures") or [] if Path(f).is_file()]
        reporter_empty = _reporter_empty(tables.get("reporter"))
        if reporter_empty:
            figures = [f for f in figures if f.stem != "reporter_pathways"]
        if figures or reporter_empty:
            ui.label("Plots").classes("t-h3")
            captions = {"active_reactions": "Active reactions per sample, by group",
                        "fisher_reactions": "Top 15 reactions by Fisher raw p-value",
                        "reporter_pathways": "Top 12 subsystems by reporter-like corrected p-value",
                        "active_reactions_before_after": "Active reactions per sample before and after zeroing",
                        "reaction_changes": "Reactions gained and lost per case sample after zeroing"}
            with ui.element("div").classes("w-full figgrid"):
                for figure in figures:
                    with ui.column().classes("gap-0 min-w-0"):
                        image = ui.image(figure).classes("figure").props("fit=contain no-spinner")
                        image.on("click", lambda f=figure: _zoom(f))
                        ui.label(captions.get(figure.stem, figure.name)).classes("fig-caption")
                if reporter_empty:
                    with ui.element("div").classes("empty-fig"):
                        ui.icon("hub")
                        ui.label("No reporter-like pathway could be scored").classes("t-h3")
                        ui.label("No reaction passed the altered-reaction filter, so there was nothing to "
                                 "aggregate into subsystems. The plot file is still saved in the figures folder.") \
                            .classes("t-small")
        elif not target:
            note("info", "No plots were found in this run's figures folder.")

        # Phase 3 is lazy and read-only; original plots/tables remain available.
        from gui.phase3 import panel as phase3_panel
        phase3_panel(run_info)
        from gui.science import panel as science_panel
        science_panel(run_info)
        from gui.phase5 import panel as phase5_panel
        phase5_panel(run_info)
        from gui.phase67 import panel as phase67_panel
        phase67_panel(run_info)
        from gui.phase89 import panel as phase89_panel
        phase89_panel(run_info)

        _tables(tables, control, case, target)

        if run_info.get("summary_text"):
            with ui.expansion("Summary text (summary.txt)", icon="description").classes("w-full"):
                ui.html(f'<pre class="t-mono" style="white-space:pre-wrap;margin:0">'
                        f'{html.escape(run_info["summary_text"])}</pre>', sanitize=False)


def _reporter_empty(path) -> bool:
    """True when the reporter table exists but holds no scored subsystem."""
    if not path or not Path(path).is_file():
        return False
    try:
        header, rows = util.read_tsv(Path(path))
    except (OSError, ValueError):
        return False
    return not any(isinstance(row.get("reporter_p_corrected"), (int, float)) for row in rows)


def _zoom(figure: Path) -> None:
    with ui.dialog() as dialog, ui.card().classes("p-2").style("max-width: 96vw; width: 1200px"):
        ui.image(figure).props("fit=contain").style("width: 100%")
        with ui.row().classes("w-full justify-between items-center"):
            ui.label(str(figure)).classes("t-path")
            ui.button("Close", on_click=dialog.close).props("flat")
    dialog.open()


def _tables(tables: dict, control: str, case: str, target: bool) -> None:
    available = {name: Path(p) for name, p in tables.items() if Path(p).is_file()}
    if not any(k in available for k in ("fisher", "reporter", "sample_reaction_changes", "sample_summary")):
        return
    ui.label("Tables").classes("t-h3")
    with ui.tabs().classes("w-full").props("align=left dense no-caps inline-label active-color=primary indicator-color=primary") as tabs:
        tab_items = []
        if target and "sample_reaction_changes" in available:
            tab_items.append(("changes", ui.tab("changes", "Per-sample changes", icon="compare_arrows")))
        if "fisher" in available:
            tab_items.append(("fisher", ui.tab("fisher", "Reactions (Fisher)", icon="science")))
        if "reporter" in available:
            tab_items.append(("reporter", ui.tab("reporter", "Pathways (reporter-like)", icon="hub")))
        if "sample_summary" in available:
            tab_items.append(("samples", ui.tab("samples", "Samples", icon="view_list")))
    with ui.tab_panels(tabs, value=tab_items[0][1]).classes("w-full").props("animated=false").style("background:transparent"):
        for key, tab in tab_items:
            with ui.tab_panel(tab).classes("p-0 q-pt-sm"):
                try:
                    if key == "changes":
                        changes_table(available["sample_reaction_changes"], control)
                    elif key == "fisher":
                        _fisher_table(available["fisher"], control, case)
                    elif key == "reporter":
                        _reporter_table(available["reporter"])
                    else:
                        _samples_table(available["sample_summary"])
                except (OSError, ValueError) as exc:
                    note("error", f"This table could not be read: {html.escape(str(exc))}")


def _fisher_table(path: Path, control: str, case: str) -> None:
    header, rows = util.read_tsv(path, sort_by="p_value", limit=200)
    ui.label(f"200 reactions with the smallest raw p-value, out of all reactions in {path.name}. "
             f"Columns: number of {case} and {control} samples in which the reaction is active (on) or inactive "
             f"(off); odds ratio; raw and BH-adjusted p; mean activity {case} minus {control}. "
             "Click a column header to sort.").classes("t-small")
    cols = [column("reaction_id", "Reaction")]
    labels = {"case_present": f"{case} on", "case_absent": f"{case} off",
              "control_present": f"{control} on", "control_absent": f"{control} off"}
    cols += [column(k, v, "int") for k, v in labels.items() if k in header]
    cols += [column(k, v, kind) for k, v, kind in (
        ("odds_ratio", "Odds ratio", "float"), ("p_value", "Raw p", "p"), ("p_adjusted_bh", "BH p", "p"),
        ("case_minus_control_activity", "Δ activity", "float")) if k in header]
    data_table(cols, rows, "reaction_id").classes("fit-table")


def _reporter_table(path: Path) -> None:
    header, rows = util.read_tsv(path, sort_by="reporter_p_corrected")
    ui.label(f"All {len(rows)} subsystems, smallest corrected p first.").classes("t-small")
    cols = [column(k, v, kind) for k, v, kind in (
        ("subsystem", "Subsystem", "text"), ("reaction_count", "Reactions", "int"), ("z_sum", "Z sum", "float"),
        ("reporter_score_corrected", "Corrected score", "float"), ("reporter_p_corrected", "Corrected p", "p"),
        ("reporter_p_adjusted_bh", "BH p", "p")) if k in header]
    data_table(cols, rows, "subsystem")


def _samples_table(path: Path) -> None:
    header, rows = util.read_tsv(path)
    kinds = {"active_reactions": "int"}
    cols = [column(h, h.replace("_", " ").capitalize(), kinds.get(h, "text")) for h in header]
    data_table(cols, rows, header[0], per_page=20)


def changes_table(path: Path, control: str) -> None:
    header, rows = util.read_tsv(path)
    for row in rows:
        if isinstance(row.get("active_after"), int) and isinstance(row.get("active_before"), int):
            row["net_change"] = row["active_after"] - row["active_before"]
    cols = [column("sample_id", "Sample"), column("group", "Group"),
            column("active_before", "Active before", "int"), column("active_after", "Active after", "int"),
            column("net_change", "Net change", "int"), column("reactions_gained", "Gained", "int"),
            column("reactions_lost", "Lost", "int")]
    ui.label(f"Active reactions per sample before and after zeroing. Samples of the control group ({control}) "
             "are reused unchanged, so their gains and losses are always 0.").classes("t-small")
    data_table(cols, rows, "sample_id", per_page=20)


# --------------------------------------------------------------------------- run list

KIND_NAMES = {"expression_only": "Expression-only", "target_zeroed": "Target-zeroed"}


def run_list(runs: list[dict], open_url: Callable[[dict], str]) -> None:
    # Only the newest "running" folder can belong to the active job; older ones were interrupted.
    live = None
    if JOBS.busy:
        live = next((Path(r["path"]) for r in runs if r.get("status") == "running"), None)
    with ui.element("div").classes("panel").style("padding:0; overflow:hidden"):
        for entry in runs:
            path = Path(entry["path"])
            control, case = _labels(entry)
            n_control, n_case = sample_counts(entry)
            with ui.element("div").classes("run-row"):
                with ui.column().classes("gap-0 min-w-0"):
                    with ui.row().classes("items-center gap-2 no-wrap"):
                        ui.label(KIND_NAMES.get(entry["kind"], entry["kind"])).classes("t-h3")
                        ui.label(path.name).classes("t-small")
                    ui.label(util.fmt_created(entry.get("created"))).classes("t-small")
                with ui.column().classes("gap-1 min-w-0"):
                    counts = (f" ({n_control} + {n_case})" if n_control is not None and n_case is not None else "")
                    ui.html(f'<span class="swatch sw-control"></span> {html.escape(control)} vs '
                            f'<span class="swatch sw-case"></span> {html.escape(case)}{counts}',
                            sanitize=False).classes("t-small").style("color: var(--ink-2)")
                    with ui.row().classes("gap-2"):
                        if entry.get("solver"):
                            tag(str(entry["solver"]))
                        if reaction_filter(entry) == "bh":
                            tag("BH filter", "warn")
                        status = entry.get("status") or ("complete" if entry.get("complete") else "incomplete")
                        running = status == "running" and live == path
                        if status == "running" and not running:
                            status = "interrupted"
                        tag("Running" if running else status.capitalize(),
                            "run" if running else ("ok" if status == "complete" else "warn"))
                ui.button("Open", icon="chevron_right", on_click=lambda e=entry: ui.navigate.to(open_url(e))) \
                    .props("flat no-caps").classes("btn-quiet")


# --------------------------------------------------------------------------- live run panel

class RunPanel:
    """Live view of the current job of one kind. Built per client; polls server-side state."""

    def __init__(self, kind: str, on_finish: Callable[[Job], None] | None = None,
                 timer_parent: ui.element | None = None) -> None:
        self.kind = kind
        self.on_finish = on_finish
        self.seen = (None, 0)
        self.last_status: str | None = None
        job = JOBS.current if JOBS.current and JOBS.current.kind == kind else None
        self.job_id = job.id if job else None
        with ui.column().classes("gap-4 w-full"):
            with ui.row().classes("items-center justify-between w-full gap-3 flex-wrap"):
                self.stages = ui.html("", sanitize=False).classes("stages")
                with ui.row().classes("items-center gap-3"):
                    ui.icon("schedule").style("color: var(--muted)")
                    self.elapsed = ui.label("").classes("t-small").style("font-variant-numeric: tabular-nums")
            with ui.column().classes("gap-1 w-full"):
                with ui.row().classes("items-baseline justify-between w-full"):
                    self.status = ui.label("").classes("t-h3")
                    self.percent = ui.label("").classes("t-small")
                self.bar = ui.linear_progress(value=0, show_value=False, size="8px").props("rounded color=primary track-color=grey-3")
            self.resources = ui.label("").classes("t-small").style("font-variant-numeric: tabular-nums")
            self.cancel_row = ui.row().classes("items-center gap-2 w-full flex-wrap")
            with ui.expansion("Run log", icon="terminal", value=bool(job and job.running)).classes("w-full") as self.log_box:
                self.log = ui.log(max_lines=2000).classes("console")
            self._advanced(job)
        self._render_cancel()
        # The timer lives outside refreshable containers (timer_parent) so a refresh never deletes
        # it mid-tick; tick() cancels it once this panel's elements are gone.
        if timer_parent is not None:
            with timer_parent:
                self.timer = ui.timer(0.4, self.tick)
        else:
            self.timer = ui.timer(0.4, self.tick)
        self.tick()

    def _advanced(self, job) -> None:
        from live_resources import ResourceSettings
        from resource_manager import cpu_slots
        current = job.live_resources.get() if job else None
        default = current or ResourceSettings(workers=SESSION.workers or 0)
        with ui.expansion("Advanced resource settings", icon="tune").classes("w-full") as self.advanced:
            ui.label("Applies to this run. Active samples finish normally; new workers use updated settings. "
                     "The memory estimate is an admission estimate, not a RAM limit.").classes("t-small")
            with ui.row().classes("w-full gap-3 flex-wrap"):
                workers = ui.number("Max workers (0 = auto)", value=default.workers, min=0,
                                    max=cpu_slots(), step=1).props("outlined dense")
                threads = ui.number("Threads per new worker (0 = auto)", value=default.threads, min=0,
                                    max=cpu_slots(), step=1).props("outlined dense")
                reserve = ui.number("RAM reserve (GiB)", value=default.reserve_gib, min=.25,
                                    max=1024, step=.25).props("outlined dense")
                estimate = ui.number("Estimated RAM/worker (GiB)", value=default.estimate_gib, min=.25,
                                     max=1024, step=.25).props("outlined dense")
                cpu = ui.number("CPU target (%)", value=default.cpu_target, min=20,
                                max=100, step=5).props("outlined dense")
            def apply():
                active = JOBS.current
                if active is not job or active is None or not active.running:
                    ui.notify("No active run to update.", type="warning")
                    return
                try:
                    if not float(workers.value).is_integer() or not float(threads.value).is_integer():
                        raise ValueError("Worker and thread limits must be whole numbers.")
                    settings = ResourceSettings(int(workers.value), int(threads.value),
                                               float(reserve.value), float(estimate.value), float(cpu.value))
                    active.live_resources.apply(settings)
                    ui.notify("Settings submitted; new worker allocations will update.", type="positive")
                except (TypeError, ValueError) as exc:
                    ui.notify(str(exc), type="warning")
            ui.button("Apply resource settings", icon="check", on_click=apply).props("outline")
            ui.label("Lower estimates or reserves can cause memory exhaustion. CPU target affects additional "
                     "workers, not the speed of a running solver.").classes("t-small")
        self.advanced.set_visibility(bool(job and job.running))

    def _render_cancel(self, confirm: bool = False) -> None:
        self.cancel_row.clear()
        job = JOBS.current
        if not job or job.kind != self.kind:
            return
        language=prefs.load().get("language","en")
        def label(en,tr): return tr if language=="tr" else en
        if not job.running:
            if job.status=="failed":
                with self.cancel_row:
                    def report():
                        archive=prefs.support_bundle(job,SESSION.upload_folder())
                        ui.download.file(archive)
                    ui.button(label("Download error report","Hata raporunu indir"),icon="download",on_click=report).props("outline")
            return
        with self.cancel_row:
            if job.cancel.is_set():
                ui.spinner(size="sm")
                ui.label("Stopping the run…").classes("t-small")
            elif confirm:
                ui.label("Stop this run? Finished samples stay saved as checkpoints.").classes("t-body")
                ui.button("Stop run", icon="stop", on_click=self._cancel).props("unelevated color=negative")
                ui.button("Keep running", on_click=lambda: self._render_cancel(False)).props("flat")
            else:
                if not IS_FAKE and job.stage=="imat" and not job.cancel.is_set():
                    def toggle_pause():
                        if job.pause_requested.is_set(): job.pause_requested.clear()
                        else: job.pause_requested.set()
                        self._render_cancel()
                    ui.button(label("Resume queue","Kuyruğu sürdür") if job.pause_requested.is_set() else label("Pause after active samples","Aktif örneklerden sonra duraklat"),
                              icon="play_arrow" if job.pause_requested.is_set() else "pause",on_click=toggle_pause).props("outline")
                    if job.pause_requested.is_set():
                        ui.label(label("Paused" if job.pause_ack.is_set() else "Waiting for active samples to finish",
                                       "Duraklatıldı" if job.pause_ack.is_set() else "Aktif örneklerin bitmesi bekleniyor")).classes("t-small")
                ui.button(label("Cancel run","Analizi iptal et"), icon="close", on_click=lambda: self._render_cancel(True)) \
                    .props("outline").classes("btn-danger")

    def _cancel(self) -> None:
        JOBS.cancel()
        self._render_cancel()

    def tick(self) -> None:
        if self.log.is_deleted:
            self.timer.cancel()
            return
        job = JOBS.current
        if job is None or job.kind != self.kind:
            return
        if self.seen[0] != job.id:
            self.seen = (job.id, 0)
            self.log.clear()
        lines = JOBS.lines_since(self.seen[1])
        for seq, stamp, text in lines:
            self.log.push(f"{stamp}  {text}")
        if lines:
            self.seen = (job.id, lines[-1][0])
        parts = []
        for index, stage in enumerate(job.stages):
            state = "done" if stage in job.stage_done else ""
            if stage == job.stage and job.running and stage not in job.stage_done:
                state = "active"
            if job.status == "failed" and stage == job.stage:
                state = "failed"
            if index:
                parts.append(f'<span class="stg-sep {"done" if stage in job.stage_done or state == "active" else ""}"></span>')
            parts.append(f'<span class="stg {state}"><span class="stg-dot"></span>{html.escape(STAGE_NAMES[stage])}</span>')
        self.stages.content = "".join(parts)
        fraction = job.fraction()
        self.bar.value = fraction
        self.percent.text = f"{fraction * 100:.0f}%"
        self.elapsed.text = ("Elapsed " if job.running else "Took ") + util.fmt_elapsed(job.elapsed)
        status = {"running": job.stage_text(), "done": "Finished", "failed": "Stopped with an error",
                  "cancelled": "Cancelled"}[job.status]
        if job.running and job.cancel.is_set():
            status = "Stopping…"
        elif job.running and job.stage=="imat" and job.pause_requested.is_set():
            status = "Paused at sample boundary" if job.pause_ack.is_set() else "Pausing after active samples…"
        self.status.text = status
        self.resources.text = job.resources if job.stage == "imat" else ""
        self.advanced.set_visibility(job.running and not job.cancel.is_set())
        cancelling = job.running and job.cancel.is_set()
        pause_state=(job.stage,job.pause_requested.is_set(),job.pause_ack.is_set())
        if self.last_status != job.status or cancelling != getattr(self, "_cancelling", False) or pause_state != getattr(self,"_paused_state",None):
            self._paused_state=pause_state
            changed = self.last_status is not None and self.last_status != job.status
            self._cancelling = cancelling
            self.last_status = job.status
            self._render_cancel()
            if changed and not job.running and self.on_finish is not None:
                self.on_finish(job)


# --------------------------------------------------------------------------- illustration

EXAMPLE_ZERO_NOTE = ("With only 4 vs 4 samples, no pathway reached corrected p < 0.05. Larger cohorts are typically "
                     "needed for pathway-level signals; the panel below only illustrates how significant results "
                     "are displayed.")


async def illustrative_panel() -> None:
    """Clearly separated, simulated example of significant reporter-like results."""
    from gui import illustration
    note("info", html.escape(EXAMPLE_ZERO_NOTE), title="Why the example shows no significant pathways")
    with ui.element("div").classes("panel illustration"):
        with ui.row().classes("items-center gap-2 flex-wrap"):
            ui.label("Illustrative example: what significant pathway results look like").classes("t-h2")
            tag("Simulated", "err")
        note("error", f"<b>{html.escape(illustration.LABEL)}</b> The subsystems and p-values below are a fixed, "
             "hand-made illustration. They are not results of the demo data or of any analysis.")
        holder = ui.column().classes("w-full gap-2")
        with holder:
            with ui.row().classes("items-center gap-2"):
                ui.spinner(size="sm")
                ui.label("Preparing the illustration…").classes("t-small")
        try:
            png = await run.io_bound(illustration.ensure)
        except Exception as exc:  # noqa: BLE001
            holder.clear()
            with holder:
                note("warn", f"The illustration image could not be created: {html.escape(str(exc))}")
            png = None
        holder.clear()
        with holder:
            if png is not None:
                ui.image(png).classes("figure").style("max-width: 720px").props("fit=contain no-spinner")
                ui.label("Simulated reporter-like bar chart, same layout as the real plot.").classes("fig-caption")
            rows = [{"subsystem": n, "reaction_count": c, "reporter_p_corrected": p}
                    for n, c, p in sorted(illustration.ROWS, key=lambda r: r[2])]
            cols = [column("subsystem", "Subsystem (simulated)"), column("reaction_count", "Reactions", "int"),
                    column("reporter_p_corrected", "Corrected p (simulated)", "p")]
            data_table(cols, rows, "subsystem", per_page=10).props("hide-bottom")
