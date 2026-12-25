"""Read-only catalog for bundled real-data benchmark archives."""
from __future__ import annotations
import csv
import io
import json
from pathlib import Path
import zipfile
from nicegui import ui, run
from gui import views

BENCHMARK_DIR = "alzheimer_benchmark"

def benchmark_root(examples_root):
    return Path(examples_root) / BENCHMARK_DIR

def is_benchmark_run(path, examples_root):
    root = benchmark_root(examples_root).resolve()
    try:
        parts = Path(path).resolve().relative_to(root).parts
    except (ValueError, OSError):
        return False
    return (root / "benchmark_manifest.json").is_file() and parts in (
        ("expression_only", "run_001"), ("target_zeroed", "run_001"))

def load_manifest(root):
    root = Path(root)
    data = json.loads((root / "benchmark_manifest.json").read_text(encoding="utf-8"))
    if data.get("schema") != 1 or len(data["archives"]) != data["archive_count"]:
        raise ValueError("Invalid benchmark manifest")
    return data

def archive_path(root, item):
    folder = (Path(root) / "archives").resolve()
    path = (folder / item["archive"]).resolve()
    if path.parent != folder or path.suffix != ".zip" or not path.is_file():
        raise ValueError("Benchmark archive missing or outside catalog")
    return path

def preview_table(path, member, limit=20):
    with zipfile.ZipFile(path) as z:
        with z.open(member) as raw:
            reader = csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8-sig"), delimiter="\t")
            fields = (reader.fieldnames or [])[:12]
            rows = []
            for i, row in enumerate(reader):
                if i >= limit:
                    break
                rows.append({k: str(row.get(k) or "") for k in fields})
    return fields, rows

def archive_card(root, item):
    with ui.expansion(item["title"], icon="description").classes("w-full"):
        ui.label(item["status"]).classes("t-h3")
        ui.label(item["summary"]).classes("t-body whitespace-normal")
        path = archive_path(root, item)
        ui.button("Download original result ZIP",
                  on_click=lambda: ui.download.file(path, filename=item["original_filename"]),
                  icon="download").props("outline")
        member = item.get("preview")
        if member:
            panel = ui.column().classes("w-full")
            async def show():
                button.disable()
                try:
                    columns, rows = await run.io_bound(preview_table, path, member)
                    with panel:
                        ui.label(f"{member} — first 20 rows, up to 12 columns").classes("t-small")
                        ui.table(columns=[{"name": k, "label": k, "field": k, "align": "left"}
                                          for k in columns], rows=rows, pagination=20).classes("w-full")
                    button.set_visibility(False)
                except Exception as exc:
                    ui.notify(str(exc), type="negative")
                    button.enable()
            button = ui.button("Preview result table", icon="table_view", on_click=show).props("flat")

async def show_benchmark(examples_root, core, run_url):
    root = benchmark_root(examples_root)
    if not (root / "benchmark_manifest.json").is_file():
        return
    with ui.element("div").classes("panel"):
        ui.label("Real-data research example").classes("t-h2")
        try:
            data = await run.io_bound(load_manifest, root)
            entries = await run.io_bound(core.list_runs, root)
        except Exception as exc:
            ui.label(f"Alzheimer benchmark could not be read: {exc}").classes("t-body")
            return
        ui.label(data["title"]).classes("t-h3")
        ui.label(f'{data["model"]} · {data["solver"]} · 13,070 reactions · 20 samples').classes("t-small")
        ui.label("Public-study expression pilot; exploratory model-based results, not clinical findings.").classes("t-body")
        if entries:
            views.run_list(entries, lambda e: run_url(e) + "&example=1")
        ui.label("Recorded research outputs").classes("t-h3 q-mt-md")
        ui.label(f'{data["archive_count"]} archived exports. No solver is required to view or download them.').classes("t-small")
        for group in dict.fromkeys(item["group"] for item in data["archives"]):
            with ui.expansion(group, value=False).classes("w-full"):
                for item in data["archives"]:
                    if item["group"] == group:
                        try:
                            archive_card(root, item)
                        except (ValueError, OSError) as exc:
                            ui.label(f'{item["title"]}: {exc}').classes("t-small")
        with ui.expansion("Interpretation and provenance").classes("w-full"):
            for line in data["limitations"]:
                ui.label(line).classes("t-body whitespace-normal")
            ui.label("Original-model SHA-256: " + data["model_sha256"]).classes("t-small break-all")
