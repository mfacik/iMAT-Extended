"""Offline, reproducible reports built from validated recorded run outputs."""
from __future__ import annotations

import base64
import html
import io
import json
import os
import tempfile
import threading
import textwrap
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import ListedColormap
import numpy as np

from phase3_analysis import activity, heatmap, pca, volcano, pathway, load_run

LOCK=threading.RLock()
CONTROL="#2f7181"
CASE="#c4683d"
NEUTRAL="#77858f"
TEXT="#142836"

def settings(run,*,rank="variance",top=40,subsystem="",reaction_p=None,pathway_p="corrected"):
    return {"rank":rank,"top":int(top),"subsystem":subsystem,"reaction_p":reaction_p or run.reaction_filter,"pathway_p":pathway_p}

def snapshot(run,options=None,comparison=None,network_data=None):
    opt=options or settings(run)
    result={"activity":activity(run),"pca":pca(run),"heatmap":heatmap(run,opt["top"],opt["rank"],opt.get("subsystem","")),
            "volcano":volcano(run,opt["reaction_p"]) if run.fisher is not None else None,
            "pathway":pathway(run,opt["pathway_p"],20) if run.reporter is not None else None}
    if comparison is not None: result["comparison"]=comparison
    if network_data is not None: result["network"]=network_data
    return result

def metadata(run,options):
    a=activity(run)
    nctrl=int(run.control_mask.sum());ncase=int(run.case_mask.sum())
    rows={"Run":run.label,"Workflow":run.kind,"Solver":run.solver,"Control label":run.control,"Case label":run.case,
          "Control samples":nctrl,"Case samples":ncase,"Reactions":len(run.matrix),
          "Recorded reaction selection":run.reaction_filter,"Model SHA-256":run.model_identity or "not recorded",
          "Display reaction p":options["reaction_p"],"Display pathway p":options["pathway_p"],
          "Heatmap ranking":options["rank"],"Heatmap requested reactions":options["top"],
          "Heatmap subsystem":options.get("subsystem") or "all",
          "Mean active reactions (control)":round(float(np.mean([v["active"] for v in a if v["group"]==run.control])),3),
          "Mean active reactions (case)":round(float(np.mean([v["active"] for v in a if v["group"]==run.case])),3)}
    if run.fisher is not None:
        rows["Fisher raw p < 0.05"]=int(run.fisher.p_value.lt(.05).sum())
        rows["Fisher BH p < 0.05"]=int(run.fisher.p_adjusted_bh.lt(.05).sum())
    if run.reporter is not None:
        rows["Reporter corrected p defined"]=int(run.reporter.reporter_p_corrected.notna().sum())
        rows["Reporter corrected p < 0.05"]=int(run.reporter.reporter_p_corrected.lt(.05).sum())
    return rows

def figure(name,data,run):
    fig,ax=plt.subplots(figsize=(8.3,5.2))
    if name=="activity":
        xs=np.arange(len(data))
        ax.bar(xs,[r["active"] for r in data],color=[CONTROL if r["group"]==run.control else CASE for r in data])
        ax.set_xticks(xs,[r["sample"] for r in data],rotation=60,ha="right",fontsize=7)
        if len(data)>40:ax.set_xticks([])
        ax.set_ylabel("Active reactions (count)");ax.set_title("Recorded active reactions per sample")
    elif name=="pca":
        if not data["points"]:
            ax.axis("off");ax.text(.5,.5,data["message"],wrap=True,ha="center",va="center",transform=ax.transAxes)
        else:
            for g,c in ((run.control,CONTROL),(run.case,CASE)):
                pts=[r for r in data["points"] if r["group"]==g]
                ax.scatter([p["pc1"] for p in pts],[p["pc2"] for p in pts],label=g,color=c,s=33)
                if len(data["points"])<=20:
                    for p in pts:ax.annotate(p["sample"],(p["pc1"],p["pc2"]),xytext=(3,4),textcoords="offset points",fontsize=7)
            ax.set_xlabel(f'PC1 ({data["variance"][0]:.1f}%)');ax.set_ylabel(f'PC2 ({data["variance"][1]:.1f}%)')
            ax.legend();ax.set_title("PCA — binary reaction activity")
    elif name=="heatmap":
        if not data["reactions"]:
            ax.axis("off");ax.text(.5,.5,"No reactions in this selection.",ha="center",transform=ax.transAxes)
        else:
            fig.set_size_inches(9,max(5,min(17,len(data["reactions"])*.17+2)))
            im=ax.imshow(data["values"],aspect="auto",interpolation="nearest",cmap=ListedColormap(["#e4e9ec",CONTROL]),vmin=0,vmax=1)
            ax.set_yticks(range(len(data["reactions"])),data["reactions"],fontsize=6 if len(data["reactions"])>40 else 8)
            ax.set_xticks(range(len(data["samples"])),data["samples"],rotation=75,ha="right",fontsize=7 if len(data["samples"])<=40 else 5)
            cb=fig.colorbar(im,ax=ax,ticks=[0,1]);cb.ax.set_yticklabels(["Inactive","Active"])
            ax.set_title(f'Reaction heatmap ({data["ranking"]}); {len(data["samples"])}/{data["total_samples"]} samples')
    elif name=="volcano":
        points=data["points"]
        for category,color in (("control",CONTROL),("case",CASE),("other",NEUTRAL)):
            group=[p for p in points if ("case" if p["significant"] and p["effect"]>0 else "control" if p["significant"] and p["effect"]<0 else "other")==category]
            ax.scatter([p["effect"] for p in group],[p["neglog"] for p in group],s=9,alpha=.5,color=color,label=category)
        ax.axhline(-np.log10(.05),linestyle="--",color=TEXT,linewidth=1)
        ax.axvline(0,color=NEUTRAL,linewidth=.7);ax.set_xlabel("Case − control activity fraction (not log fold change)")
        ax.set_ylabel(f'−log10 {data["mode"]} Fisher p');ax.set_title("Reaction activity contrast");ax.legend()
    elif name=="pathway":
        if not data["rows"]:
            ax.axis("off");ax.text(.5,.5,"No defined pathway p-values.",ha="center",transform=ax.transAxes)
        else:
            rows=list(reversed(data["rows"]));fig.set_size_inches(10,max(5,len(rows)*.3+2))
            labels=[textwrap.shorten(r["subsystem"],width=65,placeholder="…") for r in rows]
            ax.barh(range(len(rows)),[r["neglog"] for r in rows],color=[CASE if r["significant"] else NEUTRAL for r in rows])
            ax.set_yticks(range(len(rows)),labels,fontsize=8);ax.axvline(-np.log10(.05),color=TEXT,linestyle="--",linewidth=1)
            ax.set_xlabel(f'−log10 {data["mode"]} reporter-like p')
            ax.set_title(f'Pathways ({data["defined"]} defined, {data["undefined"]} undefined)')
    elif name=="comparison":
        rows=data["rows"];x=np.arange(len(rows))
        ax.bar(x,[r["gained"] for r in rows],color=CASE,label="Gained (B)")
        ax.bar(x,[-r["lost"] for r in rows],color=CONTROL,label="Lost (B)")
        ax.set_xticks(x,[r["sample"] for r in rows],rotation=60,ha="right",fontsize=7)
        if len(rows)>40:ax.set_xticks([])
        ax.axhline(0,color=TEXT,linewidth=.7);ax.set_ylabel("Changed shared reactions");ax.legend();ax.set_title("Run B vs run A — common samples/reactions")
    elif name=="network":
        ax.axis("off");ax.set_title("Selected SBML reaction neighbourhood — structural connectivity")
        nodes=data["nodes"]
        if len(nodes)>70:
            ax.text(.5,.5,"Neighbourhood exceeds the static diagram limit. Use the interactive graph or export fewer neighbours.",ha="center",wrap=True,transform=ax.transAxes)
        else:
            focus=next(n for n in nodes if n.get("focus"))
            others=[n for n in nodes if n["id"]!=focus["id"]]
            angles=np.linspace(0,2*np.pi,len(others),endpoint=False)
            pos={focus["id"]:(0,0),**{n["id"]:(np.cos(a),np.sin(a)) for n,a in zip(others,angles)}}
            for edge in data["links"]:
                x1,y1=pos[edge["source"]];x2,y2=pos[edge["target"]]
                ax.annotate("",xy=(x2,y2),xytext=(x1,y1),arrowprops={"arrowstyle":"->","color":"#9aa5ad","lw":.7,"shrinkA":8,"shrinkB":8})
            for n in nodes:
                x,y=pos[n["id"]]
                effect=n.get("effect")
                color=NEUTRAL if effect is None or effect==0 else CASE if effect>0 else CONTROL
                if n["category"]==1:color="#a7c1c5"
                ax.scatter([x],[y],s=105 if n.get("focus") else 48,c=color,marker="s" if n["category"]==0 else "o",zorder=3)
                ax.text(x,y+.07,n["name"],fontsize=6,ha="center",va="bottom")
            ax.set_xlim(-1.35,1.35);ax.set_ylim(-1.3,1.3);ax.set_aspect("equal")
    else:raise ValueError("Unknown figure type.")
    fig.tight_layout()
    return fig

def notes(run,data):
    items=list(run.warnings)
    items += ["PCA is centered and unscaled on recorded binary reaction activity; exploratory only.",
              "Heatmap ranking is descriptive. Ties follow recorded order; maximum 100 reactions and 100 samples; when truncated, the first samples within each group are proportionally selected.",
              "Reaction contrast uses case minus control activity fraction, not log fold change or flux.",
              "Reporter-like corrected p and BH-adjusted p are distinct recorded fields; visualization does not recompute them.",
              "Research use only. Alternative optimal iMAT solutions can produce different reaction sets."]
    if data.get("volcano") and data["volcano"]["zero_p_count"]:
        items.append("Recorded zero p-values are retained in tables; only plotted -log10 values are clipped to 300.")
    if data.get("comparison"):items.extend(data["comparison"]["warnings"])
    if data.get("network"):
        items.append(data["network"]["description"])
        items.append("Network model SHA-256: "+data["network"]["model_sha256"])
        if data["network"]["reference_only"]:items.append("Reference only: no activity overlay because the run model identity is unknown.")
    return items

def render_images(run,data,fmt="png"):
    images={}
    with LOCK:
        for name,payload in data.items():
            if payload is None:continue
            fig=figure(name,payload,run)
            try:
                b=io.BytesIO();fig.savefig(b,format=fmt,dpi=150,facecolor="white",bbox_inches="tight")
                images[name]=b.getvalue()
            finally:plt.close(fig)
    return images

def _safe_text(value):return html.escape(str(value),quote=True)

def html_report(run,data,options,destination):
    images=render_images(run,data)
    rows="".join(f"<tr><th>{_safe_text(k)}</th><td>{_safe_text(v)}</td></tr>" for k,v in metadata(run,options).items())
    cautions="".join("<li>"+_safe_text(n)+"</li>" for n in notes(run,data))
    charts="".join(f'<section><img alt="{_safe_text(name)} chart" src="data:image/png;base64,{base64.b64encode(blob).decode("ascii")}"></section>'
                   for name,blob in images.items())
    source="".join(f"<li><code>{_safe_text(k)}: {_safe_text(v)}</code></li>" for k,v in run.source_files.items())
    body=f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>iMAT-Extended analysis report</title><style>
body{{font:16px system-ui,sans-serif;margin:0;background:#eef3f5;color:#142836}}main{{max-width:1060px;margin:auto;padding:32px}}h1{{font-size:30px}}
section{{background:#fff;padding:20px;margin:18px 0;border:1px solid #d3dde2;border-radius:12px}}table{{border-collapse:collapse;width:100%}}th,td{{text-align:left;border-bottom:1px solid #d3dde2;padding:8px;overflow-wrap:anywhere}}th{{width:42%;color:#2f7181}}img{{display:block;max-width:100%;margin:auto}}code{{overflow-wrap:anywhere}}@media print{{body{{background:white}}section{{break-inside:avoid}}}}
</style><main><h1>iMAT-Extended analysis report</h1><p>{_safe_text(run.label)} · {_safe_text(datetime.now(timezone.utc).isoformat(timespec="seconds"))}</p>
<section><h2>Analysis dashboard</h2><table>{rows}</table></section><section><h2>Interpretation and limitations</h2><ul>{cautions}</ul></section>{charts}<section><h2>Recorded source SHA-256</h2><ul>{source}</ul></section></main></html>"""
    Path(destination).write_text(body,encoding="utf-8")

def pdf_report(run,data,options,destination):
    with LOCK, PdfPages(destination) as pdf:
        fig=plt.figure(figsize=(8.27,11.69))
        fig.text(.07,.95,"iMAT-Extended analysis report",fontsize=21,fontweight="bold",color=TEXT)
        y=.91
        for key,value in metadata(run,options).items():
            val=str(value);lines=textwrap.wrap(f"{key}: {val}",100) or [""]
            for line in lines:
                fig.text(.07,y,line,fontsize=9,color=TEXT);y-=.022
        fig.text(.07,y-.015,"Interpretation and limitations",fontsize=12,fontweight="bold");y-=.048
        for note in notes(run,data):
            for line in textwrap.wrap("• "+note,105):
                if y<.06:
                    pdf.savefig(fig);plt.close(fig);fig=plt.figure(figsize=(8.27,11.69));y=.94
                fig.text(.07,y,line,fontsize=8.5,color=TEXT);y-=.017
        pdf.savefig(fig);plt.close(fig)
        for name,payload in data.items():
            if payload is None:continue
            fig=figure(name,payload,run)
            try:pdf.savefig(fig,bbox_inches="tight")
            finally:plt.close(fig)
        fig=plt.figure(figsize=(8.27,11.69));fig.text(.07,.94,"Recorded source SHA-256",fontsize=14,fontweight="bold")
        y=.9
        for key,sha in run.source_files.items():
            fig.text(.07,y,key,fontsize=9);fig.text(.07,y-.019,sha,fontsize=8,family="monospace");y-=.05
        pdf.savefig(fig);plt.close(fig)

def excel_report(run,data,options,destination):
    try:from openpyxl import Workbook
    except ImportError as exc:raise ValueError("Excel export requires openpyxl from Phase 2.") from exc
    from openpyxl.cell import WriteOnlyCell
    book=Workbook(write_only=True)
    def sheet(name,header,rows):
        ws=book.create_sheet(name)
        def safe(value):
            if isinstance(value,np.generic):value=value.item()
            if value is None or (isinstance(value,float) and not np.isfinite(value)): return None
            if isinstance(value,str):
                cell=WriteOnlyCell(ws,value=value[:32767]);cell.data_type="s";return cell
            return value
        ws.append([safe(x) for x in header])
        for row in rows:ws.append([safe(x) for x in row])
    sheet("Summary",["Field","Value"],metadata(run,options).items())
    sheet("Notes",["Interpretation"],[[x] for x in notes(run,data)])
    sheet("Source SHA256",["Relative file","SHA-256"],run.source_files.items())
    for key,rows in (("Activity",data["activity"]),("PCA",data["pca"]["points"])):
        if rows:sheet(key,list(rows[0]),([r[k] for k in rows[0]] for r in rows))
    hm=data["heatmap"]
    sheet("Heatmap displayed",["Reaction",*hm["samples"]],([r,*v] for r,v in zip(hm["reactions"],hm["values"])))
    if run.fisher is not None:sheet("Fisher recorded",list(run.fisher.columns),run.fisher.itertuples(index=False,name=None))
    if run.reporter is not None:sheet("Pathways recorded",list(run.reporter.columns),run.reporter.itertuples(index=False,name=None))
    if data.get("comparison"):
        rows=data["comparison"]["rows"];sheet("Comparison",list(rows[0]),([r[k] for k in rows[0]] for r in rows))
    if data.get("network") and data["network"]["details"]:
        rows=data["network"]["details"];sheet("Network participants",list(rows[0]),([r[k] for k in rows[0]] for r in rows))
    book.save(destination)

def export(run,destination,kind="html",options=None,comparison=None,network_data=None):
    options=options or settings(run)
    data=snapshot(run,options,comparison,network_data)
    path=Path(destination);path.parent.mkdir(parents=True,exist_ok=True)
    fd,temp=tempfile.mkstemp(prefix=".phase3_",suffix=path.suffix,dir=path.parent);os.close(fd)
    try:
        if kind=="html":html_report(run,data,options,temp)
        elif kind=="pdf":pdf_report(run,data,options,temp)
        elif kind=="xlsx":excel_report(run,data,options,temp)
        elif kind=="figures":
            with zipfile.ZipFile(temp,"w",zipfile.ZIP_DEFLATED) as archive:
                for fmt in ("png","svg"):
                    for name,blob in render_images(run,data,fmt).items():archive.writestr(f"{name}.{fmt}",blob)
                archive.writestr("report_metadata.json",json.dumps({"summary":metadata(run,options),"notes":notes(run,data),"sources":run.source_files},indent=2,ensure_ascii=False))
        else:raise ValueError("Unknown report type.")
        os.replace(temp,path)
    finally:Path(temp).unlink(missing_ok=True)
    return path

def automatic_report(entry):
    root=Path(entry["path"]).resolve()
    directory=root/"phase3_reports"
    if directory.exists() and not directory.resolve().is_relative_to(root):raise ValueError("Report folder points outside run.")
    path=directory/"analysis_report.html"
    if path.exists():
        if not path.resolve().is_relative_to(root):raise ValueError("Report path points outside run.")
        return path
    run=load_run(entry)
    return export(run,path,"html")
