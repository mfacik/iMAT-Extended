"""Phase 3 result explorer. Loads only when the user opens the dashboard."""
from __future__ import annotations

from pathlib import Path
from uuid import uuid4
from nicegui import run, ui

from app_paths import CACHE
from gui.backend import core, RESULTS_ROOT
from gui.jobs import JOBS
from user_preferences import load as preferences

from phase3_analysis import (activity, compare, heatmap, load_run, pathway, pca,
                             subsystem_activity, volcano)
from phase3_network import load_model,network,DEFAULT_SHA
from phase3_reports import export,settings,metadata
from model_source import DEFAULT_MODEL

COLORS=["#2f7181","#c4683d"]
D={"backgroundColor":"transparent","tooltip":{"trigger":"item","renderMode":"richText"}}

def language(en,tr):return tr if preferences().get("language")=="tr" else en

def chart(options,height="h-96"):
    ui.echart({**D,**options}).classes(f"w-full {height}")

def mini_table(rows,columns=None):
    if not rows:return
    keys=columns or list(rows[0])
    cols=[{"name":k,"label":k.replace("_"," ").capitalize(),"field":k,"sortable":True,"align":"left"} for k in keys]
    ui.table(columns=cols,rows=[{"row_id":i,**r} for i,r in enumerate(rows)],row_key="row_id",pagination=10).classes("w-full")

def activity_chart(data,r):
    chart({"grid":{"left":65,"right":22,"bottom":95,"top":25},"xAxis":{"type":"category","data":[x["sample"] for x in data],"axisLabel":{"rotate":55}},
           "yAxis":{"type":"value","name":language("Active reactions","Aktif reaksiyon")},
           "dataZoom":[{"type":"inside","xAxisIndex":0},{"type":"slider","xAxisIndex":0,"bottom":5}],
           "series":[{"type":"bar","data":[{"value":x["active"],"name":x["sample"],"itemStyle":{"color":COLORS[0] if x["group"]==r.control else COLORS[1]}} for x in data]}]})

def pca_chart(data,r):
    if not data["points"]:
        ui.label(data["message"]).classes("t-body");return
    chart({"color":COLORS,"legend":{"top":0},"grid":{"left":62,"right":38,"top":45,"bottom":55},
           "xAxis":{"type":"value","name":f'PC1 ({data["variance"][0]:.1f}%)',"nameLocation":"middle","nameGap":30},
           "yAxis":{"type":"value","name":f'PC2 ({data["variance"][1]:.1f}%)',"nameLocation":"middle","nameGap":48},
           "series":[{"name":g,"type":"scatter","symbolSize":13,"data":[{"name":v["sample"],"value":[v["pc1"],v["pc2"]]} for v in data["points"] if v["group"]==g]} for g in (r.control,r.case)]})
    ui.label(language("Centered, unscaled binary reaction activity. Exploratory; separation is not a significance test.","Merkezlenmiş, ölçeklenmemiş ikili reaksiyon aktivitesi. Keşifseldir; grup ayrımı anlamlılık testi değildir.")).classes("t-small")

def heatmap_chart(data):
    if not data["reactions"]:
        ui.label(language("No reactions in this selection.","Bu seçimde reaksiyon yok."));return
    vals=[[j,i,v] for i,row in enumerate(data["values"]) for j,v in enumerate(row)]
    chart({"grid":{"left":115,"right":25,"top":28,"bottom":100},
           "xAxis":{"type":"category","data":[f"{s} ({g})" for s,g in zip(data["samples"],data["groups"])],"axisLabel":{"rotate":50}},
           "yAxis":{"type":"category","data":data["reactions"],"inverse":True},
           "visualMap":{"type":"piecewise","pieces":[{"value":0,"label":"Inactive / 0","color":"#dde4e8"},{"value":1,"label":"Active / 1","color":"#2f7181"}],"orient":"horizontal","top":0,"right":10},
           "dataZoom":[{"type":"inside","xAxisIndex":0},{"type":"slider","xAxisIndex":0,"bottom":4},{"type":"inside","yAxisIndex":0}],
           "series":[{"type":"heatmap","data":vals,"emphasis":{"itemStyle":{"borderColor":"#c4683d","borderWidth":1}}}]},
          "h-[600px]")
    ui.label(f'{len(data["reactions"])} / {data["eligible_reactions"]} reactions · {len(data["samples"])} / {data["total_samples"]} samples').classes("t-small")
    if len(data["samples"])<data["total_samples"]:
        ui.label(language("At most 100 samples are shown, proportionally selected from the start of each group; PCA uses all eligible samples.","Her grubun başından orantılı seçilmiş en fazla 100 örnek gösterilir; PCA uygun tüm örnekleri kullanır.")).classes("t-small")

def volcano_chart(data):
    series=[]
    for label,color,cond in (("Case higher","#c4683d",lambda p:p["significant"] and p["effect"]>0),
                             ("Control higher","#2f7181",lambda p:p["significant"] and p["effect"]<0),
                             ("Other","#88959b",lambda p:not p["significant"] or p["effect"]==0)):
        pts=[{"name":p["reaction"],"value":[p["effect"],p["neglog"],p["p"]]} for p in data["points"] if cond(p)]
        series.append({"name":label,"type":"scatter","symbolSize":7,"itemStyle":{"color":color,"opacity":.65},"data":pts,
                       "dimensions":["Activity difference","-log10 p","Recorded p"]})
    series[-1]["markLine"]={"silent":True,"symbol":"none","data":[{"yAxis":1.30103},{"xAxis":0}]}
    chart({"legend":{"top":0},"grid":{"left":65,"right":26,"top":42,"bottom":55},
           "xAxis":{"type":"value","min":-1,"max":1,"name":"Case − control activity fraction","nameLocation":"middle","nameGap":32},
           "yAxis":{"type":"value","name":f'-log10 {data["mode"]} p'},
           "dataZoom":[{"type":"inside","xAxisIndex":0},{"type":"inside","yAxisIndex":0}],"series":series})
    ui.label(language("Activity fraction difference, not log fold change. P-values come from the recorded Fisher table.","Aktivite oranı farkı; log kat değişimi değildir. P-değerleri kayıtlı Fisher tablosundandır.")).classes("t-small")

def pathway_chart(data):
    if not data["rows"]:
        ui.label(language("No defined pathway p-values.","Tanımlı yolak p-değeri yok."));return
    rows=list(reversed(data["rows"]))
    chart({"grid":{"left":200,"right":28,"top":22,"bottom":40},
           "xAxis":{"type":"value","name":f'-log10 {data["mode"]} p'},
           "yAxis":{"type":"category","data":[r["subsystem"] for r in rows],"axisLabel":{"width":180,"overflow":"truncate"}},
           "series":[{"type":"bar","data":[{"name":r["subsystem"],"value":r["neglog"],"itemStyle":{"color":COLORS[1] if r["significant"] else "#88959b"}} for r in rows],
                      "markLine":{"silent":True,"symbol":"none","data":[{"xAxis":1.30103}]}}]},"h-[480px]")
    ui.label(f'{data["defined"]} defined · {data["undefined"]} undefined · {data["total"]} total').classes("t-small")
    mini_table(data["rows"],["subsystem","reaction_count","p","significant"])

def network_chart(data):
    nodes=[]
    for n in data["nodes"]:
        is_rxn=n["category"]==0
        effect=n.get("effect")
        color=("#77858f" if effect is None or effect==0 else COLORS[1] if effect>0 else COLORS[0]) if is_rxn else "#a7c1c5"
        name=n["name"] if is_rxn else f'{n["name"]} [{n.get("compartment","")}]'
        nodes.append({"id":n["id"],"name":name,"category":n["category"],"value":f'{n["description"]}'+(f' · Δ activity {effect:+.3f}' if effect is not None else ""),
                      "symbol":"roundRect" if is_rxn else "circle","symbolSize":38 if n.get("focus") else 25 if is_rxn else 14,
                      "itemStyle":{"color":color,"borderWidth":3 if n.get("focus") else 0,"borderColor":"#e3b95e"},
                      "label":{"show":is_rxn,"position":"right"}})
    links=[{"source":x["source"],"target":x["target"],"value":str(x["coefficient"] or "not recorded"),
            "lineStyle":{"type":"dashed" if x["reversible"] in ("true","1") else "solid"}} for x in data["links"]]
    chart({"tooltip":{"trigger":"item","renderMode":"richText"},"legend":{"top":0},
           "series":[{"type":"graph","layout":"force","roam":True,"draggable":True,"data":nodes,"links":links,
                      "categories":[{"name":"Reaction"},{"name":"Metabolite"}],
                      "force":{"repulsion":150,"edgeLength":[45,120],"gravity":.08},
                      "edgeSymbol":["none","arrow"],"edgeSymbolSize":7,"lineStyle":{"color":"#87989f","opacity":.7},
                      "emphasis":{"focus":"adjacency","label":{"show":True}}}]},"h-[620px]")
    ui.label(data["description"]).classes("t-small")
    ui.label(f'{data["shown_neighbours"]} / {data["available_neighbours"]} neighbouring reactions · SHA-256 {data["model_sha256"][:16]}…').classes("t-small")
    mini_table(data["details"],["reaction","side","metabolite","name","compartment","coefficient","reversible","control_fraction","case_fraction"])

def compare_chart(data):
    rows=data["rows"]
    chart({"legend":{"top":0},"color":COLORS[::-1],"grid":{"left":65,"right":25,"top":40,"bottom":95},
           "xAxis":{"type":"category","data":[r["sample"] for r in rows],"axisLabel":{"rotate":55}},
           "yAxis":{"type":"value","name":"Shared reactions"},
           "dataZoom":[{"type":"inside","xAxisIndex":0},{"type":"slider","xAxisIndex":0,"bottom":4}],
           "series":[{"name":"Gained in B","type":"bar","stack":"change","data":[r["gained"] for r in rows]},
                     {"name":"Lost in B","type":"bar","stack":"change","data":[-r["lost"] for r in rows]}]})
    ui.label(f'{data["a"]} → {data["b"]} · {data["shared_samples"]} shared samples · {data["shared_reactions"]} shared reactions').classes("t-small")
    for warning in data["warnings"]:ui.label(warning).classes("t-small")
    mini_table(rows)

def panel(entry):
    if not entry.get("complete") or entry.get("status","complete")!="complete":return
    with ui.expansion(language("Analysis dashboard & visualization","Analiz paneli ve görselleştirme"),icon="insights").classes("w-full panel panel-tight"):
        ui.label(language("Explore recorded results without rerunning iMAT.","iMAT'i yeniden çalıştırmadan kayıtlı sonuçları inceleyin.")).classes("t-small")
        content=ui.column().classes("w-full gap-4")
        async def start():
            opener.disable()
            try:
                recorded=await run.io_bound(load_run,entry)
            except Exception as exc:
                ui.notify(str(exc),type="negative");opener.enable();return
            with content:
                dashboard(recorded)
            opener.set_visibility(False)
        opener=ui.button(language("Open analysis dashboard","Analiz panelini aç"),icon="dashboard",on_click=start).props("outline")

def dashboard(r):
    info=metadata(r,settings(r))
    with ui.row().classes("w-full gap-3 flex-wrap"):
        for label,value in ((language("Reactions","Reaksiyon"),len(r.matrix)),
                            (f"{r.control}",int(r.control_mask.sum())),
                            (f"{r.case}",int(r.case_mask.sum())),
                            (language("Raw Fisher p < 0.05","Ham Fisher p < 0.05"),info.get("Fisher raw p < 0.05","—")),
                            (language("BH Fisher p < 0.05","BH Fisher p < 0.05"),info.get("Fisher BH p < 0.05","—")),
                            (language("Reporter corrected p < 0.05","Reporter düzeltilmiş p < 0.05"),info.get("Reporter corrected p < 0.05","—"))):
            with ui.card().classes("min-w-[140px] flex-1"):
                ui.label(str(value)).classes("t-h2");ui.label(label).classes("t-small")
    ui.label(f'{r.solver} · {r.kind} · {language("Recorded selection","Kayıtlı seçim")}: {r.reaction_filter.upper()}').classes("t-body")
    ui.label(f'{language("Mean active reactions","Ortalama aktif reaksiyon")}: {r.control} {info["Mean active reactions (control)"]:.1f} · {r.case} {info["Mean active reactions (case)"]:.1f}').classes("t-small")
    for warning in r.warnings:ui.label(warning).classes("t-small")
    state={"comparison":None,"model":None,"network":None}
    opt=settings(r,reaction_p=r.reaction_filter)
    choices={"activity":language("Sample activity","Örnek aktivitesi"),"pca":"PCA",
             "heatmap":language("Reaction heatmap","Reaksiyon ısı haritası"),
             "volcano":language("Reaction contrast","Reaksiyon karşılaştırması"),
             "pathway":language("Pathways","Yolaklar"),"network":language("Metabolic network","Metabolik ağ"),
             "compare":language("Compare runs","Analizleri karşılaştır")}
    with ui.row().classes("w-full gap-3 items-center"):
        select=ui.select(choices,value="activity",label=language("Visualization","Görselleştirme")).classes("w-full")
    area=ui.column().classes("w-full gap-3")
    async def update_chart():
        area.clear()
        name=select.value
        with area:
            if name=="activity":activity_chart(activity(r),r)
            elif name=="pca":
                try:pca_chart(await run.io_bound(pca,r),r)
                except Exception as exc:ui.label(str(exc))
            elif name=="heatmap":
                heatmap_controls(r,opt)
            elif name=="volcano":
                volcano_controls(r,opt)
            elif name=="pathway":
                pathway_controls(r,opt)
            elif name=="network":
                network_controls(r,state)
            elif name=="compare":
                comparison_controls(r,state)
    select.on_value_change(lambda _:update_chart())
    ui.timer(.01,update_chart,once=True)
    with ui.expansion(language("Automated reports & figure export","Otomatik raporlar ve grafik dışa aktarma"),icon="description",value=True).classes("w-full"):
        ui.label(language("An HTML report is generated automatically after successful real analyses. Export the current chart settings and any loaded comparison or network below.",
                          "Başarılı gerçek analizlerden sonra HTML raporu otomatik oluşturulur. Geçerli grafik ayarlarını ve yüklenen analiz karşılaştırmasını veya ağı aşağıdan dışa aktarın.")).classes("t-small")
        auto=r.root/"phase3_reports"/"analysis_report.html"
        if auto.is_file() and auto.resolve().is_relative_to(r.root):
            ui.button(language("Download automatic HTML","Otomatik HTML indir"),icon="download",on_click=lambda:ui.download.file(auto)).props("outline")
        async def download(kind,extension):
            if JOBS.busy:
                ui.notify(language("Wait until the current analysis finishes.","Devam eden analizin tamamlanmasını bekleyin."),type="warning");return
            message=ui.notification(language("Generating report…","Rapor hazırlanıyor…"),timeout=None,spinner=True)
            try:
                destination=CACHE/"phase3_exports"/uuid4().hex/f"{r.name}_phase3.{extension}"
                result=await run.io_bound(lambda:export(r,destination,kind,dict(opt),state["comparison"],state["network"]))
                ui.download.file(result)
            except Exception as exc:ui.notify(str(exc),type="negative")
            finally:message.dismiss()
        with ui.row().classes("gap-2 flex-wrap"):
            for kind,extension,title in (("html","html","HTML"),("pdf","pdf","PDF"),("xlsx","xlsx","Excel (.xlsx)"),("figures","zip","PNG / SVG ZIP")):
                ui.button(title,icon="download",on_click=lambda k=kind,e=extension:download(k,e)).props("outline")

def heatmap_controls(r,opt):
    subs=[""]
    if r.subsystems is not None:subs+=sorted(set(r.subsystems.SUBSYSTEM)-{""})
    with ui.row().classes("w-full gap-2 flex-wrap"):
        modes={"variance":"Variance","raw":"Raw Fisher p","bh":"BH Fisher p","effect":"Absolute activity difference"}
        if r.fisher is None:modes={"variance":"Variance"}
        rank=ui.select(modes,value=opt["rank"],label="Ranking").classes("min-w-[180px]")
        count=ui.select([20,40,60,100],value=opt["top"],label="Reactions").classes("w-36")
        sub=ui.select({s:s or "All subsystems" for s in subs},value=opt.get("subsystem",""),label="Subsystem",with_input=True).classes("flex-1")
    figure=ui.column().classes("w-full")
    async def draw():
        opt.update(rank=rank.value,top=count.value,subsystem=sub.value or "")
        figure.clear()
        try:
            data=await run.io_bound(lambda:heatmap(r,opt["top"],opt["rank"],opt["subsystem"]))
            with figure:heatmap_chart(data)
        except Exception as exc:
            with figure:ui.label(str(exc))
    ui.button(language("Apply heatmap settings","Isı haritası ayarlarını uygula"),on_click=draw).props("outline")
    ui.timer(.01,draw,once=True)

def volcano_controls(r,opt):
    if r.fisher is None:ui.label("No recorded Fisher table.");return
    mode=ui.select({"raw":"Raw Fisher p","bh":"BH-adjusted Fisher p"},value=opt["reaction_p"],label="P-value")
    figure=ui.column().classes("w-full")
    def draw():
        opt["reaction_p"]=mode.value
        figure.clear()
        with figure:volcano_chart(volcano(r,mode.value))
    mode.on_value_change(lambda _:draw());draw()

def pathway_controls(r,opt):
    if r.reporter is None:ui.label("No recorded pathway table.");return
    choices={"corrected":"Reporter corrected p"}
    if "reporter_p_adjusted_bh" in r.reporter:choices["bh"]="BH-adjusted reporter p"
    mode=ui.select(choices,value=opt["pathway_p"],label="P-value")
    figure=ui.column().classes("w-full")
    def draw():
        opt["pathway_p"]=mode.value
        figure.clear()
        with figure:pathway_chart(pathway(r,mode.value))
    mode.on_value_change(lambda _:draw());draw()

def network_controls(r,state):
    ui.label(language("SBML reaction-to-metabolite topology, not a flux map.","SBML reaksiyon-metabolit topolojisidir; akış haritası değildir.")).classes("t-small")
    model_info=r.info.get("model") if isinstance(r.info.get("model"),dict) else {}
    initial=str(model_info.get("path") or DEFAULT_MODEL)
    path=ui.input(language("SBML file path","SBML dosya yolu"),value=initial).classes("w-full")
    reference=ui.checkbox(language("For older runs, show the verified reference only (no activity overlay)","Eski analizlerde yalnızca doğrulanmış referansı göster (aktivite katmanı yok)"),value=False)
    reference.set_visibility(not bool(r.model_identity))
    reaction=ui.input(language("Reaction ID","Reaksiyon kimliği"),value=str(r.matrix.index[0])).classes("w-full")
    neighbours=ui.select([0,3,5,10,15],value=0,label=language("Maximum neighbouring reactions","En fazla komşu reaksiyon")).classes("w-full")
    figure=ui.column().classes("w-full")
    async def draw():
        button.disable();figure.clear();state["network"]=None
        try:
            selected_path=Path(path.value.strip().strip('"')).expanduser()
            cache_key=(str(selected_path.resolve()),selected_path.stat().st_size,selected_path.stat().st_mtime_ns,reference.value)
            if state.get("model_key")!=cache_key:
                state["model"]=await run.io_bound(lambda:load_model(selected_path,r,allow_reference=reference.value))
                state["model_key"]=cache_key
            data=await run.io_bound(lambda:network(state["model"],r,reaction.value.strip(),neighbours.value))
            state["network"]=data
            with figure:
                if data["reference_only"]:ui.label(language("REFERENCE ONLY — model identity not recorded; activity overlay disabled.","YALNIZCA REFERANS — model kimliği kayıtlı değil; aktivite katmanı kapalı.")).classes("t-body")
                network_chart(data)
        except Exception as exc:
            with figure:ui.label(str(exc)).classes("t-body")
        finally:button.enable()
    button=ui.button(language("Load network","Ağı yükle"),icon="hub",on_click=draw).props("outline")

def comparison_controls(r,state):
    ui.label(language("Compare matching sample and reaction IDs. Descriptive only.","Ortak örnek ve reaksiyon kimliklerini karşılaştırır. Yalnızca betimleyicidir.")).classes("t-small")
    selector=ui.select({},label=language("Run B","Analiz B")).classes("w-full")
    figure=ui.column().classes("w-full")
    entries={}
    async def list_entries():
        try:
            root=r.root.parent.parent if "example_results" in r.root.parts else RESULTS_ROOT
            candidates=await run.io_bound(core.list_runs,root)
            for row in candidates:
                if row.get("complete") and Path(row["path"]).resolve()!=r.root:
                    entries[str(Path(row["path"]).resolve())]=row
            selector.set_options({k:f'{v["kind"]}/{Path(k).name} · {v.get("solver") or "?"} · {v.get("case_label") or "?"} vs {v.get("control_label") or "?"}' for k,v in entries.items()})
        except Exception as exc:ui.notify(str(exc),type="warning")
    async def draw():
        if selector.value not in entries:ui.notify("Select a completed run.",type="warning");return
        button.disable();figure.clear()
        try:
            b=await run.io_bound(load_run,entries[selector.value])
            data=await run.io_bound(compare,r,b);state["comparison"]=data
            with figure:compare_chart(data)
        except Exception as exc:
            state["comparison"]=None
            with figure:ui.label(str(exc))
        finally:button.enable()
    button=ui.button(language("Compare completed runs","Tamamlanan analizleri karşılaştır"),on_click=draw).props("outline")
    ui.timer(.01,list_entries,once=True)
