"""Lazy purpose-based navigation over the existing scientific dashboards."""
from nicegui import ui, run
from gui.research_catalog import BY_KEY, CATEGORIES, NEEDS, choices
from gui.phase3 import language
from phase3_analysis import load_run


def open_module(recorded, item):
    # Import only on demand. Existing callbacks, worker IDs and result locations stay intact.
    if item.engine == "phase3":
        from gui.phase3 import dashboard
        dashboard(recorded)
    elif item.engine == "phase4":
        from gui.science import dashboard
        dashboard(recorded, fixed_mode=item.mode)
    elif item.engine == "phase5":
        from gui.phase5 import dashboard
        dashboard(recorded, fixed_mode=item.mode)
    elif item.engine == "phase6":
        from gui.phase67 import phase6
        phase6(recorded, fixed_mode=item.mode)
    elif item.engine == "phase7":
        from gui.phase67 import phase7
        phase7(recorded)
    elif item.engine == "phase8":
        from gui.phase89 import dashboard
        dashboard(recorded, fixed_mode=item.mode)
    else:
        raise ValueError("Unknown module engine: " + item.engine)


def panel(entry):
    if not entry.get("complete") or entry.get("status", "complete") != "complete":
        return
    with ui.expansion(language("Research workspace", "Araştırma çalışma alanı"),
                      icon="science", value=False).classes("w-full panel panel-tight"):
        ui.label(language(
            "Your completed iMAT analysis is the starting point. Choose a research question; optional extensions operate on separate outputs.",
            "Başlangıç noktanız tamamlanmış iMAT analizidir. Araştırma amacınızı seçin; isteğe bağlı uzantılar ayrı çıktılar üretir."
        )).classes("t-body whitespace-normal")
        body = ui.column().classes("w-full gap-4")
        async def start():
            button.disable()
            try:
                r = await run.io_bound(load_run, entry)
                with body:
                    dashboard(r)
                button.set_visibility(False)
            except Exception as exc:
                body.clear()
                ui.notify(str(exc), type="negative")
                button.enable()
        button = ui.button(language("Open research workspace", "Araştırma alanını aç"),
                           on_click=start, icon="science").props("outline")


def dashboard(r):
    """One loaded run per workspace and one visible tool at a time; forms/results cached lazily."""
    from gui.jobs import JOBS
    from science_runtime import busy
    mock = r.solver.upper() == "MOCK"
    ui.label(f"{r.label} · {len(r.matrix.columns)} samples · {r.solver}").classes("t-h3")
    ui.label(language("Source results remain unchanged. No analysis runs until you launch it.",
                      "Kaynak sonuçlar değişmez. Siz başlatmadan analiz çalışmaz.")).classes("t-small")
    if mock:
        ui.label(language("MOCK run: visualization only; scientific analysis needs a real solved run.",
                          "MOCK analiz: yalnızca görselleştirme; bilimsel analiz gerçek çözümlenmiş kayıt gerektirir.")).classes("t-body")
    elif not r.model_identity:
        ui.label(language("Legacy run without recorded model identity. Personalized operations require a verified recorded model; generic reference QA requires explicit consent.",
                          "Model kimliği kaydedilmemiş eski analiz. Kişiselleştirilmiş işlemler doğrulanmış kayıtlı model ister; genel referans kontrolü açık onay gerektirir.")).classes("t-body")
    advanced = ui.switch(language("Show advanced & experimental tools", "İleri ve deneysel araçları göster"), value=False)
    if mock:
        advanced.set_visibility(False)
    ui.label(language("Guided view shows common tools; switch on to reveal the full catalog, including specialized evidence and experimental methods.",
                      "Sade görünüm yaygın araçları gösterir; tüm uzmanlık ve deneysel araçlar için anahtarı açın.")).classes("t-small")
    group_options = {k: language(v[0], v[1]) for k, v in CATEGORIES.items() if not mock or k == "results"}
    group = ui.select(group_options, label=language("Research goal", "Araştırma amacı"), value="results").classes("w-full")
    group_help = ui.label("").classes("t-small whitespace-normal")
    module = ui.select({}, label=language("Analysis / method", "Analiz / yöntem"), with_input=True).classes("w-full")
    detail = ui.column().classes("w-full gap-1 rounded p-3").style("background:var(--sunken,#eaf0f2);color:var(--ink,#142836)")
    cache = {}
    def describe():
        detail.clear()
        item = BY_KEY.get(module.value)
        if not item:
            with detail:
                ui.label(language("Enable advanced tools to see specialist options.", "Uzmanlık seçenekleri için ileri araçları açın."))
            launch.disable()
            return
        launch.enable()
        with detail:
            ui.label(language(item.description, item.description_tr)).classes("text-sm whitespace-normal")
            ui.label(language("Required input: ", "Gerekli girdi: ") + language(*NEEDS[item.needs])).classes("text-sm whitespace-normal")
            if item.level == "experimental":
                ui.label(language("Experimental method — interpret cautiously; not full biological validation.",
                                  "Deneysel yöntem — dikkatli yorumlayın; tam biyolojik doğrulama değildir.")).classes("text-sm text-orange-800")
    def filter_tools():
        v = CATEGORIES[group.value]
        group_help.set_text(language(v[2], v[3]))
        allowed = choices(group.value, bool(advanced.value), mock)
        options = {m.key: language(m.name, m.tr) + (language(" · Experimental", " · Deneysel") if m.level == "experimental" else "") for m in allowed}
        # Retain the current selection only when it belongs to the filtered list.
        selected = module.value if module.value in options else next(iter(options), None)
        module.set_options(options, value=selected)
        describe()
    def activate():
        item = BY_KEY.get(module.value)
        if not item:
            return
        if busy() or JOBS.busy:
            ui.notify(language("Wait for the active analysis to finish before switching tools.",
                               "Araç değiştirmeden önce devam eden analizin bitmesini bekleyin."), type="warning")
            return
        if item.key not in cache:
            with area:
                pane = ui.column().classes("w-full gap-3")
                try:
                    with pane:
                        open_module(r, item)
                except Exception as exc:
                    pane.delete()
                    ui.notify(str(exc), type="negative")
                    return
            cache[item.key] = pane
        for key, pane in cache.items():
            pane.set_visibility(key == item.key)
        current_label.set_text(language("Open tool: ", "Açık araç: ") + language(item.name, item.tr))
    # Controls are created before any value-change handler uses them.
    with ui.row().classes("w-full items-center gap-2"):
        launch = ui.button(language("Open selected method", "Seçilen yöntemi aç"), on_click=activate, icon="arrow_forward")
        ui.label(language("Previously opened forms and results stay available in this workspace.",
                          "Daha önce açılmış formlar ve sonuçlar bu çalışma alanında korunur.")).classes("t-small")
    current_label = ui.label("").classes("t-h3 whitespace-normal")
    area = ui.column().classes("w-full gap-3")
    group.on_value_change(lambda _: filter_tools())
    advanced.on_value_change(lambda _: filter_tools())
    module.on_value_change(lambda _: describe())
    filter_tools()
