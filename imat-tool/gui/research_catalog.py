"""Presentation-only registry. Stable engine/mode IDs remain unchanged."""
from dataclasses import dataclass

@dataclass(frozen=True)
class Module:
    engine: str
    mode: str
    category: str
    name: str
    tr: str
    description: str
    description_tr: str
    level: str = "standard"
    needs: str = "run"

    @property
    def key(self):
        return f"{self.engine}:{self.mode}"

CATEGORIES = {
    "results": ("Explore results", "Sonuçları incele", "Compare recorded reaction activity and pathways.", "Kayıtlı reaksiyon aktivitelerini ve yolakları karşılaştır."),
    "simulation": ("Simulate metabolism", "Metabolik simülasyon", "Evaluate feasible fluxes, environmental constraints and metabolic tasks.", "Fizibil akışları, ortam kısıtlarını ve metabolik görevleri incele."),
    "perturbation": ("Investigate perturbations", "Pertürbasyonları incele", "Test defined gene/reaction changes in separate model scenarios.", "Belirli gen/reaksiyon değişikliklerini ayrı model senaryolarında test et."),
    "validation": ("Validate models & methods", "Model ve yöntem doğrulama", "Check model quality, robustness, solver performance and external evidence.", "Model kalitesini, dayanıklılığı, çözücü performansını ve dış kanıtı değerlendir."),
    "evidence": ("Integrate additional evidence", "Ek kanıtları birleştir", "Use prepared gene, protein, metabolite or tissue tables; not raw sequencing or mass spectra.", "Hazırlanmış gen, protein, metabolit veya doku tablolarını kullan; ham dizileme veya kütle spektrumlarını değil."),
    "automation": ("Automate & reproduce", "Otomasyon ve tekrarlanabilirlik", "Batch independent experiments, sweep parameters and export portable plans.", "Bağımsız deneyleri toplu çalıştır, parametreleri tara ve taşınabilir plan oluştur."),
}
NEEDS = {
    "run": ("Completed iMAT run; no new input table.", "Tamamlanmış iMAT analizi; ek girdi tablosu gerekmez."),
    "model": ("Completed run and its original SBML model. Reference template is a generic QA model, not personalized.", "Tamamlanmış analiz ve özgün SBML modeli. Referans şablonu genel kontrol içindir; kişiselleştirilmiş değildir."),
    "sample": ("Verified original SBML and a recorded sample with required replay/model artifacts.", "Doğrulanmış özgün SBML ve gerekli model/tekrar çözüm kayıtlarına sahip örnek."),
    "scenario": ("Verified model and explicitly justified objective, constraints or perturbation scenario.", "Doğrulanmış model ve açıkça gerekçelendirilmiş amaç, kısıt veya pertürbasyon senaryosu."),
    "input": ("Prepared additional local input table matching the displayed schema; not raw instrument data.", "Gösterilen şemaya uygun hazırlanmış ek yerel girdi tablosu; ham cihaz verisi değil."),
    "external": ("Independent versioned comparison data or trusted external tool; not supplied by an iMAT run.", "Bağımsız, sürümü belirtilmiş karşılaştırma verisi veya güvenilir dış araç; iMAT analizi bunu sağlamaz."),
    "workflow": ("Completed run, verified SBML and explicit job definitions; extra inputs depend on jobs.", "Tamamlanmış analiz, doğrulanmış SBML ve açık iş tanımları; ek girdiler işe göre değişir."),
}
MODULES = (
    Module("phase3","dashboard","results","Analysis dashboard & visualization","Analiz paneli ve görselleştirme","Explore plots, PCA, heatmaps, reaction networks, run comparisons and reports without solving again.","Yeniden çözüm yapmadan grafik, PCA, ısı haritası, reaksiyon ağı, analiz karşılaştırması ve raporları incele."),
    Module("phase4","consensus","results","Cohort consensus / core network","Kohort konsensüsü / çekirdek ağ","Summarize binary activity frequencies; not a flux-feasible consensus model.","İkili aktivite sıklıklarını özetler; fizibil akış modeli değildir."),
    Module("phase4","differential","results","Advanced differential reaction analysis","Gelişmiş diferansiyel reaksiyon analizi","Compare independent cohorts, matched runs or adjusted analyses. Matching run/covariates are needed for those designs.","Bağımsız kohortları, eşleştirilmiş analizleri veya düzeltilmiş analizleri karşılaştır. Son iki tasarım için ek kayıt/kovaryat gerekir."),
    Module("phase4","pathways","results","Pathway permutation","Yolak permütasyonu","Test activity differences with sample-label permutations; confirm exchangeability only when justified.","Örnek etiketi permütasyonuyla aktivite farkını test et; değiştirilebilirliği yalnızca gerekçen varsa onayla."),
    Module("phase4","metabolites","results","Reporter metabolite analysis","Reporter metabolit analizi","Identify metabolite neighborhoods associated with activity changes, not measured concentrations.","Aktivite değişimiyle ilişkili metabolit komşuluklarını belirler; ölçülmüş konsantrasyon değildir.",needs="model"),
    Module("phase4","fba","simulation","Flux balance analysis (FBA)","Akış denge analizi (FBA)","Optimize an explicitly selected reaction under the original or sample-restricted bounds.","Özgün veya örneğe göre daraltılmış sınırlar altında seçilmiş reaksiyonu optimize et.",needs="model"),
    Module("phase4","fva","simulation","Flux variability analysis (FVA)","Akış değişkenliği analizi (FVA)","Find minimum and maximum possible flux for selected reactions, with optional objective retention.","Seçilen reaksiyonların minimum ve maksimum mümkün akışını bul; amaç korunumu isteğe bağlıdır.",needs="model"),
    Module("phase4","tasks","simulation","Metabolic task validation","Metabolik görev doğrulama","Test defined flux and demand requirements. Feasibility is not experimental evidence.","Tanımlı akış ve talep koşullarını test et; fizibilite deneysel kanıt değildir.",needs="model"),
    Module("phase4","sbml","simulation","Personalized SBML export","Kişiselleştirilmiş SBML dışa aktarımı","Export a separate feasible sample-restricted model. Infeasible drafts are not exported.","Fizibil, örneğe göre kısıtlanmış ayrı model dışa aktarılır; fizibil olmayan taslak aktarılmaz.",needs="sample"),
    Module("phase5","pfba","simulation","Parsimonious FBA (pFBA)","Parsimonious FBA (pFBA)","Retain the primary objective while minimizing total absolute flux.","Birincil amacı koruyarak toplam mutlak akışı en aza indir.",needs="scenario"),
    Module("phase5","environment","simulation","Environment & objective editor","Ortam ve amaç düzenleyicisi","Evaluate explicit nutrient bounds; no physiological medium or biomass objective is assumed.","Açık besin sınırlarını değerlendir; fizyolojik ortam veya biyokütle amacı varsayılmaz.","advanced","scenario"),
    Module("phase5","fba","simulation","Environment-aware FBA","Ortam kısıtlı FBA","Optimize weighted objectives in a defined environment.","Tanımlı ortamda ağırlıklı amaçları optimize et.","advanced","scenario"),
    Module("phase5","fva","simulation","Environment-aware FVA","Ortam kısıtlı FVA","Compute selected flux ranges under edited environmental bounds.","Düzenlenmiş ortam sınırlarında seçilen akış aralıklarını hesapla.","advanced","scenario"),
    Module("phase5","loopless","simulation","Loopless FBA (MILP)","Döngüsüz FBA (MILP)","Apply finite artificial-potential constraints; not physical thermodynamic validation.","Sonlu yapay potansiyel kısıtları uygular; fiziksel termodinamik doğrulama değildir.","advanced","scenario"),
    Module("phase5","sampling","simulation","Flux sampling","Akış örnekleme","Explore model flux distributions; sparse warmup-span sampling is not uniform full-space inference.","Model akış dağılımlarını keşfet; seyrek örnekleme tüm uzayın uniform örneklemesi değildir.","advanced","scenario"),
    Module("phase5","compare","simulation","Flux distribution comparison","Akış dağılımı karşılaştırması","Compare two explicit profiles via pFBA or exploratory sampling.","İki açık ortam profilini pFBA veya keşifsel örnekleme ile karşılaştır.","advanced","scenario"),
    Module("phase4","knockout","perturbation","Gene and reaction knockout","Gen ve reaksiyon knockout","Close selected reactions/genes and compare model objective. Results do not prove therapeutic targets.","Seçili gen/reaksiyonları kapat ve amaç değerini karşılaştır; terapötik hedef kanıtı değildir.",needs="scenario"),
    Module("phase5","moma","perturbation","MOMA (linear / quadratic)","MOMA (lineer / kuadratik)","Minimize deviation from reference flux after perturbation; quadratic mode needs a suitable solver.","Pertürbasyon sonrası referans akıştan sapmayı minimize et; kuadratik mod uygun çözücü ister.","advanced","scenario"),
    Module("phase5","room","perturbation","ROOM","ROOM","Minimize the number of flux changes beyond specified tolerances.","Belirlenen toleransları aşan akış değişikliklerinin sayısını minimize et.","advanced","scenario"),
    Module("phase5","rescue","perturbation","Metabolic rescue & candidate screening","Metabolik kurtarma ve aday taraması","Screen candidates for a defined missing function after establishing baseline and perturbation feasibility.","Başlangıç ve pertürbasyon fizibilitesini belirledikten sonra tanımlı işlev kaybına yönelik aday tara.","advanced","scenario"),
    Module("phase5","gapfill","perturbation","Controlled reference gap-filling","Kontrollü referans gap-filling","Test explicit inactive reference candidates; original model remains untouched.","Açıkça seçilen inaktif referans adaylarını test et; özgün model değişmez.","advanced","scenario"),
    Module("phase4","qc","validation","Automated model QC","Otomatik model kalite kontrolü","Check formula/charge annotations, structural gaps and LP feasibility; not full MEMOTE.","Formül/yük anotasyonu, yapısal boşluklar ve LP fizibilitesi; tam MEMOTE değildir.",needs="model"),
    Module("phase4","threshold","validation","Threshold customization","Eşik özelleştirme","Replay one recorded sample at new expression cutoffs; original run is unchanged.","Kayıtlı örneği yeni ekspresyon eşikleriyle tekrar çöz; özgün analiz değişmez.",needs="sample"),
    Module("phase4","sensitivity","validation","Sensitivity analysis","Duyarlılık analizi","Replay multiple explicit threshold scenarios to assess stability.","Dayanıklılığı değerlendirmek için birden çok tanımlı eşik senaryosu çöz.",needs="sample"),
    Module("phase4","alternatives","validation","Alternative optimal solutions","Alternatif optimal çözümler","Search distinct indicator assignments at the proven original optimum; may find fewer than requested.","Kanıtlanmış özgün optimumda farklı indikatör atamaları ara; istenenden az çözüm bulunabilir.","advanced","sample"),
    Module("phase8","solver_benchmark","validation","Solver benchmark dashboard","Çözücü karşılaştırma paneli","Compare selected solvers on an identical toy or recorded MILP. Start with toy scope.","Seçilen çözücüleri aynı toy veya kayıtlı MILP üzerinde karşılaştır; önce toy kullan.",needs="run"),
    Module("phase8","model_qc","validation","Model quality checks","Ortam kısıtlı model kalite kontrolü","Check structural and LP feasibility with an explicit environment profile.","Açık ortam profiliyle yapısal ve LP fizibilite kontrolü yap.","advanced","model"),
    Module("phase8","gimme","validation","GIMME-inspired objective-retaining LP","GIMME-esinli amaç koruyan LP","Compare expression-penalized flux support, not canonical GIMME.","Ekspresyon cezasına dayalı akış desteğini karşılaştır; kanonik GIMME değildir.","experimental","sample"),
    Module("phase8","reconstruction_comparison","validation","Imported reconstruction comparison","İçe aktarılan rekonstrüksiyon karşılaştırması","Compare complete external reaction masks for the same sample and model SHA.","Aynı örnek ve model SHA değerine ait harici tam reaksiyon maskelerini karşılaştır.","advanced","external"),
    Module("phase8","essentiality","validation","Experimental gene essentiality","Deneysel gen esansiyelliği","Compare knockout predictions with independent essentiality labels.","Knockout tahminlerini bağımsız esansiyellik etiketleriyle karşılaştır.","advanced","external"),
    Module("phase8","task_validation","validation","Versioned metabolic task / phenotype validation","Sürümlü metabolik görev / fenotip doğrulama","Test versioned expected task outcomes against the model.","Sürümü belirtilmiş beklenen görev sonuçlarını modelle karşılaştır.","advanced","external"),
    Module("phase8","memote","validation","External MEMOTE validation","Harici MEMOTE doğrulaması","Run a trusted local MEMOTE executable and retain its actual report.","Güvenilir yerel MEMOTE çalıştırılabilir dosyasını kullan; gerçek raporu sakla.","advanced","external"),
    Module("phase6","gpr","evidence","Advanced GPR analysis","Gelişmiş GPR analizi","Evaluate gene-protein-reaction rules for prepared single-sample scores.","Hazırlanmış tek örnek skorlarında gen-protein-reaksiyon kurallarını değerlendir.",needs="input"),
    Module("phase6","fusion","evidence","Multi-omics gene evidence","Multi-omics gen kanıtı","Combine already prepared gene-level evidence layers using explicit weights.","Hazırlanmış gen düzeyi kanıt katmanlarını açık ağırlıklarla birleştir.",needs="input"),
    Module("phase6","metabolites","evidence","Metabolomics evidence","Metabolomik kanıt","Map measured metabolite values to model IDs; concentration is not flux.","Ölçülmüş metabolit değerlerini model kimlikleriyle eşleştir; konsantrasyon akış değildir.",needs="input"),
    Module("phase6","fusion_imat","evidence","Experimental rank-fusion iMAT","Deneysel rank-fusion iMAT","Reconstruct one evidence sample using rank-fused scores; experimental, not canonical expression-only iMAT.","Rank-fusion skorlarıyla tek örneği yeniden oluştur; deneysel, kanonik expression-only iMAT değildir.","experimental","input"),
    Module("phase6","flux_agreement","evidence","Measured flux comparison","Ölçülmüş akış karşılaştırması","Compare matched predicted and measured flux in compatible units.","Eşleşmiş tahmin ve ölçüm akışlarını uyumlu birimlerde karşılaştır.","advanced","input"),
    Module("phase6","annotations","evidence","Versioned database annotation","Sürümlü veri tabanı anotasyonu","Attach local versioned identifiers; no automatic external download.","Yerel sürümlü kimlikleri bağla; otomatik harici indirme yok.","advanced","input"),
    Module("phase6","tissue","evidence","Tissue / cell-type activity profiles","Doku / hücre tipi aktivite profilleri","Summarize recorded binary activity by declared donor and tissue.","Kayıtlı ikili aktiviteyi tanımlı donör ve dokuya göre özetle.","advanced","input"),
    Module("phase6","tissue_tasks","evidence","Tissue metabolic task validation","Doku metabolik görev doğrulama","Check tasks in verified sample drafts associated with tissue metadata.","Doku metadata ile ilişkili doğrulanmış örnek taslaklarında görevleri kontrol et.","advanced","input"),
    Module("phase6","tissue_knockout","evidence","Tissue gene dependency screen","Doku gen bağımlılığı taraması","Screen gene knockout effects in selected verified sample drafts.","Seçilen doğrulanmış örnek taslaklarında gen knockout etkisini tara.","advanced","input"),
    Module("phase6","pseudobulk","evidence","Single-cell donor pseudobulk (.h5ad)","Tek hücre donör pseudobulk (.h5ad)","Aggregate prepared raw integer counts by donor and cell type; not sequencing analysis.","Hazır ham tamsayı sayım matrisini donör ve hücre tipine göre topla; dizileme analizi değildir.","advanced","input"),
    Module("phase7","workflow","automation","Workflow manager & parameter grids","İş akışı yöneticisi ve parametre gridleri","Run, resume and export explicit jobs. Individual methods keep their original scientific constraints.","Belirli işleri çalıştır, sürdür ve dışa aktar; her yöntemin bilimsel kısıtları korunur.","standard","workflow"),
)
BY_KEY = {m.key: m for m in MODULES}

def choices(category, advanced=False, mock=False):
    """Guided mode is a filter, never a scientific eligibility assertion."""
    return tuple(m for m in MODULES if m.category == category
                 and (advanced or m.level == "standard")
                 and (not mock or m.engine == "phase3"))
