# iMAT-Extended development features — Phases 2–4

iMAT-Extended is an extension of the upstream iMAT tool. Upstream attribution, the original workflow and license notices are retained. This document describes the additional local development features; it is not a tagged release or a claim of scientific validation.

## Phase 2 — Data Management and User Experience

- CSV, TSV and optional XLSX import, column mapping, identifier normalization and gene mapping, duplicate/missing-data checks, expression and metadata previews, metadata editing and data quality reports.
- User preferences (English/Turkish, theme), saved profiles, analysis history search/filtering, completion notification and diagnostic ZIP export.
- Pause/resume at sample boundaries using the adaptive worker queue; no guarantee of pausing a running native solver.

Excel support is optional: install the pinned requirements-excel.txt into the tool environment if required.

## Phase 3 — Visualization and Reporting

Recorded-result heatmaps and PCA, analysis dashboard, activity and pathway views, reaction/metabolite network neighbourhoods, run comparison and automated reports. Legacy runs with no model hash may be inspected using the verified reference in explicitly reference-only mode. Original results remain unchanged.

## Phase 4 — Scientific Extension

Open a completed analysis in the Results screen and expand Scientific Extension. Available modules:

1. Model QC (balance, structural gaps, feasibility and targeted flux ranges).
2. Metabolic task validation: illustrative Human-GEM examples and editable definitions; not the full curated RAVEN task suite.
3. Alternative optimal solutions: original checksum-guarded TROPPO formulation with objective lock and distinct indicator assignments.
4. Cohort consensus and descriptive core network.
5. Differential reaction analysis: Fisher/BH, effect and interval estimates, exact matched tests, guarded exploratory covariate-adjusted logistic regression.
6. Pathway permutation and directional reaction-set overrepresentation.
7. Reporter-style metabolite neighbourhood permutation analysis, not the original reporter Z-score algorithm or measured concentration inference.
8. Explicit threshold customization for an isolated selected-sample iMAT replay.
9. Selected-sample sensitivity analysis (1–12 explicit scenarios).
10. Feasible, bound-restricted personalized SBML export with round-trip checks; retains reactions and annotations.
11. FBA and targeted FVA via SciPy HiGHS LP, with explicit objective and status.
12. Gene/reaction knockout simulation using GPR AND/OR and bound closure.

### Scientific and computational limits

- Model-specific work requires the exact recorded SBML model SHA-256. Old runs without a model hash support descriptive data analyses and explicitly reference-only generic LP; personalized export and replay are blocked. MOCK results are excluded from scientific workflows.
- Statistical inference requires appropriate biological sampling and study design. Binary reaction activity is not measured flux or concentration. Software tests do not establish physiological or clinical validity.
- QC is not full MEMOTE. Metabolic tasks are illustrative; alternative enumeration is limited and not exhaustive. FVA is batched to up to 500 selected reactions. Sensitivity changes do not change the main pipeline thresholds.
- MILP experiments use the selected installed solver and a separate wall-clock-limited process. LP uses SciPy HiGHS. Native licenses remain the user's responsibility; no solver substitution or license distribution is introduced.
- Scientific result archives store TSV, JSON provenance and applicable SBML output separately from the original run. Review sample identifiers and sensitive information before sharing.

### Verification status

Local update development evidence: Phase 4 installer regression suite collected 71 tests (68 passed, none failed, 3 skipped in a Linux development environment). The skipped tests included native TROPPO/GUI checks unavailable in that environment. Native Windows GUI, full native solver runs and biological equivalence require further validation. Human-GEM 1.12.0 original SHA-256 was preserved:
53a74c4495ca4af1334ce67b74cc09fc1ab30c7648eef561f478cac2363f13ab
