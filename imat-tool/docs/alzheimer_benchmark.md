# Alzheimer research example

The Research Workspace groups 43 existing operations by research goal; the core iMAT algorithm remains unchanged. Example Results supports an optional, separately labelled real-data benchmark catalog alongside the synthetic demo. The catalog is only displayed when a compatible local benchmark manifest and result bundle are present. Viewing saved archives does not run a solver.

## Pilot scope

- Public expression study [GSE132903](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132903), 10 control and 10 AD samples selected for a technical pilot.
- Human-GEM 1.12.0, SHA-256 `53a74c4495ca4af1334ce67b74cc09fc1ab30c7648eef561f478cac2363f13ab`; original recorded solver CPLEX.
- Expression-only and target-zeroed runs (ENSG00000149809; experimental sterol metabolism perturbation; 10 AD samples). The 10 control activity masks were identical across the two runs.
- The optional catalog holds separately archived simulation, perturbation, QC, reporting and evidence results. Real expression data are not equivalent to experimentally measured flux or clinical validation.

## Recorded technical results and limitations

- FBA, FVA and pFBA returned optimal/complete results for their selected samples; personalized SBML export was feasible.
- Individual task validation returned two passes and one failure. MOMA, ROOM and single-gene knockout are simulated scenarios.
- Candidate screening did not restore the required objective. The explicit single-candidate gap-filling problem was infeasible; a rescued model was not established.
- Baseline iMAT objective 3640 versus replay 3649: threshold reproducibility is unresolved. Sensitivity scenarios are exploratory until reconciled. The uploaded archive named alternative optimum enumeration actually contained a synthetic toy solver benchmark, not a cohort alternative-optimum analysis.
- Baseline Fisher raw p < 0.05: 22 reactions; zero BH-significant reactions. Reporter-like permutation-corrected p < 0.05: one pathway; zero pathway BH-significant results. These are not clinical findings.
- RNA/protein matching is not independently verified, and metabolite signals are not flux. No independent experimental phenotype, gene essentiality or measured flux validation is claimed.

## Distribution

The UI changes are versioned separately from local result data. Private archives and original workstation metadata are not part of the source commit. Before bundling real result files publicly, review dataset/derivative redistribution terms, participant and workstation privacy, and provenance; if redaction changes a source hash, retain the original private evidence and document the new archival identity. Do not bypass failed replay checks. Inspect the bundled synthetic demo and local archive catalog separately.
