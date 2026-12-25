# Publication and distribution checklist — release candidate
- [ ] Obtain original upstream LICENSE and all component notices including Human-GEM CC BY 4.0; retain original authorship.
- [ ] Review actual contributor names/ORCIDs and citation metadata; do not use invented identifiers.
- [ ] Scientific benchmark: identical problem hash, reference, objectives, solver versions, wall limits, missing/timeout results and alternative-optimum agreement.
- [ ] Independent task/gene phenotype evidence: source, version, held-out datasets and uncertainty/coverage.
- [ ] Test Windows and Linux pinned stack, macOS architecture/package availability separately; verify source installer and Docker build. No platform support claim before testing.
- [ ] Maintain release notes and source-only archive SHA-256 from clean reviewed commit. Never distribute solver license files, runtime binaries with restricted terms, personal paths, or private research data.
- [ ] Publish an approved GitHub release only after checks; no auto-publishing or auto-executing updates.
- [ ] Connect approved repository to Zenodo, review metadata and create archival release; DOI is assigned by Zenodo after actual deposit. No DOI claimed yet.
- [ ] Prepare methods and reproducibility supplement; record original tool, TROPPO, COBAMP, Human-GEM and any external algorithm/version citations.
