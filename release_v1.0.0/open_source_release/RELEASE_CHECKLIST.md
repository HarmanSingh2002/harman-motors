# Release checklist: v1.0.0

## Contents

- [x] A2-S: CAD (STEP/STL), DXF, BOM, winding guide, results (`results_a2s*.json`)
- [x] S1 / S2 / S3: CAD, DXF, BOM, winding table, results (`results_s_series.json`), S2 hero render
- [x] R4-SRM: CAD, DXF, BOM, results (`r4_results.json`)
- [x] R4-SynRM v2: CAD, DXF, BOM, results (`results_r4_synrm_v2.json`)
- [x] 3R: CAD, results, video (`sketch3r`, `results_trf.json`)
- [x] 3E 12/8 and 24/16: CAD, results (`sketch3e`, `results_te.json`)
- [x] LICENSE (CERN-OHL-W v2, official text from ohwr.org), LICENSE-CODE (MIT), LICENSE-DOCS (CC-BY 4.0), LICENSES.md
- [x] `.zenodo.json` (creator, licence, keywords, repository link)
- [x] `NOTICE.md` (CERN-OHL-W v2 notice + Source Location https://github.com/HarmanSingh2002/harman-motors) in every motor folder of `manufacturing/`
- [x] Technical specification PDF (`A2S_S_Series_Technical_Specification.pdf`)
- [x] Every figure marked as simulated
- [x] `public_repo/` assembled from the allow-list and scanned: 0 hits

## Before upload

- [ ] **Review:** read `README.md`, `LICENSES.md` and the technical specification end to end, and spot-check `public_repo/`
- [ ] **Optional video re-render:** watch both final MP4s; re-render if any on-screen text or narration needs updating for this release
- [ ] **Upload** `public_repo/` (repository) and the archive (Zenodo)
- [x] **DOI minted** on Zenodo: 10.5281/zenodo.25025705 (all versions), in `README.md` and `CITATION.cff`
- [ ] **Tag** the repository `v1.0.0`
