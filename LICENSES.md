# Licences

This repository uses three licences. Copyright (c) 2026 Harman Singh.

| What | Where | Licence | File |
|---|---|---|---|
| Hardware design files: CAD (STEP, STL), DXF lamination profiles, BOMs, lamination strip tables, drawings, manufacturing and winding instructions | `03_cad_renders/**/*.step`, `03_cad_renders/**/*.stl`, `release_v1.0.0/manufacturing/**` | **CERN-OHL-W v2** (CERN Open Hardware Licence Version 2 - Weakly Reciprocal) | `LICENSE` |
| Scripts and code | every `*.py` and `*.sh` file, in any folder | **MIT** | `LICENSE-CODE` |
| Documents, renders, videos, result data and the technical specification | `*.md` outside `release_v1.0.0/manufacturing/` (README, `docs/`, video scripts and cue sheets), all `*.png` (renders, plots, `release_v1.0.0/hero_renders/`), `04_videos/**` (narration scripts, cue and timing sheets, captions, chapters), `02_femm/**/*.json` and `03_cad_renders/**/*.json`, `release_v1.0.0/A2S_S_Series_Technical_Specification.pdf` | **CC-BY 4.0** | `LICENSE-DOCS` |

Rules of precedence: the file-type rule for `*.py` / `*.sh` (MIT) wins over the folder rule; everything in
`release_v1.0.0/manufacturing/` is hardware (CERN-OHL-W v2).

SPDX identifiers: `CERN-OHL-W-2.0`, `MIT`, `CC-BY-4.0`.

Source location (CERN-OHL-W v2, section 4.1): https://github.com/HarmanSingh2002/harman-motors
Archived release (all versions): https://doi.org/10.5281/zenodo.25025705
Each motor folder in `release_v1.0.0/manufacturing/` carries its own `NOTICE.md` with this licence notice.

All performance values in this repository are simulated. No prototype has been built or measured.
