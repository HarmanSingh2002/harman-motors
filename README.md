# Harman motor portfolio: open hardware release v1.0.0

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25025705.svg)](https://doi.org/10.5281/zenodo.25025705)

Hardware design files (CAD, DXF, BOM, drawings) are licensed under **CERN-OHL-W v2** (`LICENSE`), scripts under **MIT** (`LICENSE-CODE`), and documents, renders, videos, result data and the technical specification under **CC-BY 4.0** (`LICENSE-DOCS`). `LICENSES.md` maps every folder and file type to its licence.

**Source location** (CERN-OHL-W v2): https://github.com/HarmanSingh2002/harman-motors. If you make products from these files, keep this Source Location visible on the product or its documentation where practicable.

**Simulation-only, no prototype yet.** Every performance figure is simulated (FEMM 2D / quasi-3D, thermal network, drive model). Nothing has been built or measured.

## Verified spec table

Values are read from the result files on build. 1500 rpm, J 5 A/mm² rms. Masses are from the CAD assemblies; A2-S, S1 and S2 include their finned axle heatsinks.

| Design | Torque @1500 rpm [N·m] | Power [kW] | CAD mass [kg] | N·m/kg | Efficiency motor / with drive [%] | Torque ripple [%] | v1.0.0 |
|---|---|---|---|---|---|---|---|
| A2-S (400 V SKU) | 22.4 | 3.51 | 11.2 | 1.99 | 94.8 / 93.4 | 7.5 | public |
| S1 | 27.2 | 4.28 | 11.1 | 2.45 | 96.1 / – | 4.6 | public |
| S2 | 40.4 | 6.35 | 16.5 | 2.44 | 96.1 / – | 4.6 | public |
| S3 | 53.6 | 8.42 | 18.4 | 2.91 | 96.1 / – | 4.7 | public |
| R4-SRM 12/8 | 18.2 | 2.86 | 17.4 | 1.05 | 92.6 / 91.0 | 90 | public |
| R4-SynRM v2 | 13.6 | 2.14 | 15.2 | 0.90 | 89.8 / 89.0 | 19.9 (3-step skew) | public |
| 3R (R&D, archived) | 5.9 | 0.93 | 9.6 | 0.62 | 73 / 65 | 71 | public |
| 3E 12/8 (R&D, archived) | 10.4 | 1.63 | 10.6 | 0.98 | 87 / 83 | 117 | public |
| 3E 24/16 (R&D, archived) | 8.2 | 1.29 | 9.0 | 0.91 | 83 / 82 | 97 | public |

## What is in this release

Paths are relative to the repository root.

| Path | Contents |
|---|---|
| `release_v1.0.0/manufacturing/a2s/`, `s1/`, `s2/`, `s3/`, `r4_srm/`, `r4_synrm/` | DXF lamination profiles, lamination strip tables, BOM.csv, NOTICE.md (licence notice) |
| `release_v1.0.0/manufacturing/coil_winding_and_impregnation_guide.md` | 48 V parallel and 400 V / 230 V series windings for A2-S and S1–S3, potting |
| `release_v1.0.0/hero_renders/` | 1920×1080 Cycles cutaways: a2s_hero.png, r4_srm_hero.png, r4_synrm_v2_hero.png, s2_hero.png |
| `release_v1.0.0/A2S_S_Series_Technical_Specification.pdf` | technical specification of the A2-S / S-series architecture, with drawings |
| `01_specs/` | design parameters (`params*.py`, `designs.py`; select a design with `MOTOR_DESIGN=<tag>`) |
| `02_femm/` | FEMM simulation scripts, results (JSON) and plots |
| `02_femm/axial_<a2s,s1,s2,s3>_<inner,mid,outer>.fem`, `_r4_srm.fem`, `_r4_synrm_v2.fem` | FEMM 4.2/5 models of the five released motors at rated load (axial motors: one file per radial slice, unrolled). Open in FEMM and press Solve to see the field; plots: `bfield_<tag>.png`, `torque_<tag>.png` |
| `03_cad_renders/` | CadQuery scripts, STEP / STL exports and renders (`designs/<tag>/`, `sketch_r4/`, `sketch3r/`, `sketch3e/`) |
| `04_videos/` | explainer-video build scripts, narration scripts, cue and timing sheets, captions and chapters (the videos themselves are published separately) |
| `docs/rnd_archive.md` | archived R&D notes (3R, 3E) |

## Construction of the A2-S and S1–S3 discs

- **Stator carrier:** one casting of mineral-filled epoxy (non-laminated, no fibres). Its 24 webs are anchored to the inner hub ring only and stop 1 mm short of the outer rim; the potting fills that gap and bonds rim, webs, teeth and coils into one rigid disc.
- **Rotor-disc carrier:** the same cast mineral-filled epoxy, a solid disc with the iron poles cast in.
- **Potting:** filled class-H epoxy cured at room temperature (< 50 °C), so no heated tooling is needed. Cast epoxy (about 0.8 W/m·K) also conducts heat better than a glass-cloth laminate (about 0.3 W/m·K); the thermal results, computed with the lower value, are conservative.

## Status

- Simulation-only, no prototype yet. Treat every number as a design target until measured.
- **3R / 3E** are archived R&D prototypes (`docs/rnd_archive.md`).
- Anyone making or selling these motors is responsible for their own freedom-to-operate check.

## How to cite

Harman Singh (2026). *Harman motor portfolio: A2-S, S1–S3, R4 (open hardware)*. Zenodo. https://doi.org/10.5281/zenodo.25025705
