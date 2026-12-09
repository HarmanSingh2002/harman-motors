# R&D archive: magnet-free flap prototypes (3R, 3E)

Archived on 2026-12-02 as **R&D prototypes, not for product development**. They are replaced by R4 (`02_femm/r4_results.json`, `03_cad_renders/sketch_r4/`).
Models, CAD and results stay in place and are frozen. Do not re-tune them without a new decision.

All figures: 48 V drive simulation, 1500 rpm, J 5 A/mm² rms, envelope Ø210 × 100 mm active.

| Prototype | Concept | Torque [N·m] | Mass [kg] | N·m/kg | Efficiency | Ripple | Files |
|---|---|---|---|---|---|---|---|
| 3R | transverse-flux ring coils + wrapping iron flaps, 24 flaps/ring, 3 rings | 5.91 | 9.56 | 0.62 | 73 % (65 % with drive) | 71 % | `03_cad_renders/sketch3r/`, `02_femm/results_trf.json`, `05_video/sketch3r_motor.mp4` |
| 3E-FEW 12/8 | one layer of C-core electromagnets + iron flaps | 10.39 | 12.55 (CAD 10.55) | 0.83 (CAD 0.98) | 87 % (83 % with drive) | 117 % | `03_cad_renders/sketch3e/few/`, `02_femm/results_te.json` |
| 3E-MANY 24/16 | one layer of C-core electromagnets + iron flaps | 8.21 | 11.00 (CAD 8.98) | 0.75 (CAD 0.91) | 83 % (82 % with drive) | 97 % | `03_cad_renders/sketch3e/many/`, `02_femm/results_te.json` |

## Why they stopped
- **Root cause: flux leakage.**
  - Aligned/unaligned flux ratio is only 1.2–1.5 in 3R (ring coils) and about 1.7–1.9 in 3E (C-cores). Too much flux circles the coils whatever the rotor position.
  - The R4 radial 12/8 SRM (0.3 mm gap) reaches 4.8, almost 3× better (`02_femm/r4_results.json`). Textbook designs reach 5–8.
- **Effects:**
  - small useful flux swing per stroke → torque per kg 3–4× below A2-S;
  - torque arrives in short bursts → 70–117 % ripple;
  - high current per N·m and high-frequency iron loss → 73–87 % motor efficiency.
- **What carried forward:**
  - the 3E part-load methods: rewiring for few electromagnets, switching pairs off for many;
  - the dense co-energy rule: at least 8 current points.

## R4-SynRM v2 (2026-12-03, active R4 low-ripple option, not archived)

`02_femm/r4_synrm_v2.py` → `results_r4_synrm_v2.json`.
- **Design:** curved (circular-arc) 4-barrier rotor, 0.5 mm ribs, asymmetric barrier ends, 3-step skew over one slot pitch. CAD in `03_cad_renders/sketch_r4/synrm/` (0 clashes, 15.2 kg).
- **Search:** 24 candidates in the 10.5-min budget, 20.3 min run in total.

| | v1 | v2 | Target | Met? |
|---|---|---|---|---|
| Mean torque | 12.9 N·m | 13.65 N·m (21.5 N·m peak at the MTPA angle) | — | — |
| Ld/Lq at rated current | 2.33 | 2.43 | > 4.5 | ❌ |
| Torque ripple | 122 % (unskewed) | **19.9 %** skewed (111 % unskewed) | < 10 % | ❌ |
| Motor efficiency | 89.2 % | 89.8 % | > 90 % | ❌ (just missed) |
| System efficiency (400 V SiC FOC) | — | 89.0 % | — | — |
| Power factor | — | 0.69 | — | — |

**Why the targets were missed:** this compact 4-pole rotor (Ø123 mm, 52 mm active after the distributed end windings) saturates its d-axis at J 5 A/mm², which caps Ld/Lq near 2.4.

**Next steps if low ripple is needed:**
- more skew steps or a continuous skew;
- a 6-pole / 54-slot variant;
- optimise barrier-end angles against torque harmonics directly, rather than Ld/Lq;
- quote saliency at the MTPA point rather than with full current on each axis.
