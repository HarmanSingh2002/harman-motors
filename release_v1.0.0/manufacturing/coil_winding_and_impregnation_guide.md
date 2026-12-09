# Coil winding and impregnation guide (A2-S, S1–S3)

All axial designs use the same 24-slot / 20-pole stator stamping. Each stator disc has 24 concentrated racetrack coils, one per tooth, connected as a **dual three-phase (6-phase)** winding: set 1 = A B C, set 2 = U V W, 30° electrical apart. The coil order around a disc is `C- U- A+ V+ B- W- C+ U+ A- V- B+ W+` repeated twice.

## Winding variants

| Design | Supply | Turns/coil | Parallel paths per phase | Coils per phase | Wire | Rated phase current |
|---|---|---|---|---|---|---|
| A2-S | 48 V (original) | 11 | 2 | 8 | as fill 0.50 | 36.5 A rms |
| A2-S | 3~ 400 V +/-10 %, 50/60 Hz | 53 | 1 | 8 | Ø0.90 mm | 3.79 A rms |
| A2-S | 1~ 230 V +/-10 %, active PFC to 400 V DC | 44 | 1 | 8 | Ø1.00 mm | 4.56 A rms |
| S1 | 48 V parallel | 18 | 4 | 8 | Ø1.60 mm round | 44.6 A rms |
| S1 | 400 V series | 43 | 1 | 8 | Ø1.00 mm round | 4.4 A rms |
| S2 | 48 V parallel | 18 | 6 | 12 | Ø1.60 mm round | 66.9 A rms |
| S2 | 400 V series | 29 | 1 | 12 | Ø1.22 mm round | 6.5 A rms |
| S3 | 48 V parallel | 18 | 8 | 16 | Ø1.60 mm round | 89.2 A rms |
| S3 | 400 V series | 22 | 1 | 16 | Ø1.40 mm round | 8.6 A rms |

## Procedure

1. **Wire.** Grade-2 enamelled copper, thermal class H (200 °C) or better. 400 V windings use grade 2 with a partial-discharge-resistant topcoat, PDIV ≥ 800 V peak phase-to-phase with an integrated drive (IEC 60034-18-41, Type I).
2. **Wind** each coil on a removable mandrel shaped like the tooth body (no bobbin), orthocyclic, to the turn count above, aiming for copper fill ≥ 0.50 (48 V) or ≥ 0.47 (400 V). Leave 150 mm leads.
3. **Insulate.** Nomex-Kapton-Nomex 0.18 mm slot liner on the coil sides. Put a phase separator between the two coil sides that share a slot when they belong to different phases.
4. **Fit** the coils over the M-19 teeth. Place the teeth in the carrier pockets. Check tooth pitch with the alignment jig (24 × 15°).
5. **Connect** coils in series or parallel per phase, as the table says. Route **all** interconnects on the inner periphery, under the hub ring, and out through the 3 × 4 mm axle keyway (never mix inner and outer interconnect runs).
6. **Impregnate and pot.** Vacuum-pot each stator disc with filled class-H epoxy, **room-temperature cure** (< 50 °C, no heated tooling). Vacuum ≤ 5 mbar, 20 min degas. Fill flush with the tooth faces; leave **no resin skin over the air-gap faces** (rule: no polymer membrane in the gap). Post-cure at room temperature for 7 days, or as the resin datasheet allows within the < 50 °C window.
7. **Test.** Phase resistance against the spec (± 3 %); surge test at 2 × (2·U + 1 kV); insulation resistance ≥ 100 MΩ at 1 kV; partial discharge for 400 V windings; back-EMF waveform at 500 rpm against the FEMM psi_m.
