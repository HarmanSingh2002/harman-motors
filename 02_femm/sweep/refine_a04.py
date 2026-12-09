"""Step 4: refine sweep candidate A04 (axial, 24s/20p, 0.5 mm gaps) to pass every limit.
Run: python 02_femm/sweep/refine_a04.py"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import gen_axial  # noqa: E402
import femm  # noqa: E402

A04 = dict(AIRGAP=0.5, N_SLOTS=24, N_POLES=20)
CANDS = [
    ("A13", dict(A04, PM_T=1.6), "A04 + magnets 1.6"),
    ("A14", dict(A04, PM_T=1.6, BACK_IRON_T=9.5), "A04 + magnets 1.6, back iron 9.5"),
    ("A15", dict(A04, BACK_IRON_T=10.0, WAIST_FRAC_R=0.15), "A04 + back iron 10, rotor waist 15 %"),
    ("A16", dict(A04, PM_T=1.6, L_STATOR=17.0), "A04 + magnets 1.6, stator discs 17 mm"),
    # round 2: stator faces are the limiter, back iron has margin (1.2 T)
    ("A17", dict(A04, PM_T=1.6, BACK_IRON_T=6.0), "A13 + back iron 6"),
    ("A18", dict(A04, PM_T=1.6, BACK_IRON_T=5.5, WAIST_FRAC_R=0.40), "A13 + back iron 5.5, rotor waist 40 %"),
    ("A19", dict(A04, PM_T=1.7, BACK_IRON_T=6.0, COIL_W_S=3.2), "magnets 1.7, back iron 6, stator coils 3.2"),
    # round 3: between A17 (passes, 1.39) and A18 (1.42, rotor faces 1.83 T)
    ("A20", dict(A04, PM_T=1.6, BACK_IRON_T=5.0, WAIST_FRAC_R=0.30), "magnets 1.6, back iron 5, rotor waist 30 %"),
    ("A21", dict(A04, PM_T=1.6, BACK_IRON_T=5.0, WAIST_FRAC_R=0.33), "magnets 1.6, back iron 5, rotor waist 33 %"),
    # buildability: A20's inner tooth / waisted pole bodies are ~2 / 1.5 mm at R 38
    ("A22", dict(A04, PM_T=1.6, BACK_IRON_T=5.0, WAIST_FRAC_R=0.30, R_CORE_I=44.0, COIL_W_R=3.5,
                 R_BACK_IRON_I=43.0), "A20 + inner radius 44, rotor coils 3.5 (buildable)"),
    ("A23", dict(A04, PM_T=1.5, BACK_IRON_T=5.0, WAIST_FRAC_R=0.30, R_CORE_I=44.0, COIL_W_R=3.5,
                 R_BACK_IRON_I=43.0), "A22 + magnets 1.5"),
]
done = {r["id"] for r in C.read_rows()}
femm.openfemm(1)
for cid, over, variant in CANDS:
    if cid in done:
        continue
    row = gen_axial.evaluate(cid, over, variant)
    C.log(row)
    C.plot()
    print(f"{cid} {variant:42s} T {row['torque_Nm']:5.1f} m {row['mass_kg']:5.2f} -> {row['Nm_per_kg']:.2f} N*m/kg | "
          f"EM {100 * row['em_share']:.1f} % field +{row['field_boost_pct']:.0f}/-{row['field_weaken_pct']:.0f} % "
          f"{row['field_W']:.0f} W | B {row['b_peak_T']:.2f} | eff {100 * row['efficiency']:.1f} % | "
          f"{'PASS-B' if row['pass_B'] else ''} {'basic' if row['pass_basic'] else 'x'} | {row['notes']}", flush=True)
femm.closefemm()
