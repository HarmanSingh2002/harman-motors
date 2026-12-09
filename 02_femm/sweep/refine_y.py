"""Pass 6 radial (sketch 1) sweep: outer Halbach ring instead of outer magnets
+ back iron, 0.5 mm gaps, wider teeth to remove the r1 tooth-corner saturation.
Active length is re-sized to 14.2 N*m by the generator.
Run: python 02_femm/sweep/refine_y.py [ids...]"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import gen_radial  # noqa: E402
import femm  # noqa: E402

G5 = dict(AIRGAP=0.5, RAIL_RADIAL_CLEAR=0.3)
OH = dict(OUTER_HALBACH=True, T_BACK_IRON=0.0)
W70 = dict(TOOTH_FRAC=0.70, SHOE_FRAC_S=0.70)
CANDS = [
    ("Y01", dict(G5, **OH, T_PM_OUT=3.0), "0.5 gaps, outer Halbach 3 (no back iron)"),
    ("Y02", dict(G5, **OH, **W70, T_PM_OUT=3.0), "Y01 + teeth 70 %"),
    ("Y03", dict(G5, **W70), "r1, 0.5 gaps, teeth 70 % (magnet budget)"),
    ("Y04", dict(G5, **OH, **W70, T_PM_OUT=4.0, T_HALBACH=4.0), "Y02, Halbach 4/4"),
    ("Y05", dict(G5, **OH, **W70, T_PM_OUT=3.0, T_STATOR=22.0), "Y02, stator 22 mm"),
    ("Y06", dict(G5, **OH, **W70, T_PM_OUT=3.0, POLE_FRAC=0.55, SHOE_FRAC_R=0.55), "Y02, rotor poles 55 %"),
    # round 2: probe -> inner tooth tips at 2.1 T already at no load (Halbach
    # flux crowds the narrow inner teeth); thinner Halbach / bigger hub
    ("Y07", dict(G5, T_HALBACH=3.5), "0.5 gaps, Halbach 3.5"),
    ("Y08", dict(G5, R_HUB_O=30.0, T_STATOR=24.0, T_HALBACH=4.0), "hub 30, stator 24, Halbach 4"),
    ("Y09", dict(G5, R_HUB_O=32.0, T_STATOR=22.0, T_HALBACH=3.0), "hub 32, stator 22, Halbach 3"),
    ("Y10", dict(G5, T_HALBACH=3.5, T_PM_OUT=2.5, T_BACK_IRON=6.0), "Halbach 3.5, outer PM 2.5, back iron 6"),
]
want = set(sys.argv[1:])
done = {r["id"] for r in C.read_rows()}
femm.openfemm(1)
for cid, over, variant in CANDS:
    if cid in done or (want and cid not in want):
        continue
    row = gen_radial.evaluate(cid, over, variant)
    row["notes"] += f"; PM {gen_radial.R.pm_mass_kg():.2f} kg"
    C.log(row)
    C.plot()
    print(f"{cid} {variant:42s} T {row['torque_Nm']:5.1f} m {row['mass_kg']:5.2f} -> {row['Nm_per_kg']:.2f} N*m/kg | "
          f"EM {100 * row['em_share']:.1f} % field +{row['field_boost_pct']:.0f}/-{row['field_weaken_pct']:.0f} % "
          f"{row['field_W']:.0f} W | B {row['b_peak_T']:.2f} | eff {100 * row['efficiency']:.1f} % | "
          f"{'PASS-B' if row['pass_B'] else ''} {'basic' if row['pass_basic'] else 'x'} | {row['notes']}", flush=True)
femm.closefemm()
