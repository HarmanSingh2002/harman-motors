"""Pass 6 ("breakthrough") axial sweep around p5: Halbach end rings (no back
iron) and deeper stacks (more stator / rotor-EM stages between one pair of
end magnets).  Same evaluator, limits and CSV as the multi-topology sweep.
Run: python 02_femm/sweep/refine_x.py [ids...]"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import gen_axial  # noqa: E402
import femm  # noqa: E402

HB = dict(PM_HALBACH=True, BACK_IRON_T=0.0)
S2 = dict(N_STATOR_DISCS=2, N_TURNS_S=7)
S4 = dict(N_STATOR_DISCS=4, N_TURNS_S=4)          # 4 stator + 3 rotor-EM discs (EMF kept < 48 V bus)
X13 = dict(N_STATOR_DISCS=2, N_TURNS_S=7, L_ROTOR=12.0, COIL_W_R=4.5, WAIST_FRAC_R=0.25)
RI48 = dict(R_CORE_I=48.0, R_BACK_IRON_I=47.0)
CANDS = [
    ("X01", dict(), "p5 reference (2 slices)"),
    ("X02", dict(HB, PM_T=3.0), "p5 + Halbach ends 3.0, no back iron"),
    ("X03", dict(HB, PM_T=2.4), "p5 + Halbach ends 2.4, no back iron"),
    ("X04", dict(S4), "p5, 4 stator + 3 rotor discs"),
    ("X05", dict(S4, **HB, PM_T=3.0), "4+3 discs, Halbach ends 3.0"),
    ("X06", dict(S4, **HB, PM_T=3.0, R_CORE_O=74.0), "4+3 discs, Halbach 3.0, R_o 74"),
    ("X07", dict(HB, PM_T=3.0, L_STATOR=17.0), "Halbach 3.0, stator discs 17"),
    # round 2: deeper stacks lose (magnet MMF spread over more gaps) -> try shorter
    ("X08", dict(N_STATOR_DISCS=2, N_TURNS_S=7), "p5 magnets, 2 stator + 1 rotor disc"),
    ("X09", dict(HB, PM_T=2.7), "Halbach ends 2.7"),
    ("X10", dict(HB, PM_T=3.0, T_SHOE_S=1.5, COIL_AX_MARGIN_S=1.5), "Halbach 3.0, stator shoes 1.5"),
    ("X11", dict(N_STATOR_DISCS=2, N_TURNS_S=7, **HB, PM_T=2.7), "2+1 discs, Halbach 2.7"),
    # round 3: X08 (2+1) = 1.61 N*m/kg but field control only +/-7 %, rotor faces 1.65 T
    ("X12", dict(S2, L_ROTOR=12.0, WAIST_FRAC_R=0.25), "2+1, rotor disc 12, waist 25 %"),
    ("X13", dict(S2, L_ROTOR=12.0, COIL_W_R=4.5, WAIST_FRAC_R=0.25), "2+1, rotor 12, field coils 4.5"),
    ("X14", dict(S2, L_ROTOR=14.0, COIL_W_R=4.5, WAIST_FRAC_R=0.25, PM_T=1.3),
     "2+1, rotor 14, coils 4.5, magnets 1.3"),
    # round 4: push the X13 family
    ("X15", dict(X13, PM_T=1.6), "X13 + magnets 1.6"),
    ("X16", dict(X13, COIL_W_S=4.0), "X13 + stator coils 4.0"),
    ("X17", dict(X13, R_CORE_O=88.0), "X13 + outer radius 88"),
    ("X18", dict(X13, L_STATOR=22.0), "X13 + stator discs 22"),
    ("X19", dict(X13, R_CORE_O=76.0, PM_T=1.6), "X13, outer radius 76, magnets 1.6"),
    # round 5: combinations for the final designs
    ("X20", dict(X13, COIL_W_S=4.0, R_CORE_O=88.0), "X16 + outer radius 88 (high torque)"),
    ("X21", dict(L_ROTOR=12.0, COIL_W_R=4.5, WAIST_FRAC_R=0.25, COIL_W_S=4.0),
     "3+2 sketch layout + X16 coils / rotor"),
    # round 6: X16/X20/X14/X21 have stator teeth 2.7 mm / rotor poles 4.0 mm wide at
    # R_CORE_I 44 (not buildable; the slice-centre B samples miss that edge) -> R_CORE_I 48
    ("X22", dict(X13, COIL_W_S=4.0, **RI48), "X16 buildable (inner radius 48)"),
    ("X23", dict(X13, COIL_W_S=4.0, R_CORE_O=88.0, **RI48), "X20 buildable (inner radius 48)"),
    ("X24", dict(X13, L_ROTOR=14.0, PM_T=1.3, **RI48), "X14 buildable (inner radius 48)"),
    ("X25", dict(L_ROTOR=12.0, COIL_W_R=4.5, WAIST_FRAC_R=0.25, COIL_W_S=4.0, **RI48),
     "X21 buildable (inner radius 48)"),
    ("X26", dict(X13, L_ROTOR=14.0, PM_T=1.5, **RI48), "X24 + magnets 1.5 (strong field)"),
]
want = set(sys.argv[1:])
done = {r["id"] for r in C.read_rows()}
femm.openfemm(1)
for cid, over, variant in CANDS:
    if cid in done or (want and cid not in want):
        continue
    row = gen_axial.evaluate(cid, over, variant)
    P = gen_axial.P
    w_t = P.core_arc_width(P.R_CORE_I, P.N_SLOTS, P.SLOT_W_S)
    w_p = P.core_arc_width(P.R_CORE_I, P.N_POLES, P.SLOT_W_R)
    build = w_t > 3.5 and w_p > 5.0 and w_p * (1 - P.WAIST_FRAC_R) > 3.5
    row["notes"] += (f"; PM {P.pm_mass_kg():.2f} kg; inner tooth {w_t:.1f} / pole {w_p:.1f} "
                     f"(body {w_p * (1 - P.WAIST_FRAC_R):.1f}) mm {'ok' if build else 'NOT BUILDABLE'}")
    C.log(row)
    C.plot()
    print(f"{cid} {variant:42s} T {row['torque_Nm']:5.1f} m {row['mass_kg']:5.2f} -> {row['Nm_per_kg']:.2f} N*m/kg | "
          f"EM {100 * row['em_share']:.1f} % field +{row['field_boost_pct']:.0f}/-{row['field_weaken_pct']:.0f} % "
          f"{row['field_W']:.0f} W | B {row['b_peak_T']:.2f} | eff {100 * row['efficiency']:.1f} % | "
          f"{'PASS-B' if row['pass_B'] else ''} {'basic' if row['pass_basic'] else 'x'} | {row['notes']}", flush=True)
femm.closefemm()
