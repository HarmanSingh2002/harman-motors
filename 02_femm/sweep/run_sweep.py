"""
Multi-topology FEMM-only sweep over sketches 1 (radial), 2 (axial) and 3
(hybrid U-core).  Every candidate is logged live to 02_femm/sweep_results.csv
and the Pareto chart 02_femm/sweep_summary.png is redrawn after each run.

Run:  python 02_femm/sweep/run_sweep.py
(one FEMM process at a time -- see CLAUDE.md)
"""
import json
import os
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402
import gen_axial  # noqa: E402
import gen_hybrid  # noqa: E402
import gen_radial  # noqa: E402
import femm  # noqa: E402

# straight radial teeth / poles as in sketch 1 (r1)
RB = dict()
RAD = [  # (id, overrides, variant)
    ("R00", dict(), "r1 reference (magnets 5/3 mm)"),
    ("R01", dict(T_HALBACH=2.0, T_PM_OUT=2.0), "magnets 2/2"),
    ("R02", dict(T_HALBACH=2.0, T_PM_OUT=2.0, AIRGAP=0.5), "magnets 2/2, gap 0.5"),
    ("R03", dict(T_HALBACH=1.2, T_PM_OUT=1.2, AIRGAP=0.5), "magnets 1.2/1.2, gap 0.5"),
    ("R04", dict(T_HALBACH=0.8, T_PM_OUT=0.8, AIRGAP=0.5), "magnets 0.8/0.8, gap 0.5"),
    ("R05", dict(T_HALBACH=2.0, T_PM_OUT=2.0, AIRGAP=0.5, N_SLOTS=24, N_POLES=20), "24s/20p, magnets 2/2, gap 0.5"),
    ("R06", dict(T_HALBACH=2.0, T_PM_OUT=2.0, AIRGAP=0.5, N_SLOTS=12, N_POLES=10), "12s/10p, magnets 2/2, gap 0.5"),
    ("R07", dict(T_HALBACH=2.0, T_PM_OUT=0.0, AIRGAP=0.5, T_ROTOR_EM=12.0, POLE_FRAC=0.55, SHOE_FRAC_R=0.55,
                 _path="parallel"), "no outer magnets (field path magnet-free), rotor EM 12 mm"),
    ("R08", dict(T_HALBACH=1.0, T_PM_OUT=0.0, AIRGAP=0.5, T_ROTOR_EM=14.0, POLE_FRAC=0.55, SHOE_FRAC_R=0.55,
                 _path="parallel"), "Halbach 1 mm only, rotor EM 14 mm"),
    ("R09", dict(T_HALBACH=1.0, T_PM_OUT=1.0, AIRGAP=0.5, T_ROTOR_EM=12.0), "magnets 1/1, rotor EM 12 mm"),
    ("R10", dict(AIRGAP=0.5), "r1 with 0.5 mm gaps"),
    ("R11", dict(T_HALBACH=2.0, T_PM_OUT=0.0, AIRGAP=0.5, T_ROTOR_EM=12.0, POLE_FRAC=0.55, SHOE_FRAC_R=0.55,
                 N_SLOTS=24, N_POLES=20, _path="parallel"), "24s/20p, no outer magnets, rotor EM 12 mm"),
]
AX = [
    ("A00", dict(), "Pass 3 reference (series, magnets 2 mm)"),
    ("A01", dict(AIRGAP=0.5), "gap 0.5"),
    ("A02", dict(AIRGAP=0.5, PM_T=1.2), "gap 0.5, magnets 1.2"),
    ("A03", dict(AIRGAP=0.5, PM_T=0.8), "gap 0.5, magnets 0.8"),
    ("A04", dict(AIRGAP=0.5, N_SLOTS=24, N_POLES=20), "24s/20p, gap 0.5"),
    ("A05", dict(AIRGAP=0.5, N_SLOTS=12, N_POLES=10, BACK_IRON_T=11.0), "12s/10p, gap 0.5"),
    ("A06", dict(AIRGAP=0.5, ROTOR_YOKE_T=4.0, L_ROTOR=18.0), "parallel: rotor yoke 4 mm, discs 18 mm"),
    ("A07", dict(AIRGAP=0.5, ROTOR_YOKE_T=4.0, L_ROTOR=18.0, PM_T=1.0), "parallel, magnets 1.0"),
    ("A08", dict(AIRGAP=0.5, ROTOR_YOKE_T=4.0, L_ROTOR=24.0, PM_T=1.0), "parallel, discs 24 mm, magnets 1.0"),
    ("A09", dict(AIRGAP=0.5, ROTOR_YOKE_T=4.0, L_ROTOR=24.0, PM_T=2.0), "parallel, discs 24 mm, magnets 2.0"),
    ("A10", dict(AIRGAP=0.5, ROTOR_YOKE_T=4.0, L_ROTOR=18.0, N_SLOTS=24, N_POLES=20), "parallel, 24s/20p"),
    ("A11", dict(AIRGAP=0.8, ROTOR_YOKE_T=4.0, L_ROTOR=18.0), "parallel, gap 0.8"),
    ("A12", dict(AIRGAP=0.5, L_ROTOR=18.0, PM_T=1.2), "series, discs 18 mm, magnets 1.2"),
]
HY = [
    ("H00", dict(), "h1 reference (18 pp, magnets 1.0)"),
    ("H01", dict(AIRGAP=0.5), "gap 0.5"),
    ("H02", dict(AIRGAP=0.5, T_PM_AX=0.8), "gap 0.5, magnets 0.8"),
    ("H03", dict(AIRGAP=0.5, T_PM_AX=1.5), "gap 0.5, magnets 1.5"),
    ("H04", dict(AIRGAP=0.5, POLE_PAIRS=14), "14 pole pairs, gap 0.5"),
    ("H05", dict(AIRGAP=0.5, R_COIL_I=50.0), "smaller ring R50, gap 0.5"),
    ("H06", dict(AIRGAP=0.5, T_PM_AX=2.0, T_INNER=30.0, T_ROTOR=16.0), "magnets 2.0, thicker iron"),
]


def main():
    only = sys.argv[1:] or ["R", "A", "H"]
    jobs = []
    if "R" in only:
        jobs += [(gen_radial, *c) for c in RAD]
    if "A" in only:
        jobs += [(gen_axial, *c) for c in AX]
    if "H" in only:
        jobs += [(gen_hybrid, *c) for c in HY]
    done = {r["id"] for r in C.read_rows()}
    femm.openfemm(1)
    t0 = time.time()
    for gen, cid, over, variant in jobs:
        if cid in done:
            continue
        t = time.time()
        try:
            row = gen.evaluate(cid, over, variant)
        except Exception as e:                                    # noqa: BLE001
            print(f"{cid} FAILED: {e}")
            traceback.print_exc()
            continue
        C.log(row)
        C.plot()
        print(f"{cid} {row['sketch']:9s} {variant[:46]:46s} T {row['torque_Nm']:5.1f} "
              f"m {row['mass_kg']:5.2f} -> {row['Nm_per_kg']:.2f} N*m/kg | EM {100 * row['em_share']:5.1f} % "
              f"field {row['field_boost_pct']:+.0f}/-{row['field_weaken_pct']:.0f} % {row['field_W']:.0f} W | "
              f"B {row['b_peak_T']:.2f} | eff {100 * row['efficiency']:.1f} % | "
              f"{'A' if row['pass_A'] else ''}{'B' if row['pass_B'] else ''}{'basic' if row['pass_basic'] else 'x'} "
              f"({time.time() - t:.0f} s)", flush=True)
    femm.closefemm()
    print(f"total {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
