"""
A2-S iron + magnet losses vs load current (for the HVAC fan study, 02_femm/a2s_hvac.py).

The full check (axial_v1_check.py) gives the losses only at rated current.  A fan
runs mostly at low torque, so this repeats the loss sweeps at 0, 50 and 100 % of
rated current with the quick settings (12 stator positions per electrical cycle,
36 rotor-frame positions on the mid slice, scaled) and stores the RATIOS to the
quick rated case; a2s_hvac.py applies them to the full-resolution rated values.
The B waveforms are kept per collector, so losses at any speed come from the
same solutions (IL loss(f) is evaluated at several frequencies).

Run:  MOTOR_DESIGN=a2s python 02_femm/a2s_partload_loss.py
Writes 02_femm/a2s_partload_loss.json
"""
import json
import math
import os
import sys
import time

os.environ.setdefault("MOTOR_DESIGN", "a2s")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import axial_v1_check as AV  # noqa: E402

M, P, IL = AV.M, AV.P, AV.IL
assert P.DESIGN_TAG == "a2s", P.DESIGN_TAG
RES = json.load(open(os.path.join(HERE, "results_a2s.json")))
SPEEDS = [150, 300, 450, 600, 750, 900, 1050, 1200, 1350, 1500]


def main():
    t0 = time.time()
    nl = RES["no_load"]
    AV.SHIFT[0] = math.radians(nl["set2_shift_deg"])
    sgn, delta0 = nl["direction"], math.radians(nl["delta0_deg"])
    p = P.POLE_PAIRS
    period = 360.0 / p

    def delta(th):
        return delta0 + sgn * p * math.radians(th)

    mach = AV.Machine()
    M.open_femm()
    out = {}
    for s in (0.0, 0.5, 1.0):
        i_pk = s * P.I_RATED_RMS * math.sqrt(2)
        st = IL.StatorCollector(P, AV.femm)
        for k in range(12):
            th = period * k / 12
            mach.run(th, AV.drive(i_pk, delta(th) + sgn * math.pi / 2), 0.0, probe=st.sample)
        rt = IL.RotorCollector(P, AV.femm)
        mid = [len(mach.slices) // 2]
        for k in range(36):
            th = 180.0 * k / 36
            mach.run(th, AV.drive(i_pk, delta(th) + sgn * math.pi / 2), 0.0, probe=rt.sample, only=mid)
        rows = {}
        for n in SPEEDS:
            ls = st.loss(p * n / 60.0, P.DENSITY["steel"])
            lr = rt.loss(2 * n / 60.0, P.DENSITY["steel"], solid_back_iron=not P.BACK_IRON_LAMINATED,
                         back_iron_sigma=P.BACK_IRON_SIGMA, back_iron_mu_r=P.BACK_IRON_MU_R_AC,
                         pm_segments=P.PM_SEGMENTS)
            lr = {key: v * len(mach.slices) for key, v in lr.items()}
            rows[n] = dict(stator=ls["total"], pole=lr["pole"], back_iron=lr["back_iron"], magnets=lr["magnets"])
        out[f"{s:.1f}"] = rows
        r = rows[1500]
        print(f"I = {100 * s:3.0f} %: at 1500 rpm stator {r['stator']:.1f} W, poles {r['pole']:.1f} W, "
              f"back iron {r['back_iron']:.1f} W, magnets {r['magnets']:.1f} W  ({time.time() - t0:.0f} s)", flush=True)
    M.close_femm()
    mach.cleanup()
    json.dump(dict(note="quick-resolution losses [W] vs speed at 0/50/100 % rated current; use ratios to the "
                        "1.0 case at 1500 rpm with the full results_a2s.json rated values",
                   speeds=SPEEDS, losses=out), open(os.path.join(HERE, "a2s_partload_loss.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
