"""
Field-control range of a design over a full electrical cycle (3 slices,
24 rotor positions, rated q-axis stator current), at several rotor field
currents -- by default +8 A (boost), rated, 0 A and -4 A (weakening).
Also: no-load flux linkage / back-EMF at each field current (the speed range
the field gives at the 48 V bus) and the lowest magnet flux density along M
(demagnetisation margin when weakening).

Run: MOTOR_DESIGN=a2t python 02_femm/field_range.py
Writes 02_femm/field_range_<tag>.json
"""
import cmath
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import femm_model as M  # noqa: E402
import axial_v1_check as AC  # noqa: E402

P = M.P
M.GAP_CONTOUR_STEP = 10.0
FIELDS = [8.0, P.I_FIELD_RATED, 0.0, -4.0]
N_ROT = 24


def main():
    t0 = time.time()
    M.open_femm()
    mach = AC.Machine()
    p = P.POLE_PAIRS
    period = 360.0 / p
    i_pk = P.I_RATED_RMS * math.sqrt(2)
    # rotor-flux angle and direction (as the full check)
    th6 = [period * k / 6 for k in range(6)]
    sv = [AC.space_vector(mach.run(th, (0, 0, 0), P.I_FIELD_RATED)["psi"]) for th in th6]
    sgn = 1.0 if sum(cmath.phase(sv[k + 1] / sv[k]) for k in range(5)) > 0 else -1.0
    d0 = cmath.phase(sum(v * cmath.exp(-1j * sgn * p * math.radians(th)) for v, th in zip(sv, th6)))
    out = {"design": P.DESIGN_TAG, "I_rated_rms": P.I_RATED_RMS, "speed_rpm": P.SPEED_RATED_RPM,
           "V_dc": P.V_DC, "cases": {}}
    w_e = p * P.SPEED_RATED_RPM * 2 * math.pi / 60
    for f in FIELDS:
        tq, pm_min = [], 9.0
        for k in range(N_ROT):
            th = period * k / N_ROT
            cur = AC.abc(i_pk, d0 + sgn * p * math.radians(th) + sgn * math.pi / 2)
            r = mach.run(th, cur, f, want_b=(k % 6 == 0))
            tq.append(r["torque"])
            if r.get("b"):
                pm_min = min(pm_min, min(b["pm_min_B_along_M"] for b in r["b"]))
        nl = [abs(AC.space_vector(mach.run(th, (0, 0, 0), f)["psi"])) for th in th6[:3]]
        psi = sum(nl) / len(nl)
        emf = psi * w_e
        mean = sum(tq) / N_ROT
        case = dict(I_field_A=f, torque_mean=mean, torque_min=min(tq), torque_max=max(tq),
                    ripple_pk_pk=(max(tq) - min(tq)) / mean, torque=tq, psi_noload_Wb=psi,
                    emf_pk_1500rpm=emf, base_speed_rpm_at_emf_limit=P.SPEED_RATED_RPM * (0.85 * P.V_DC / math.sqrt(3)) / emf,
                    pm_min_B_along_M=pm_min,
                    field_power_W=f ** 2 * P.field_resistance())
        out["cases"][f"{f:+.2f} A"] = case
        print(f"I_f {f:+5.2f} A: torque {mean:6.2f} N*m (min {min(tq):.2f}, max {max(tq):.2f}, "
              f"ripple {100 * case['ripple_pk_pk']:.1f} %) | no-load EMF {emf:5.1f} Vpk @1500 rpm | "
              f"field {case['field_power_W']:5.1f} W | magnets min B along M {pm_min:.2f} T", flush=True)
    ref = out["cases"][f"{P.I_FIELD_RATED:+.2f} A"]["torque_mean"]
    out["range_vs_rated_pct"] = {k: 100 * (c["torque_mean"] / ref - 1) for k, c in out["cases"].items()}
    out["solves"], out["seconds"] = mach.n_solves, time.time() - t0
    mach.cleanup()
    M.close_femm()
    with open(os.path.join(HERE, f"field_range_{P.DESIGN_TAG}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("range vs rated field: " + ", ".join(f"{k} {v:+.1f} %" for k, v in out["range_vs_rated_pct"].items()))


if __name__ == "__main__":
    main()
