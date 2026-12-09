"""
Sketch 1 (radial Harman motor) design sweep.

For each candidate design (overrides of params_radial), at rated current
density.  Stage 1 held the magnet mass fixed (MAGNET_KG); stage 2+ keep the
given magnet thicknesses and size the active length so that the rated torque
is exactly T_TARGET (2D torque is proportional to length), then report the
mass and N*m/kg at that length:
  rated torque  -- q-axis current, mean of 3 rotor positions (WST torque)
  peak case     -- 2x current + boost field: peak |B| per iron part
  mass          -- params_radial.mass_estimate()
  copper loss and efficiency at the rated speed (copper only)

Run:  python 02_femm/radial_sweep.py <stage>
(one FEMM job at a time -- see CLAUDE.md).  Appends to radial_sweep.json.
"""
import cmath
import itertools
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import radial_model as RM  # noqa: E402

R = RM.R
A120 = cmath.exp(2j * math.pi / 3)
MAGNET_KG = 0.37
T_TARGET = 14.2
WORK = os.path.join(HERE, "_work_radial.fem")
BASE = {k: getattr(R, k) for k in dir(R) if k.isupper()}


def sv(v):
    return (2 / 3) * (v[0] + A120 * v[1] + A120 ** 2 * v[2])


def apply(over, fix_magnets=True):
    for k, v in BASE.items():
        setattr(R, k, v)
    for k, v in over.items():
        setattr(R, k, v)
    R.update()
    # stage 1 only: scale both magnet rings (ratio kept) to the magnet mass target
    for _ in range(30 if fix_magnets else 0):
        m = R.pm_mass_kg()
        if abs(m - MAGNET_KG) < 1e-4:
            break
        f = MAGNET_KG / m
        R.T_HALBACH *= f
        R.T_PM_OUT *= f
        R.update()


def evaluate(over, size_to_target=False):
    apply(over, fix_magnets=not size_to_target)
    m = RM.Model()
    pp = R.POLE_PAIRS
    i_pk = R.I_RATED_RMS * math.sqrt(2)
    tq = []
    for th in (0.0, 7.5, 15.0):
        m.build_and_solve(th, (0, 0, 0), R.I_FIELD_RATED, True, WORK)
        d = cmath.phase(sv(m.flux_linkages()))
        cur = [i_pk * math.cos(d + math.pi / 2 - k * 2 * math.pi / 3) for k in range(3)]
        th_used = m.build_and_solve(th, cur, R.I_FIELD_RATED, True, WORK)
        tq.append(m.torque())
    t_rated = sum(tq) / len(tq)
    cur = [2 * i_pk * math.cos(d + math.pi / 2 - k * 2 * math.pi / 3) for k in range(3)]
    th_used = m.build_and_solve(15.0, cur, R.I_FIELD_BOOST, True, WORK)
    t_peak = m.torque()
    b = m.b_report(th_used)
    length_scale = 1.0
    if size_to_target:
        # torque and every per-length quantity scale with L; re-size to T_TARGET
        length_scale = T_TARGET / t_rated
        R.L_ACTIVE *= length_scale
        R.update()
        t_rated, t_peak = T_TARGET, t_peak * length_scale
    mass = R.mass_estimate()
    w = R.SPEED_RATED_RPM * 2 * math.pi / 60
    p_cu = 3 * R.I_RATED_RMS ** 2 * R.stator_phase_resistance() + R.I_FIELD_RATED ** 2 * R.field_resistance()
    p_out = t_rated * w
    b_iron = max(b["stator_face"], b["stator_body"], b["rotor_face"], b["rotor_body"], b["back_iron"])
    return dict(over=over, T_HALBACH=R.T_HALBACH, T_PM_OUT=R.T_PM_OUT, OD=2 * R.R_HOUSING[1],
                L_ACTIVE=R.L_ACTIVE, magnets_kg=R.pm_mass_kg(),
                torque_rated=t_rated, torque_peak=t_peak, mass=mass["total"],
                Nm_per_kg=t_rated / mass["total"], p_cu=p_cu,
                eff_cu=p_out / (p_out + p_cu), b=b, b_iron_max=b_iron,
                ok=b_iron < R.B_IRON_LIMIT and b["halbach_min_B_along_M"] > 0.1
                and b["outer_pm_min_B_along_M"] > 0.1)


STAGES = {
    # stage 1: diameter x length x stator depth, unsaturating tooth / back-iron settings
    "1": [dict(R_HUB_O=rh, L_ACTIVE=L, T_STATOR=ts, TOOTH_FRAC=0.6, SHOE_FRAC_S=0.85,
               POLE_FRAC=0.65, SHOE_FRAC_R=0.9, T_BACK_IRON=8.0)
          for rh, L, ts in itertools.product((21.0, 30.0, 40.0), (30.0, 45.0), (18.0, 24.0))],
    # stage 2: straight teeth / poles (no shoe overhang), back iron ~ radius,
    # magnet thicknesses swept; every design sized to T_TARGET by its length
    "2": [dict(R_HUB_O=rh, T_STATOR=ts, T_HALBACH=th, T_PM_OUT=tp, L_ACTIVE=40.0,
               TOOTH_FRAC=0.62, SHOE_FRAC_S=0.62, T_SHOE_S=1.0,
               POLE_FRAC=0.62, SHOE_FRAC_R=0.62, T_SHOE_R=1.0,
               T_BACK_IRON=round(4.0 + 0.12 * rh, 1))
          for rh, ts, th, tp in itertools.product((25.0, 35.0), (20.0, 28.0), (3.0, 5.0), (1.5, 3.0))],
    # stage 3: wider teeth / poles to bring the tooth faces under 1.65 T at peak
    "3": [dict(R_HUB_O=rh, T_STATOR=ts, T_HALBACH=5.0, T_PM_OUT=tp, L_ACTIVE=40.0,
               TOOTH_FRAC=tf, SHOE_FRAC_S=tf, T_SHOE_S=1.0,
               POLE_FRAC=0.70, SHOE_FRAC_R=0.70, T_SHOE_R=1.0,
               T_BACK_IRON=round(5.0 + 0.12 * rh, 1))
          for rh, ts, tp, tf in itertools.product((25.0, 30.0), (28.0, 32.0), (2.0, 3.0), (0.70, 0.76))],
}


def main():
    stage = sys.argv[1] if len(sys.argv) > 1 else "1"
    path = os.path.join(HERE, "radial_sweep.json")
    rows = json.load(open(path)) if os.path.exists(path) else []
    RM.open_femm()
    t0 = time.time()
    for over in STAGES[stage]:
        r = evaluate(over, size_to_target=(stage != "1"))
        r["stage"] = stage
        rows.append(r)
        b = r["b"]
        print(f"{json.dumps(over)}\n   L {r['L_ACTIVE']:5.1f} mm, magnets {r['magnets_kg']:.2f} kg | "
              f"T {r['torque_rated']:5.2f} N*m (peak {r['torque_peak']:5.1f}) "
              f"mass {r['mass']:4.2f} kg -> {r['Nm_per_kg']:4.2f} N*m/kg | OD {r['OD']:.0f} | "
              f"Cu {r['p_cu']:4.0f} W eff_cu {100 * r['eff_cu']:4.1f} % | B peak: st face "
              f"{b['stator_face']:.2f} body {b['stator_body']:.2f} rot face {b['rotor_face']:.2f} "
              f"body {b['rotor_body']:.2f} BI {b['back_iron']:.2f} | PM min "
              f"{min(b['halbach_min_B_along_M'], b['outer_pm_min_B_along_M']):.2f} | "
              f"mag t {r['T_HALBACH']:.2f}/{r['T_PM_OUT']:.2f} {'OK' if r['ok'] else 'X'}",
              flush=True)
        with open(path, "w") as f:
            json.dump(rows, f, indent=1)
    RM.close_femm()
    for ext in (".fem", ".ans"):
        if os.path.exists(WORK[:-4] + ext):
            os.remove(WORK[:-4] + ext)
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
