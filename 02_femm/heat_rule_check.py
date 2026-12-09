"""
Heat-rule check (A2-T): is a watt of copper heat worth more in the rotor field
coils or in the stator?

  baseline   rated stator current, rated field current   (field_range_a2t.json)
  realloc    field current 0, stator current raised so that stator copper loss
             = baseline stator + field copper loss (same total copper heat)
  realloc_h  the same, but the rotor field coils turned into extra heat-free
             room is NOT modelled (geometry unchanged; conservative)

Rated q-axis sine stator current, 3 slices, 24 rotor positions (as field_range.py).
Run: MOTOR_DESIGN=a2t python 02_femm/heat_rule_check.py
(one FEMM job at a time -- see CLAUDE.md).  Writes 02_femm/heat_rule_<tag>.json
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
N_ROT = 24


def main():
    t0 = time.time()
    tag = P.DESIGN_TAG
    base = json.load(open(os.path.join(HERE, f"results_{tag}.json")))["electrical"]
    fr = json.load(open(os.path.join(HERE, f"field_range_{tag}.json")))
    T_base = fr["cases"][f"{P.I_FIELD_RATED:+.2f} A"]["torque_mean"]
    T_zero = fr["cases"]["+0.00 A"]["torque_mean"]
    p_s, p_f = base["P_cu_stator_W"], base["P_field_W"]
    scale = math.sqrt((p_s + p_f) / p_s)
    M.open_femm()
    mach = AC.Machine()
    p = P.POLE_PAIRS
    period = 360.0 / p
    th6 = [period * k / 6 for k in range(6)]
    sv = [AC.space_vector(mach.run(th, (0, 0, 0), P.I_FIELD_RATED)["psi"]) for th in th6]
    sgn = 1.0 if sum(cmath.phase(sv[k + 1] / sv[k]) for k in range(5)) > 0 else -1.0
    d0 = cmath.phase(sum(v * cmath.exp(-1j * sgn * p * math.radians(th)) for v, th in zip(sv, th6)))
    i_pk = P.I_RATED_RMS * math.sqrt(2) * scale
    tq = []
    for k in range(N_ROT):
        th = period * k / N_ROT
        cur = AC.abc(i_pk, d0 + sgn * p * math.radians(th) + sgn * math.pi / 2)
        tq.append(mach.run(th, cur, 0.0)["torque"])
        print(f"pos {k}: {tq[-1]:.2f} N*m", flush=True)
    T_re = sum(tq) / N_ROT
    mach.cleanup()
    M.close_femm()
    out = dict(design=tag, copper_heat_W=p_s + p_f, stator_cu_base_W=p_s, field_cu_base_W=p_f,
               stator_current_scale=scale, I_rms_realloc=P.I_RATED_RMS * scale,
               torque_base=T_base, torque_field_off_same_stator_current=T_zero,
               torque_realloc=T_re, torque_realloc_min=min(tq), torque_realloc_max=max(tq),
               gain_realloc_pct=100 * (T_re / T_base - 1),
               rotor_marginal_mNm_per_W=None, seconds=time.time() - t0, torque=tq)
    with open(os.path.join(HERE, f"heat_rule_{tag}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"same copper heat {p_s + p_f:.1f} W: rotor field on {T_base:.2f} N*m | field off, heat in stator "
          f"(x{scale:.3f} current) {T_re:.2f} N*m ({out['gain_realloc_pct']:+.1f} %)")


if __name__ == "__main__":
    main()
