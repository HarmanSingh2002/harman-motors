"""
Fine-step torque-ripple check (Pass 10).  The full check (axial_v1_check.py)
samples 24 rotor positions per electrical cycle: 1.5 deg on the 24-slot /
20-pole motors, which only gives 2 samples per 3 deg cogging period and
under-reads the ripple.  Here every motor is sampled at 6 points per cogging
period at rated load (q-axis current, rated field where there is one), all
radial slices:
  24 / 20 (a2t, a2s, h3)  cogging 3 deg     -> 0.5 deg steps over one 36 deg electrical cycle
  30 / 28 (ev1)           cogging 0.857 deg -> 0.143 deg steps over two 4.29 deg torque periods
                          (lcm of the cogging and the 6th-harmonic periods; 0.5 deg would alias)
Current angle / rotation sense / 6-phase set offset are taken from the full
check (results_<tag>.json, no_load).  Adds "ripple_fine" to results_<tag>.json.
S-series (s1 / s2 / s3, Pass 16): same method; no_load comes from s_series.py final (results_<tag>.json),
which has no 24-point rotation sweep; "ripple_fine" is also written to results_s_series.json[<tag>].

Run:  MOTOR_DESIGN=<tag> python 02_femm/ripple_check.py
(one FEMM job at a time -- see CLAUDE.md)
"""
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


def main():
    t0 = time.time()
    tag = P.DESIGN_TAG
    path = os.path.join(HERE, f"results_{tag}.json")
    res = json.load(open(path))
    nl = res["no_load"]
    if AC.SIX:
        AC.SHIFT[0] = math.radians(nl["set2_shift_deg"])
    p = P.POLE_PAIRS
    sgn = nl["direction"]
    d0 = math.radians(nl["delta0_deg"])
    cog = 360.0 / math.lcm(P.N_SLOTS, P.N_POLES)
    el = 360.0 / p
    step = cog / 6.0
    if step >= 0.5 - 1e-9:
        step, window = 0.5, el
    else:
        window = 2 * el / 6.0                       # two 6th-harmonic periods = lcm with the cogging
    n = int(round(window / step))
    i_pk = P.I_RATED_RMS * math.sqrt(2)
    i_f = P.I_FIELD_RATED if AC.FIELD else 0.0
    mach = AC.Machine()
    M.open_femm()
    tq = []
    for k in range(n):
        th = k * step
        cur = AC.drive(i_pk, d0 + sgn * p * math.radians(th) + sgn * math.pi / 2)
        tq.append(mach.run(th, cur, i_f)["torque"])
        if k % 6 == 5:
            print(f"  {tag} {k + 1}/{n} positions ({time.time() - t0:.0f} s)", flush=True)
    M.close_femm()
    mach.cleanup()
    mean = sum(tq) / n
    old = res["rotation"]
    res = json.load(open(path))                    # re-read: keep anything written meanwhile
    res["ripple_fine"] = dict(
        step_deg=step, window_deg=window, cogging_period_deg=cog, samples_per_cogging_period=cog / step,
        theta_deg=[k * step for k in range(n)], torque=tq, mean=mean, min=min(tq), max=max(tq),
        ripple_pk_pk=(max(tq) - min(tq)) / mean,
        coarse_24pt=(dict(step_deg=old["theta_deg"][1], mean=old["mean"], ripple_pk_pk=old["ripple_pk_pk"])
                     if "theta_deg" in old else None),
        I_rated_rms=P.I_RATED_RMS, I_field=i_f, seconds=time.time() - t0,
        method="0.5 deg steps over one electrical cycle, rated current, rotor angle and 6-phase current angle "
               "advanced together, all radial slices; simulated (FEMM)")
    with open(path, "w") as fh:
        json.dump(res, fh, indent=1)
    if tag in ("s1", "s2", "s3"):
        sp = os.path.join(HERE, "results_s_series.json")
        S = json.load(open(sp))
        S[tag]["ripple_fine"] = res["ripple_fine"]
        with open(sp, "w") as fh:
            json.dump(S, fh, indent=1)
    ref = (f"24-point check: {old['mean']:.2f} N*m, {100 * old['ripple_pk_pk']:.1f} %" if "theta_deg" in old
           else f"rated torque on file {old['mean']:.2f} N*m")
    print(f"{tag}: {step:.3f} deg steps x {n} -> mean {mean:.2f} N*m, ripple {100 * (max(tq) - min(tq)) / mean:.1f} % "
          f"pk-pk ({ref})  [{time.time() - t0:.0f} s]")


if __name__ == "__main__":
    main()
