"""
R4-SRM with phase-overlap current shaping (torque-sharing function, TSF) -- the
low-ripple control the single-pulse drive search (r4_femm.py) cannot represent.

From the FEMM map r4_maps/srm.npz (psi(theta, i), 9 positions x 16 currents, map
turns basis) via trf_drive.Map: per rotor angle each phase is given a share of the
torque reference (linear TSF, overlap ov between outgoing / incoming phase); its
current is found by inverting T(theta, i).  Then:
  * the reference is scaled to the rated rms current (J 5 A/mm^2) -> rated torque,
  * achieved torque ripple (map torque of the found currents),
  * voltage needed v = w dpsi/dtheta + R i vs the +-540 V bus -> highest speed with TSF,
  * losses: copper, iron (Bertotti on the flux waveforms, as trf_drive), converter
    (1200 V SiC, 0.11 Ohm hot, 16 kHz chopping) -> efficiency.
Writes into 02_femm/r4_results.json -> "R4-SRM"["tsf"].
"""
import json
import math
import os
import sys
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import iron_loss as IL  # noqa: E402
import r4_femm as R  # noqa: E402
import trf_drive as DR  # noqa: E402

OUT = os.path.join(HERE, "r4_results.json")
VDC, R_ON, F_SW, E_SW_A = 540.0, 0.11, 16e3, 10e-6        # SiC: J per edge per A at 540 V (both edges ~)


def out_feas(r):
    return bool(r["v1500"] <= VDC)


def run():
    res = json.load(open(OUT))
    srm = res["R4-SRM"]
    m0 = R.SRM()
    n = srm["drive"]["turns_per_pole"]
    k = n / m0.N
    DR.T = types.SimpleNamespace(N_TURNS=m0.N, NR=m0.NR)
    mp = DR.Map(os.path.join(R.MAPS, "srm.npz"), n, steps=1441)
    Rph = m0.resistance_phase() * k * k
    i_lim = srm["drive"]["I_rms_rated"]
    pitch = mp.pitch
    nt = len(mp.tf) - 1
    tf = mp.tf[:nt]
    ig = mp.ig
    mass = m0.masses()[0]

    def shares(ov, x_on_frac=0.52):
        """share of phase 0 vs rotor angle (0 = aligned); motoring for x in (pitch/2, pitch).
        Cosine-shaped hand-over (smooth di/dtheta)."""
        st = pitch / 3
        x_on = x_on_frac * pitch
        s = np.zeros(nt)
        for j, x in enumerate(tf):
            u = (x - x_on) % pitch
            if u < ov:
                s[j] = 0.5 - 0.5 * math.cos(math.pi * u / ov)
            elif u < st:
                s[j] = 1.0
            elif u < st + ov:
                s[j] = 0.5 + 0.5 * math.cos(math.pi * (u - st) / ov)
        return s

    def solve(t_ref, ov, xo=0.52):
        s = shares(ov, xo)
        cur = np.zeros(nt)
        for j in range(nt):
            tq = mp.Tq[j]
            need = s[j] * t_ref                       # shares of the 3 phases sum to 1 at every angle
            if need <= 1e-9:
                continue
            if tq[-1] < need:
                cur[j] = ig[-1]
                continue
            cur[j] = float(np.interp(need, np.maximum.accumulate(tq), ig))
        # all three phases (shifted by pitch/3)
        sh = nt // 3
        tot = sum(np.array([mp.t_of(j2, cur[j2]) for j2 in range(nt)])[np.roll(np.arange(nt), q * sh)]
                  for q in range(3))
        tot_avg = float(np.mean(tot))
        i_rms = float(np.sqrt(np.mean(cur ** 2)))
        psi = np.array([float(np.interp(cur[j], ig, mp.psi[j])) for j in range(nt)])
        dpsi = np.gradient(psi, tf)
        return dict(cur=cur, torque=tot, T=tot_avg, ripple=float((tot.max() - tot.min()) / max(tot_avg, 1e-9)),
                    i_rms=i_rms, psi=psi, dpsi=dpsi)

    v_of = lambda r, rpm: float(np.max(np.abs(rpm * 2 * math.pi / 60 * r["dpsi"] + Rph * r["cur"])))
    best, cands = None, []
    for xo in (0.52, 0.56, 0.60, 0.64):
        for ov in np.linspace(0.03, 0.15, 5) * pitch:
            lo, hi = 0.1, 200.0
            for _ in range(30):                       # largest reference within the rms current limit
                mid = 0.5 * (lo + hi)
                r = solve(mid, ov, xo)
                lo, hi = (mid, hi) if r["i_rms"] <= i_lim else (lo, mid)
            r = solve(lo, ov, xo)
            r.update(ov_frac=float(ov / pitch), T_ref=lo, x_on=xo, v1500=v_of(r, 1500.0))
            cands.append({k: r[k] for k in ("T", "ripple", "ov_frac", "x_on", "v1500")})
            feas = r["v1500"] <= VDC
            key = (feas, r["ripple"] < 0.25, r["T"] if r["ripple"] < 0.25 else -r["ripple"])
            if best is None or key > best[0]:
                best = (key, r)
    best = best[1]
    r = best
    # voltage feasibility vs speed
    v_need = lambda rpm: float(np.max(np.abs(rpm * 2 * math.pi / 60 * r["dpsi"] + Rph * r["cur"])))
    n_max = 0.0
    for rpm in range(250, 12001, 250):
        if v_need(rpm) <= VDC:
            n_max = rpm
    rpm = 1500.0
    w = rpm * 2 * math.pi / 60
    f1 = rpm / 60 * m0.NR
    p_out = r["T"] * w
    p_cu = 3 * Rph * r["i_rms"] ** 2
    b = r["psi"] / mp.psi_ref * mp.b_ref
    h, e = IL.waveform_loss(b, np.zeros_like(b), f1)
    p_fe = (h + e) * (mass["stator_iron"] + mass["rotor_iron"])
    i_avg = float(np.mean(np.abs(r["cur"])))
    p_conv = 3 * (2 * R_ON * r["i_rms"] ** 2 + F_SW * E_SW_A * i_avg)
    eta = p_out / (p_out + p_cu + p_fe)
    eta_d = p_out / (p_out + p_cu + p_fe + p_conv)
    out = dict(control="linear TSF, overlap %.0f %% of the rotor pitch" % (100 * r["ov_frac"]), T=r["T"],
               ripple=r["ripple"], i_rms=r["i_rms"], i_pk=float(r["cur"].max()), P_out=p_out, P_cu=p_cu, P_fe=p_fe,
               P_conv=p_conv, eff=eta, eff_with_drive=eta_d, v_need_1500=v_need(1500), v_dc=VDC,
               max_rpm_with_tsf=n_max, turns_per_pole=n,
               note="single-pulse drive search gave ripple %.0f %% (r4_femm.py)" % (100 * srm["drive"]["rated"]["ripple"]),
               x_on_frac=r["x_on"], feasible_1500=out_feas(r), candidates=cands)
    srm["tsf"] = out
    json.dump(res, open(OUT, "w"), indent=1, default=float)
    print(f"R4-SRM TSF: T {r['T']:.2f} N*m at {r['i_rms']:.1f} A rms (limit {i_lim:.1f}), ripple {100 * r['ripple']:.1f} %, "
          f"overlap {100 * r['ov_frac']:.0f} % pitch; eff {100 * eta:.1f} % (with SiC drive {100 * eta_d:.1f} %); "
          f"Cu {p_cu:.0f} W, iron {p_fe:.0f} W, conv {p_conv:.0f} W; V need {out['v_need_1500']:.0f} V at 1500 rpm, "
          f"TSF up to {n_max:.0f} rpm on 540 V", flush=True)


if __name__ == "__main__":
    run()
