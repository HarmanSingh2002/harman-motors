"""
Torque-speed envelope of a design at the 48 V bus, from the FEMM full check
(results_<tag>.json: psi_m, L_d, L_q, R, rated / peak torque) and the field
range run (field_range_<tag>.json: no-load flux and rated torque vs rotor field
current).  Concept "two coils per wing": each stator wing carries two equal
coils that the drive reconnects
    series   -> full turns: most torque per amp, lower base speed
    parallel -> half turns: half torque per amp, twice the speed
(an electrical two-speed gearbox), on top of the wireless rotor field
(-4 A weakening ... +8 A boost).  The same two coils on separate inverters give
a fault-tolerant dual drive (one set alone ~ half torque).

dq model: T = 1.5 p (psi(I_f) i_q + (L_d - L_q) i_d i_q) * c(I), with c fitted
so the model matches the FEMM rated and peak torques (saturation).
Voltage limit |V| <= V_dc / sqrt(3) (SVPWM, peak phase); current limit = the
peak current (short-time) or rated current (continuous, J = 5 A/mm^2).

Run: MOTOR_DESIGN=a2t python 02_femm/envelope.py   -> envelope_<tag>.json/.png
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params as P  # noqa: E402

TAG = P.DESIGN_TAG
FIELD = getattr(P, "ROTOR_FIELD", True)       # False (A2-S): magnets only, no field-current axis


def load():
    r = json.load(open(os.path.join(HERE, f"results_{TAG}.json")))
    e = r["electrical"]
    if not FIELD:                              # one flux point: the magnets
        return r, e, [(0.0, e["psi_m_Wb"], r["rotation"]["mean"])]
    f = json.load(open(os.path.join(HERE, f"field_range_{TAG}.json")))
    fields = sorted((c["I_field_A"], c["psi_noload_Wb"], c["torque_mean"]) for c in f["cases"].values())
    return r, e, fields


def build(r, e, fields):
    p = P.POLE_PAIRS
    i_r = P.I_RATED_RMS * math.sqrt(2)
    i_p = P.I_PEAK_RMS * math.sqrt(2)
    fI = np.array([x[0] for x in fields])
    fpsi = np.array([x[1] for x in fields])
    ld, lq, rs = e["L_d_H"], e["L_q_H"], e["R_phase_ohm"]
    psi_rated = float(np.interp(P.I_FIELD_RATED if FIELD else 0.0, fI, fpsi))
    t_rated, t_peak = r["rotation"]["mean"], r["peak"]["torque"]
    lin = lambda i: 1.5 * p * psi_rated * i                       # q-axis linear model
    c_r, c_p = t_rated / lin(i_r), t_peak / lin(i_p)

    def c_of(i):
        return c_r + (c_p - c_r) * (i - i_r) / (i_p - i_r) if i > i_r else c_r

    return dict(p=p, i_r=i_r, i_p=i_p, fI=fI, fpsi=fpsi, ld=ld, lq=lq, rs=rs, c_of=c_of,
                v_lim=P.V_DC / math.sqrt(3))


def best_torque(m, rpm, i_max, k, i_fields):
    """Max torque at speed rpm, winding scale k (1 series, 0.5 parallel)."""
    w = m["p"] * rpm * 2 * math.pi / 60
    best = (0.0, None)
    for i_f in i_fields:
        psi = k * float(np.interp(i_f, m["fI"], m["fpsi"]))
        ld, lq, rs = k * k * m["ld"], k * k * m["lq"], k * k * m["rs"]
        for i in np.linspace(i_max / 24, i_max, 24):
            for g in np.radians(np.linspace(0, 85, 35)):           # current advance into -d
                i_d, i_q = -i * math.sin(g), i * math.cos(g)
                vd = rs * i_d - w * lq * i_q
                vq = rs * i_q + w * (ld * i_d + psi)
                if math.hypot(vd, vq) > m["v_lim"]:
                    continue
                t = 1.5 * m["p"] * (psi * i_q + (ld - lq) * i_d * i_q) * m["c_of"](i)
                if t > best[0]:
                    best = (t, dict(I_field=i_f, i=i, gamma_deg=math.degrees(g)))
    return best


def main():
    r, e, fields = load()
    m = build(r, e, fields)
    speeds = np.arange(0, 6001, 100)
    f_all = [-4.0, 0.0, P.I_FIELD_RATED, 8.0] if FIELD else [0.0]
    f_cont = [-4.0, 0.0, P.I_FIELD_RATED] if FIELD else [0.0]
    cases = {
        "series, peak": (1.0, m["i_p"], f_all),
        "parallel, peak": (0.5, m["i_p"], f_all),
        "series, continuous": (1.0, m["i_r"], f_cont),
        "parallel, continuous": (0.5, m["i_r"], f_cont),
    }
    if FIELD:
        cases["series, peak, field fixed (no wireless control)"] = (1.0, m["i_p"], [P.I_FIELD_RATED])
    out = {"design": TAG, "V_dc": P.V_DC, "I_rated_pk": m["i_r"], "I_peak_pk": m["i_p"],
           "model": "dq + FEMM-fitted saturation factor", "curves": {}}
    for name, (k, imax, ifs) in cases.items():
        tq = [best_torque(m, s, imax, k, ifs)[0] for s in speeds]
        out["curves"][name] = dict(rpm=speeds.tolist(), torque=tq,
                                   power=[t * s * 2 * math.pi / 60 for t, s in zip(tq, speeds)])
        mx = max([s for s, t in zip(speeds, tq) if t > 0.5] or [0])
        print(f"{name:48s} T(0) {tq[0]:5.1f} N*m | max speed {mx:5.0f} rpm | "
              f"max power {max(out['curves'][name]['power']) / 1e3:4.2f} kW", flush=True)
    with open(os.path.join(HERE, f"envelope_{TAG}.json"), "w") as f:
        json.dump(out, f, indent=1)
    plot(out)


def plot(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, ink2, grid = "#191919", "#666666", "#e6e6e6"
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": ink2, "axes.labelcolor": ink2,
                         "xtick.color": ink2, "ytick.color": ink2, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.grid": True, "grid.color": grid,
                         "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
                         "legend.frameon": False})
    sty = {"series, peak": ("#257de0", "-"), "parallel, peak": ("#f47230", "-"),
           "series, continuous": ("#257de0", "--"), "parallel, continuous": ("#f47230", "--"),
           "series, peak, field fixed (no wireless control)": ("#666666", ":")}
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.4))
    for name, c in out["curves"].items():
        col, ls = sty[name]
        ax[0].plot(c["rpm"], c["torque"], color=col, ls=ls, lw=2, label=name)
        ax[1].plot(c["rpm"], [x / 1e3 for x in c["power"]], color=col, ls=ls, lw=2, label=name)
    ax[0].set_title(f"{out['design'].upper()} torque envelope at 48 V (two coils per wing: series / parallel)")
    ax[0].set_xlabel("speed [rpm]")
    ax[0].set_ylabel("torque [N*m]")
    ax[1].set_title("Shaft power")
    ax[1].set_xlabel("speed [rpm]")
    ax[1].set_ylabel("power [kW]")
    ax[0].legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, f"envelope_{out['design']}.png"), dpi=150)


if __name__ == "__main__":
    main()
