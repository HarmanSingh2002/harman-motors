"""
Option 2 of order_switch_study.py: A2-T with its rotor coils SWITCHED (a
5-phase rotor winding at 24 x rev/s) on top of a per-coil (6-phase) stator
drive -- time-stepped quasi-static check on all 3 radial slices.

Drives are built from FEMM flux linkages, one circuit per coil (CoilSlice):
  stator  each coil a sine in phase with its own no-load EMF (= dual
          three-phase on 24 slots / 20 poles), current angle tuned
  rotor   heat-optimal currents i_j ~ g_j = d(psi_j)/d(theta) at fixed
          currents (co-energy: dT/di_j = g_j), taken with the stator at full
          current and the rotor off, over one 15 deg period, kept as DC +
          the 24/rev and 48/rev harmonics (what a rotor inverter would
          synthesise); heat split from the linear optimum
          x* = G_r / (G_s + G_r),  G = sum g^2 / R
Cases, all at the A2-T rated copper heat (results_a2t.json):
  A  rotor off, stator per coil (the A2-S drive on the A2-T geometry)
  B  stator per coil + switched rotor at x*

Symmetry: with a per-coil stator drive and a 24/rev rotor drive the whole
machine state at theta + 15 deg (one slot pitch) is the state at theta turned
by 15 deg, so one 15 deg window (30 steps of 0.5 deg) gives the full torque,
power-flow and rotor-frame waveforms; stator-tooth waveforms over a 36 deg
electrical period are rebuilt from neighbouring teeth.

Outputs at 1500 rpm (and per rad/s): mean torque / ripple, power flow
(stator port, rotor port, check against T*w), rotor phase voltages and
currents, rotor + stator iron and magnet losses (iron_loss.py), rotor
inverter and wireless-link power needed, efficiency.

Run:  python 02_femm/rotor_switch_drive.py
(one FEMM job at a time -- see CLAUDE.md).  Writes 02_femm/rotor_switch_drive.json/.png
"""
import cmath
import json
import math
import os
import sys
import time

import numpy as np

os.environ["MOTOR_DESIGN"] = "a2t"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import femm_model as M  # noqa: E402
import order_switch_study as OS  # noqa: E402
import iron_loss as IL  # noqa: E402
import femm  # noqa: E402

P = M.P
OUT = os.path.join(HERE, "rotor_switch_drive.json")
N_SL = P.N_FEMM_SLICES
PP = P.POLE_PAIRS
WIN = 360.0 / P.N_SLOTS                  # 15 deg: symmetry window = rotor-frame period
H_ROT = P.N_SLOTS                        # rotor-frame fundamental, per revolution
N_W = 30                                 # steps in the window (0.5 deg)
N_G = 12                                 # gradient positions in the window
DTH = 0.6                                # deg, +- step for d(psi)/d(theta)
R_S, R_F, HEAT = OS.R_S, OS.R_F, OS.HEAT
RPM = 1500.0
IPT_W = P.IPT_P_PEAK                     # A2-T wireless link rating (W)
ETA_ROTOR_INV = 0.95                     # rotor inverter + IPT converter, assumed


class Stack:
    """All radial slices with one FEMM circuit per coil; torque / psi summed."""

    def __init__(self):
        self.sl = [OS.CoilSlice(k, 0.0) for k in range(N_SL)]
        for s in self.sl:
            s.regions(0.0)
        self.coils = self.sl[0].coils
        self.stator = [c[0] for c in self.coils if c[1] == "S"]
        self.rotor = [c[0] for c in self.coils if c[1] == "R"]
        self.path = [os.path.join(HERE, f"_work_rsd{k}.fem") for k in range(N_SL)]
        self.n = 0

    def solve(self, theta, cur, probes=(), only=None):
        t_sum, psi = 0.0, {}
        for k, s in enumerate(self.sl):
            if only is not None and k not in only:
                continue
            th = theta
            for attempt in range(4):
                try:
                    used = s.build(th, cur)
                    femm.mi_saveas(self.path[k])
                    femm.mi_analyze(1)
                    femm.mi_loadsolution()
                    break
                except Exception:                       # noqa: BLE001  (rare mesher failure)
                    if attempt == 3:
                        raise
                    th += math.degrees(0.12 / s.r)
            self.n += 1
            t_sum += s.force_wst() * s.r * 1e-3
            for c in s.coils:
                psi[c[0]] = psi.get(c[0], 0.0) + femm.mo_getcircuitproperties(c[0])[2]
            for piece, parent, frac in s.split:
                psi[parent] += frac * femm.mo_getcircuitproperties(piece)[2]
            for pr in probes:
                pr.sample(k, s, used)
        return t_sum, psi

    def cleanup(self):
        for p in self.path:
            for ext in (".fem", ".ans"):
                f = p[:-4] + ext
                if os.path.exists(f):
                    os.remove(f)


def heat(cur):
    return sum((R_S if c.startswith("stator") else R_F) * v * v for c, v in cur.items())


def main():
    t0 = time.time()
    M.open_femm()
    st = Stack()
    res = dict(design="a2t", heat_W=HEAT, R_stator_coil=R_S, R_rotor_coil=R_F, window_deg=WIN,
               steps=N_W, slices=N_SL)

    # ---- 1. stator coil EMF phases (no load, mid slice, one electrical period)
    zero = {c[0]: 0.0 for c in st.coils}
    ths = [360.0 / PP * n / 6 for n in range(6)]
    psis = [st.solve(th, zero, only=[1])[1] for th in ths]
    u = {}
    for c in st.stator:
        Psi = sum(p[c] * cmath.exp(-1j * PP * math.radians(th)) for p, th in zip(psis, ths)) / 3
        u[c] = 1j * Psi / abs(Psi)                        # EMF direction (d psi / d theta)
    n_s = len(st.stator)

    def stator_cur(theta, watts, gamma):
        amp = math.sqrt(2 * watts / (n_s * R_S))
        e = cmath.exp(1j * (PP * math.radians(theta) + gamma))
        return {c: amp * (u[c] * e).real for c in st.stator}

    # current angle: torque at one position, mid slice, full heat
    scan = []
    for g in (-30, -15, 0, 15, 30):
        cur = dict(zero, **stator_cur(1.0, HEAT, math.radians(g)))
        scan.append((st.solve(1.0, cur, only=[1])[0], g))
        print(f"  gamma {g:+3d} deg: {scan[-1][0] * N_SL:.2f} N*m (mid x {N_SL})", flush=True)
    t_m, g_m = max(scan)
    k = [g for _, g in scan].index(g_m)
    if 0 < k < len(scan) - 1:                             # parabola through the best three
        y0, y1, y2 = scan[k - 1][0], scan[k][0], scan[k + 1][0]
        g_m += 15 * 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
    gamma = math.radians(g_m)
    res["stator_current_angle_deg"] = g_m
    print(f"[1] stator per-coil drive: best current angle {g_m:+.1f} deg ({time.time() - t0:.0f} s)", flush=True)

    # ---- 2. torque gradients g = d(psi)/d(theta) at fixed currents (rotor off, stator full heat)
    tg = [WIN * n / N_G for n in range(N_G)]
    G = {c: [] for c in zero}
    for th in tg:
        cur = dict(zero, **stator_cur(th, HEAT, gamma))
        _, pp_ = st.solve(th + DTH, cur)
        _, pm_ = st.solve(th - DTH, cur)
        for c in zero:
            G[c].append((pp_[c] - pm_[c]) / math.radians(2 * DTH))
        print(f"  gradient @ {th:5.2f} deg done ({time.time() - t0:.0f} s)", flush=True)
    th_g = np.radians(np.array(tg))
    harm = {}
    for c in st.rotor:
        g = np.array(G[c])
        harm[c] = [g.mean()] + [2 * np.mean(g * np.exp(-1j * h * H_ROT * th_g)) for h in (1, 2)]

    def g_rotor(c, theta):                               # DC + 24/rev + 48/rev model
        h = harm[c]
        th = math.radians(theta)
        return (h[0] + (h[1] * cmath.exp(1j * H_ROT * th)).real
                + (h[2] * cmath.exp(2j * H_ROT * th)).real)

    gs = float(np.mean([sum(G[c][n] ** 2 for c in st.stator) / R_S for n in range(N_G)]))
    gr_full = float(np.mean([sum(G[c][n] ** 2 for c in st.rotor) / R_F for n in range(N_G)]))
    fine = np.linspace(0, WIN, 120, endpoint=False)
    gr = float(np.mean([sum(g_rotor(c, th) ** 2 for c in st.rotor) / R_F for th in fine]))
    x_opt = gr / (gs + gr)
    p_dc = sum(abs(harm[c][0]) ** 2 for c in st.rotor)
    p_h1 = sum(abs(harm[c][1]) ** 2 / 2 for c in st.rotor)
    p_h2 = sum(abs(harm[c][2]) ** 2 / 2 for c in st.rotor)
    phases = sorted({round((math.degrees(cmath.phase(harm[c][1])) % 180.0) / 36.0) % 5 for c in st.rotor})
    res["gradients"] = dict(
        G_stator=gs, G_rotor=gr, G_rotor_all_harmonics=gr_full, x_opt=x_opt,
        T_linear_stator_only=math.sqrt(HEAT * gs), T_linear_opt=math.sqrt(HEAT * (gs + gr)),
        rotor_waveform_power_share=dict(dc=p_dc / (p_dc + p_h1 + p_h2), h24=p_h1 / (p_dc + p_h1 + p_h2),
                                        h48=p_h2 / (p_dc + p_h1 + p_h2)),
        rotor_phase_groups=len(phases),
        rotor_harmonics={c: [[v.real, v.imag] for v in [complex(x) for x in harm[c]]] for c in st.rotor})
    print(f"[2] gradients: linear model stator-only {math.sqrt(HEAT * gs):.2f} N*m, optimum "
          f"{math.sqrt(HEAT * (gs + gr)):.2f} N*m at rotor heat share {100 * x_opt:.1f} % | rotor waveform "
          f"DC {100 * p_dc / (p_dc + p_h1 + p_h2):.0f} %, 24/rev {100 * p_h1 / (p_dc + p_h1 + p_h2):.0f} %, "
          f"48/rev {100 * p_h2 / (p_dc + p_h1 + p_h2):.0f} % | {len(phases)} rotor phase groups "
          f"({time.time() - t0:.0f} s)", flush=True)

    # ---- 3. time-stepped window, cases A and B
    def rotor_cur(theta, watts):
        raw = {c: g_rotor(c, theta) for c in st.rotor}
        mean_heat = np.mean([sum(R_F * g_rotor(c, th) ** 2 for c in st.rotor) for th in fine])
        s = math.sqrt(watts / mean_heat) if watts > 0 else 0.0
        return {c: s * v for c, v in raw.items()}

    win = [WIN * n / N_W for n in range(N_W)]
    cases = {"A_rotor_off": 0.0, "B_rotor_switched": x_opt}
    for name, x in cases.items():
        sc, rc = IL.StatorCollector(P, femm), IL.RotorCollector(P, femm)
        tq, psi_t, cur_t = [], [], []
        for th in win:
            cur = dict(zero, **stator_cur(th, (1 - x) * HEAT, gamma))
            cur.update(rotor_cur(th, x * HEAT))
            t_, ps = st.solve(th, cur, probes=(sc, rc))
            tq.append(t_)
            psi_t.append(ps)
            cur_t.append(cur)
        res[name] = analyse(st, win, tq, psi_t, cur_t, sc, rc, x)
        r = res[name]
        print(f"[3] {name}: T {r['torque_mean']:.2f} N*m (ripple {100 * r['ripple_pk_pk']:.1f} %), "
              f"heat {r['copper_W']:.1f} W (rotor {r['rotor_copper_W']:.1f}) | power per rad/s: stator "
              f"{r['P_stator_per_rad_s']:.2f}, rotor {r['P_rotor_per_rad_s']:.2f} (sum vs T "
              f"{100 * r['power_balance_error']:+.1f} %) | at {RPM:.0f} rpm rotor port {r['at_rpm']['P_rotor_em_W']:.0f} W, "
              f"rotor iron+magnet {r['at_rpm']['rotor_iron_W']['total']:.1f} W, stator iron "
              f"{r['at_rpm']['stator_iron_W']['total']:.1f} W, eff {100 * r['at_rpm']['efficiency']:.1f} % "
              f"({time.time() - t0:.0f} s)", flush=True)
        with open(OUT, "w") as fh:
            json.dump(res, fh, indent=1)

    M.close_femm()
    st.cleanup()
    a, b = res["A_rotor_off"], res["B_rotor_switched"]
    res["summary"] = dict(
        T_A=a["torque_mean"], T_B=b["torque_mean"], gain_B_vs_A_pct=100 * (b["torque_mean"] / a["torque_mean"] - 1),
        T_A2T_rated=json.load(open(os.path.join(HERE, "results_a2t.json")))["rotation"]["mean"],
        rotor_port_W_per_krpm=b["P_rotor_per_rad_s"] * 1000 * 2 * math.pi / 60,
        max_rpm_on_ipt_link=b["max_rpm_on_link"], solves=st.n, seconds=time.time() - t0)
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    plot(res)
    s = res["summary"]
    print(f"\nA rotor off {s['T_A']:.2f} N*m | B rotor switched {s['T_B']:.2f} N*m ({s['gain_B_vs_A_pct']:+.1f} %) | "
          f"A2-T rated {s['T_A2T_rated']:.2f} | rotor port {s['rotor_port_W_per_krpm']:.0f} W per 1000 rpm -> "
          f"the {IPT_W:.0f} W link carries it up to {s['max_rpm_on_ipt_link']:.0f} rpm | "
          f"{st.n} solves, {time.time() - t0:.0f} s")


def analyse(st, win, tq, psi_t, cur_t, sc, rc, x):
    n = len(win)
    dth = math.radians(win[1] - win[0])
    w = RPM * 2 * math.pi / 60
    tq = np.array(tq)

    def stator_idx(c):
        name, k = c.rsplit("_", 1)
        return name, int(k)

    def psi_at(c, i):
        """psi of coil c at window step i (may be -1 or n): use the 15 deg symmetry."""
        if 0 <= i < n:
            return psi_t[i][c]
        if c.startswith("rotor"):
            return psi_t[i % n][c]                         # rotor frame: periodic
        name, k = stator_idx(c)                            # stator: coil k at +15 deg = coil k-1 now
        shift = 1 if i >= n else -1
        return psi_t[i % n][f"{name}_{(k - shift) % P.N_SLOTS}"]

    def dpsi(c, i):
        return (psi_at(c, i + 1) - psi_at(c, i - 1)) / (2 * dth)

    p_s = np.array([sum(cur_t[i][c] * dpsi(c, i) for c in st.stator) for i in range(n)])
    p_r = np.array([sum(cur_t[i][c] * dpsi(c, i) for c in st.rotor) for i in range(n)])
    cu_r = float(np.mean([sum(R_F * cur_t[i][c] ** 2 for c in st.rotor) for i in range(n)]))
    cu_s = float(np.mean([sum(R_S * cur_t[i][c] ** 2 for c in st.stator) for i in range(n)]))
    out = dict(rotor_heat_share=x, theta_deg=win, torque=tq.tolist(), torque_mean=float(tq.mean()),
               ripple_pk_pk=float((tq.max() - tq.min()) / tq.mean()), copper_W=cu_s + cu_r,
               rotor_copper_W=cu_r, stator_copper_W=cu_s,
               P_stator_per_rad_s=float(p_s.mean()), P_rotor_per_rad_s=float(p_r.mean()),
               power_balance_error=float((p_s.mean() + p_r.mean()) / tq.mean() - 1))
    # rotor coil voltages and phase grouping (coils with the same 24/rev current phase, +-)
    if x > 0:
        cur = np.array([[cur_t[i][c] for c in st.rotor] for i in range(n)])        # n x 20
        v = np.array([[R_F * cur_t[i][c] + w * dpsi(c, i) for c in st.rotor] for i in range(n)])
        f1 = np.fft.rfft(cur, axis=0)[1]
        ang = np.degrees(np.angle(f1))
        groups = {}                                   # 10 current directions every 36 deg, +- folded
        for j, a in enumerate(ang):
            groups.setdefault(round((a % 180.0) / 36.0) % 5, []).append(j)
        ph_i, ph_v = [], []                           # coils of a phase in series (sign-corrected)
        for members in groups.values():
            ref = cur[:, members[0]]
            sg = [float(np.sign(np.dot(cur[:, j], ref)) or 1.0) for j in members]
            ph_i.append(np.mean([s_ * cur[:, j] for s_, j in zip(sg, members)], axis=0))
            ph_v.append(np.sum([s_ * v[:, j] for s_, j in zip(sg, members)], axis=0))
        i_rms = float(np.sqrt(np.mean(np.array(ph_i) ** 2)))
        v_rms = float(np.sqrt(np.mean(np.array(ph_v) ** 2)))
        v_pk = float(np.max(np.abs(np.array(ph_v))))
        i_dc_share = float(np.mean([abs(p.mean()) for p in ph_i]) / (i_rms + 1e-12))
        out["rotor_phases"] = dict(
            n_phases=len(groups), coils_per_phase=[len(m) for m in groups.values()],
            I_rms_A=i_rms, I_pk_A=float(np.max(np.abs(np.array(ph_i)))), dc_share_of_rms=i_dc_share,
            V_rms_at_rpm=v_rms, V_pk_at_rpm=v_pk, f_Hz_at_rpm=H_ROT * RPM / 60,
            VA_total_at_rpm=len(groups) * v_rms * i_rms, coil_turns=P.N_TURNS_F)
    # losses at RPM: stator teeth (36 deg electrical period rebuilt), rotor-frame (15 deg window)
    f_e = PP * RPM / 60
    nx = sc.nx
    per_tooth = (2 + 3) * nx
    st_h = st_e = 0.0
    n_full = int(round(360.0 / PP / (win[1] - win[0])))
    for k, pts in sc.pts.items():
        arr = np.array(sc.b[k])                             # n x pts x 2
        n_teeth = P.N_SLOTS // 2
        for idx, (_, _, vol) in enumerate(pts):
            disc, rem = divmod(idx, n_teeth * per_tooth)
            tooth, q = divmod(rem, per_tooth)
            wave = []
            for m in range(n_full):
                blk, i = divmod(m, n)
                t2 = (tooth - blk) % n_teeth
                wave.append(arr[i, disc * n_teeth * per_tooth + t2 * per_tooth + q])
            wave = np.array(wave)
            h, e = IL.waveform_loss(wave[:, 0], wave[:, 1], f_e)
            st_h += h * P.DENSITY["steel"] * vol
            st_e += e * P.DENSITY["steel"] * vol
    lr = rc.loss(H_ROT * RPM / 60, P.DENSITY["steel"], solid_back_iron=not P.BACK_IRON_LAMINATED,
                 back_iron_sigma=P.BACK_IRON_SIGMA, back_iron_mu_r=P.BACK_IRON_MU_R_AC,
                 pm_segments=P.PM_SEGMENTS)
    p_out = out["torque_mean"] * w
    iron = st_h + st_e + lr["total"]
    p_rot = out["P_rotor_per_rad_s"] * w
    link = (max(p_rot, 0.0) + cu_r) / ETA_ROTOR_INV if x > 0 else 0.0
    out["at_rpm"] = dict(rpm=RPM, P_out_W=p_out, P_stator_em_W=out["P_stator_per_rad_s"] * w, P_rotor_em_W=p_rot,
                         rotor_link_W=link, stator_iron_W=dict(hysteresis=st_h, eddy_excess=st_e, total=st_h + st_e),
                         rotor_iron_W=lr, efficiency=p_out / (p_out + cu_s + cu_r + iron + (link * (1 - ETA_ROTOR_INV))))
    if x > 0:
        k_w = max(out["P_rotor_per_rad_s"], 1e-9)
        w_max = max(0.0, IPT_W * ETA_ROTOR_INV - cu_r) / k_w
        out["max_rpm_on_link"] = w_max * 60 / (2 * math.pi)
    return out


def plot(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink2, grid = "#666666", "#e6e6e6"
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": ink2, "axes.labelcolor": ink2, "xtick.color": ink2,
                         "ytick.color": ink2, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": grid, "axes.titlesize": 11, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "legend.frameon": False})
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.4))
    for (key, lab), col in zip((("A_rotor_off", "rotor off, stator per coil"),
                                ("B_rotor_switched", "rotor switched (5-phase, 24/rev)")), ("#257de0", "#f47230")):
        r = res[key]
        ax[0].plot(r["theta_deg"], r["torque"], color=col, lw=2, marker="o", ms=3,
                   label=f"{lab}: {r['torque_mean']:.1f} N·m")
    ax[0].set_title(f"Torque over one {WIN:.0f}° symmetry window, {res['heat_W']:.0f} W copper heat")
    ax[0].set_xlabel("rotor position (mech. deg)")
    ax[0].set_ylabel("torque (N·m)")
    lo = min(min(res[k]["torque"]) for k in ("A_rotor_off", "B_rotor_switched"))
    hi = max(max(res[k]["torque"]) for k in ("A_rotor_off", "B_rotor_switched"))
    ax[0].set_ylim(lo - 0.3, hi + 0.45 * (hi - lo))
    ax[0].legend(loc="upper left")
    b = res["B_rotor_switched"]
    rpm = np.linspace(0, 4800, 49)
    k = b["P_rotor_per_rad_s"]
    link = [(max(0.0, k * s * 2 * math.pi / 60) + b["rotor_copper_W"]) / ETA_ROTOR_INV for s in rpm]
    ax[1].plot(rpm, link, color="#f47230", lw=2, label="rotor link power needed")
    ax[1].axhline(IPT_W, color=ink2, lw=1.2, ls="--")
    ax[1].text(80, IPT_W * 1.03, f"A2-T wireless link {IPT_W:.0f} W", color=ink2, fontsize=9)
    ax[1].set_title("Power the rotor drive must receive (switched rotor)")
    ax[1].set_xlabel("speed (rpm)")
    ax[1].set_ylabel("power (W)")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "rotor_switch_drive.png"), dpi=140)


if __name__ == "__main__":
    main()
