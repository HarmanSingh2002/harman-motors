"""
Full magnetic check of the radial Harman motor (sketch 1), from
01_specs/params_radial.py -- the sketch-1 counterpart of axial_v1_check.py.

  1 no-load sweep        flux linkage, rotor-flux angle, direction
  2 current-angle sweep  torque peak sits at 90 deg
  3 commutated rotation  torque over one electrical cycle (WST and flux-linkage
                         methods), stator-frame flux waveforms for iron loss
  4 excitation variants  magnets only / + rated field / + boost / field only
  5 peak case            2x current + boost field, flux densities at 3 positions
  6 rotor-frame sweep    rotor iron and magnet losses (symmetry period 180 deg)
  7 losses, efficiency at the rated speed, 48 V terminal-voltage check

Run:  python 02_femm/radial_check.py [--quick]
(one FEMM job at a time -- see CLAUDE.md)
Writes 02_femm/results_<tag>.json, torque_<tag>.png, bfield_<tag>.png
(tag = params_radial.DESIGN_TAG).
"""
import cmath
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import radial_model as RM  # noqa: E402
import iron_loss as IL  # noqa: E402

R = RM.R
import femm  # noqa: E402

QUICK = "--quick" in sys.argv
TAG = R.DESIGN_TAG
WORK = os.path.join(HERE, "_work_radial.fem")
A120 = cmath.exp(2j * math.pi / 3)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def sv(v):
    return (2 / 3) * (v[0] + A120 * v[1] + A120 ** 2 * v[2])


def abc(amp, ang):
    return [amp * math.cos(ang - k * 2 * math.pi / 3) for k in range(3)]


def polar_b(r, a):
    """(bx, by) at polar point (r mm, a deg)."""
    return RM.Model.b_at(r, a)


class StatorFrame:
    """Flux waveforms at fixed points in the stator teeth (half machine)."""

    def __init__(self):
        tooth, shoe, _ = R.slot_angles_s()
        pitch = 360.0 / R.N_SLOTS
        self.pts = []                     # (r, a, volume m^3)
        fr = (-1 / 3, 0.0, 1 / 3)
        rows = [(R.R_ST_I + 0.5 * R.T_SHOE_S, R.T_SHOE_S, shoe),
                (R.R_ST_O - 0.5 * R.T_SHOE_S, R.T_SHOE_S, shoe)]
        body = R.T_STATOR - 2 * R.T_SHOE_S
        rows += [(R.R_ST_I + R.T_SHOE_S + q * body, body / 3, tooth) for q in (1 / 6, 0.5, 5 / 6)]
        for k in range(R.N_SLOTS // 2):
            c = (k + 0.5) * pitch
            for r, dr, w in rows:
                for f in fr:
                    vol = 2 * r * math.radians(w) / 3 * dr * R.L_ACTIVE * 1e-9   # x2 other half
                    self.pts.append((r, c + f * w, vol))
        self.b = []

    def sample(self, theta):
        self.b.append([polar_b(r, a) for r, a, _ in self.pts])

    def loss(self, f1):
        arr = np.array(self.b)
        ph = pe = 0.0
        for i, (_, _, vol) in enumerate(self.pts):
            h, e = IL.waveform_loss(arr[:, i, 0], arr[:, i, 1], f1)
            ph += h * R.DENSITY["steel"] * vol
            pe += e * R.DENSITY["steel"] * vol
        return dict(hysteresis=ph, eddy_excess=pe, total=ph + pe)


class RotorFrame:
    """Rotor-frame waveforms (rotor poles, back iron, magnets), half machine."""

    def __init__(self):
        pole_w, shoe_r, _ = R.slot_angles_r()
        pp = 360.0 / R.N_POLES
        self.pts = []                     # (r, a_local, vol, kind, width_m)
        fr = (-1 / 3, 0.0, 1 / 3)
        body = R.T_ROTOR_EM - 2 * R.T_SHOE_R
        rows = [(R.R_RE_I + 0.5 * R.T_SHOE_R, R.T_SHOE_R, shoe_r),
                (R.R_RE_O - 0.5 * R.T_SHOE_R, R.T_SHOE_R, shoe_r)]
        rows += [(R.R_RE_I + R.T_SHOE_R + q * body, body / 3, pole_w) for q in (1 / 6, 0.5, 5 / 6)]
        for j in range(R.N_POLES // 2):
            for r, dr, w in rows:
                for f in fr:
                    self.pts.append((r, j * pp + f * w,
                                     2 * r * math.radians(w) / 3 * dr * R.L_ACTIVE * 1e-9, "pole", 0))
        n_bi = 72
        for i in range(n_bi):
            for q in (1 / 6, 0.5, 5 / 6):
                r = R.R_BI_I + q * R.T_BACK_IRON
                self.pts.append((r, (i + 0.5) * 180.0 / n_bi,
                                 2 * r * math.radians(180.0 / n_bi) * R.T_BACK_IRON / 3 * R.L_ACTIVE * 1e-9,
                                 "back_iron", 0))
        nseg = R.N_POLES * R.HALBACH_SEGMENTS
        w = 360.0 / nseg
        rh = 0.5 * (R.R_HAL_I + R.R_HAL_O)
        for k in range(nseg // 2):
            self.pts.append((rh, k * w, 2 * math.radians(w) * rh * R.T_HALBACH * R.L_ACTIVE * 1e-9,
                             "pm", math.radians(w) * rh * 1e-3))
        arc = R.PM_ARC_RATIO * pp / R.PM_SEGMENTS
        rp = 0.5 * (R.R_PM_I + R.R_PM_O)
        for j in range(R.N_POLES // 2):
            for s in range(R.PM_SEGMENTS):
                a = j * pp - R.PM_ARC_RATIO * pp / 2 + (s + 0.5) * arc
                self.pts.append((rp, a, 2 * math.radians(arc) * rp * R.T_PM_OUT * R.L_ACTIVE * 1e-9,
                                 "pm", math.radians(arc) * rp * 1e-3))
        self.b = []

    def sample(self, theta):
        self.b.append([polar_b(r, theta + a) for r, a, *_ in self.pts])

    def loss(self, f1):
        arr = np.array(self.b)
        out = dict(rotor_poles=0.0, back_iron=0.0, magnets=0.0)
        for i, (r, a, vol, kind, width) in enumerate(self.pts):
            bx, by = arr[:, i, 0], arr[:, i, 1]
            if kind == "pm":
                # radial component (normal to the magnet face), rotor-frame angle varies
                ang = np.radians(np.array([a + th for th in self.thetas]))
                br = bx * np.cos(ang) + by * np.sin(ang)
                out["magnets"] += IL.magnet_eddy_density(br, f1, width) * vol
            else:
                h, e = IL.waveform_loss(bx, by, f1)
                out["rotor_poles" if kind == "pole" else "back_iron"] += (h + e) * R.DENSITY["steel"] * vol
        out["total"] = sum(out.values())
        return out


def main():
    t0 = time.time()
    R.check()
    m = RM.Model()
    p = R.POLE_PAIRS
    period = 360.0 / p
    i_pk = R.I_RATED_RMS * math.sqrt(2)
    i_f = R.I_FIELD_RATED
    res = {"params": dict(I_rated_rms=R.I_RATED_RMS, I_field=i_f, L_active=R.L_ACTIVE)}
    n = [0]

    def solve(th, cur, field, pm_on=True):
        n[0] += 1
        return m.build_and_solve(th, cur, field, pm_on, WORK)

    RM.open_femm()
    # 1 no-load
    n_nl = 6 if QUICK else 12
    thetas = [period * k / n_nl for k in range(n_nl)]
    psis, cog = [], []
    for th in thetas:
        solve(th, (0, 0, 0), i_f)
        psis.append(m.flux_linkages())
        cog.append(m.torque())
    s = [sv(x) for x in psis]
    psi_m = sum(abs(x) for x in s) / len(s)
    steps = [cmath.phase(s[k + 1] / s[k]) for k in range(len(s) - 1)]
    sgn = 1.0 if sum(steps) > 0 else -1.0
    d0 = cmath.phase(sum(x * cmath.exp(-1j * sgn * p * math.radians(th)) for x, th in zip(s, thetas)))

    def delta(th):
        return d0 + sgn * p * math.radians(th)

    res["no_load"] = dict(psi_m=psi_m, direction=sgn, delta0_deg=math.degrees(d0), cogging=cog)
    print(f"[1] no-load psi_m {psi_m * 1e3:.2f} mWb, cogging pk-pk {max(cog) - min(cog):.3f} N*m", flush=True)

    # 2 current-angle sweep
    th_f = 0.3 * period
    gam = [2 * math.pi * k / 8 for k in range(8)]
    ts = []
    for g in gam:
        solve(th_f, abc(i_pk, delta(th_f) + g), i_f)
        ts.append(m.torque())
    res["angle_sweep"] = dict(gamma_deg=[math.degrees(g) for g in gam], torque=ts)
    print(f"[2] current angle: peak at {math.degrees(gam[ts.index(max(ts))]):.0f} deg "
          f"(expected {90 * sgn % 360:.0f}), {max(ts):.2f} N*m", flush=True)
    gq = sgn * math.pi / 2

    # 3 rotation
    n_rot = 12 if QUICK else 24
    th_rot = [period * k / n_rot for k in range(n_rot)]
    sf = StatorFrame()
    tq, tpsi = [], []
    for k, th in enumerate(th_rot):
        cur = abc(i_pk, delta(th) + gq)
        used = solve(th, cur, i_f)
        tq.append(m.torque())
        tpsi.append(1.5 * p * (sv(m.flux_linkages()).conjugate() * sv(cur)).imag)
        sf.sample(used)
        if k == 0:
            b_rated = m.b_report(used)
            grid = b_grid()
    t_mean = sum(tq) / len(tq)
    t_psi = sum(tpsi) / len(tpsi)
    ripple = (max(tq) - min(tq)) / t_mean
    res["rotation"] = dict(theta_deg=th_rot, torque=tq, torque_flux_linkage=tpsi, mean=t_mean,
                           min=min(tq), max=max(tq), ripple_pk_pk=ripple,
                           dev_flux_linkage=t_psi / t_mean - 1)
    res["b_rated"] = b_rated
    print(f"[3] rotation: {t_mean:.2f} N*m (min {min(tq):.2f}, ripple {100 * ripple:.1f} %), "
          f"flux-linkage method {t_psi:.2f} ({100 * (t_psi / t_mean - 1):+.1f} %)", flush=True)

    # 4 excitation variants
    th0 = th_rot[1]
    cur = abc(i_pk, delta(th0) + gq)
    var = {}
    for label, pm_on, fld in (("magnets only", True, 0.0), ("magnets + rated field", True, i_f),
                              ("magnets + boost field", True, R.I_FIELD_BOOST),
                              ("boost field only", False, R.I_FIELD_BOOST)):
        solve(th0, cur, fld, pm_on)
        var[label] = m.torque()
    res["excitation_variants"] = var
    share = (var["magnets + rated field"] - var["magnets only"]) / var["magnets + rated field"]
    print("[4] " + ", ".join(f"{k} {v:.2f}" for k, v in var.items()) +
          f" N*m -> field share {100 * share:.1f} %", flush=True)
    # field-weakening range: flux linkage with reversed boost field
    psi_fw = {}
    for lab, fld in (("+boost", R.I_FIELD_BOOST), ("0", 0.0), ("-boost", -R.I_FIELD_BOOST)):
        solve(th0, (0, 0, 0), fld)
        psi_fw[lab] = abs(sv(m.flux_linkages()))
    res["field_control"] = dict(psi=psi_fw, boost_pct=100 * (psi_fw["+boost"] / psi_fw["0"] - 1),
                                weaken_pct=100 * (1 - psi_fw["-boost"] / psi_fw["0"]))

    # 5 peak
    i_pk2 = R.I_PEAK_RMS * math.sqrt(2)
    pos = [th0] if QUICK else [th0, th_rot[len(th_rot) // 6], th_rot[len(th_rot) // 3]]
    pk_t, worst = [], {}
    for th in pos:
        used = solve(th, abc(i_pk2, delta(th) + gq), R.I_FIELD_BOOST)
        pk_t.append(m.torque())
        b = m.b_report(used)
        for key, v in b.items():
            worst[key] = min(worst.get(key, 9), v) if "min" in key else max(worst.get(key, 0), v)
    res["peak"] = dict(torque=sum(pk_t) / len(pk_t), b=worst, positions=pos)
    print(f"[5] peak {res['peak']['torque']:.1f} N*m; B " +
          ", ".join(f"{k} {v:.2f}" for k, v in worst.items()), flush=True)

    # 6 rotor-frame sweep
    n_rs = 18 if QUICK else 36
    rf = RotorFrame()
    rf.thetas = []
    for k in range(n_rs):
        th = 180.0 * k / n_rs
        used = solve(th, abc(i_pk, delta(th) + gq), i_f)
        rf.thetas.append(used)
        rf.sample(used)
    RM.close_femm()
    for ext in (".fem", ".ans"):
        if os.path.exists(WORK[:-4] + ext):
            os.remove(WORK[:-4] + ext)

    # 7 losses and electrical summary
    w_m = R.SPEED_RATED_RPM * 2 * math.pi / 60
    f_e = p * R.SPEED_RATED_RPM / 60
    f_r = 2 * R.SPEED_RATED_RPM / 60
    ls = sf.loss(f_e)
    lr = rf.loss(f_r)
    r_ph = R.stator_phase_resistance()
    p_cu = 3 * R.I_RATED_RMS ** 2 * r_ph
    p_f = i_f ** 2 * R.field_resistance()
    p_fe = ls["total"] + lr["total"]
    p_out = t_mean * w_m
    e_pk = p * w_m * psi_m
    mass = R.mass_estimate()
    cad = os.path.join(HERE, "..", "03_cad_renders",
                       *(("designs", TAG) if os.environ.get("MOTOR_DESIGN") else ("sketch1",)),
                       "export", "assembly_report.json")
    if os.path.exists(cad):
        with open(cad) as f:
            mass["cad_total"] = json.load(f)["mass_total_kg"]
    m_tot = mass.get("cad_total", mass["total"])
    res["losses"] = dict(stator_iron=ls, rotor=lr, copper_stator=p_cu, copper_field=p_f)
    res["electrical"] = dict(psi_m=psi_m, R_phase=r_ph, back_emf_pk=e_pk,
                             voltage_limit_pk=R.V_DC / math.sqrt(3), P_out=p_out,
                             efficiency=p_out / (p_out + p_cu + p_f + p_fe),
                             field_power_W=p_f, field_boost_power_W=R.I_FIELD_BOOST ** 2 * R.field_resistance())
    pk_b = res["peak"]["b"]
    b_iron = max(pk_b[k] for k in ("stator_face", "stator_body", "rotor_face", "rotor_body", "back_iron"))
    res["summary"] = dict(torque_rated=t_mean, torque_peak=res["peak"]["torque"], ripple=ripple,
                          mass_kg=m_tot, mass_breakdown=mass, Nm_per_kg=t_mean / m_tot,
                          field_share=share, b_iron_peak=b_iron,
                          iron_ok=b_iron < R.B_IRON_LIMIT, magnets_kg=R.pm_mass_kg(),
                          efficiency=res["electrical"]["efficiency"], solves=n[0],
                          seconds=round(time.time() - t0))
    with open(os.path.join(HERE, f"results_{TAG}.json"), "w") as f:
        json.dump(res, f, indent=1)
    S, E = res["summary"], res["electrical"]
    print(f"\n==== sketch 1 ({TAG}) {'quick' if QUICK else 'full'} ====")
    print(f"  torque rated {t_mean:.2f} N*m (ripple {100 * ripple:.1f} %), peak {S['torque_peak']:.1f} N*m")
    print(f"  mass {m_tot:.2f} kg ({'CAD' if 'cad_total' in mass else 'estimate'}) -> "
          f"{S['Nm_per_kg']:.2f} N*m/kg; magnets {S['magnets_kg']:.3f} kg")
    print(f"  losses at {R.SPEED_RATED_RPM:.0f} rpm: Cu {p_cu:.0f} W + field {p_f:.0f} W + stator iron "
          f"{ls['total']:.1f} W + rotor iron {lr['rotor_poles'] + lr['back_iron']:.1f} W + magnets "
          f"{lr['magnets']:.1f} W -> efficiency {100 * E['efficiency']:.1f} %")
    print(f"  EMF {e_pk:.1f} Vpk vs {E['voltage_limit_pk']:.1f} Vpk limit (48 V) -- turns can be rescaled")
    print(f"  field: share {100 * share:.1f} %, {p_f:.0f} W rated / {E['field_boost_power_W']:.0f} W boost; "
          f"boost {res['field_control']['boost_pct']:+.1f} % / weaken {res['field_control']['weaken_pct']:.1f} % flux")
    print(f"  peak B {b_iron:.2f} T ({'OK' if S['iron_ok'] else 'EXCEEDED'}), magnets min B along M "
          f"{min(pk_b['halbach_min_B_along_M'], pk_b['outer_pm_min_B_along_M']):.2f} T")
    print(f"  {n[0]} solves, {time.time() - t0:.0f} s")
    plots(res, grid)


def b_grid(n=260):
    """|B| on an x-y grid over the whole cross-section (current solution)."""
    rmax = R.R_BI_O + 2
    xs = np.linspace(-rmax, rmax, n)
    g = np.full((n, n), np.nan)
    for i, y in enumerate(xs):
        for j, x in enumerate(xs):
            if math.hypot(x, y) < rmax:
                bx, by = femm.mo_getb(x, y)
                g[i, j] = math.hypot(bx, by)
    return dict(extent=rmax, grid=g.tolist())


def plots(res, grid):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                         "axes.titlesize": 11, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "legend.frameon": False})
    p = R.POLE_PAIRS
    r = res["rotation"]
    el = [t * p for t in r["theta_deg"]]
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.4))
    ax[0].plot(el, r["torque"], color=SERIES[0], lw=2, marker="o", ms=3.5, label="weighted stress tensor")
    ax[0].plot(el, r["torque_flux_linkage"], color=SERIES[1], lw=2, ls="--", label="flux linkage")
    ax[0].set_ylim(0, max(r["torque"]) * 1.25)
    ax[0].set_xticks(range(0, 361, 60))
    ax[0].set_title(f"Sketch 1 torque over one electrical cycle, rated current\n"
                    f"mean {r['mean']:.1f} N·m, ripple {100 * r['ripple_pk_pk']:.1f} % pk-pk")
    ax[0].set_xlabel("rotor position (electrical degrees)")
    ax[0].set_ylabel("torque (N·m)")
    ax[0].legend(loc="lower right")
    s = res["angle_sweep"]
    ax[1].plot(s["gamma_deg"] + [360], s["torque"] + s["torque"][:1], color=SERIES[0], lw=2, marker="o", ms=3.5)
    ax[1].axhline(0, color=INK2, lw=0.8)
    ax[1].set_xticks(range(0, 361, 60))
    ax[1].set_title("Torque vs. current angle, rotor held still")
    ax[1].set_xlabel("current angle γ (electrical degrees)")
    ax[1].set_ylabel("torque (N·m)")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, f"torque_{TAG}.png"), dpi=140)
    fig, a = plt.subplots(figsize=(7.2, 6.4))
    e = grid["extent"]
    im = a.imshow(np.array(grid["grid"]), origin="lower", extent=[-e, e, -e, e], cmap="Blues",
                  vmin=0, vmax=2.0, interpolation="bilinear")
    a.grid(False)
    a.set_title("Sketch 1 |B| at rated load (rotor at 0°)")
    a.set_xlabel("x (mm)")
    a.set_ylabel("y (mm)")
    fig.colorbar(im, ax=a, fraction=0.046, pad=0.04).set_label("|B| (T)")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, f"bfield_{TAG}.png"), dpi=140)


if __name__ == "__main__":
    main()
