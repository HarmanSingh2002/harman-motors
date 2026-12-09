"""
R4-SynRM v2: 4-pole, 4-barrier synchronous reluctance rotor with curved (circular-arc)
flux barriers, 0.5 mm tangential ribs and asymmetric barrier end angles, plus a 3-step
discrete rotor skew over one stator slot pitch.  Same stator / envelope as r4_femm.py
(Ø210 x 100 mm incl. end windings, 36-slot 7/9 double layer, 0.30 mm gap, M-19).

Barrier k is the band between two circular arcs centred on the q axis at distance Rc
from the shaft centre; its centre-line meets the rotor surface at +-theta_k from the q
axis; the ends stop RIB short of the rotor surface; the whole barrier is turned by
+-delta_k (alternating sign) to make the end angles asymmetric.

  stage 1  search (< 10 min): Ld, Lq (rated current on d / q) and torque near MTPA
  stage 2  final: MTPA angle, 3 skew slices x 20 positions over one slot pitch (10 deg)
           -> mean torque, ripple skewed / unskewed, losses, efficiency (motor and with a
           3-phase SiC FOC bridge of the A2-S type at 540 V DC)
Hard 25-minute cap for the whole script (stops the search early, keeps the best).
Writes 02_femm/results_r4_synrm_v2.json
"""
import json
import math
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import femm  # noqa: E402
import iron_loss as IL  # noqa: E402
import r4_femm as R  # noqa: E402

OUT = os.path.join(HERE, "results_r4_synrm_v2.json")
T0 = time.time()
CAP = 25 * 60
SEARCH_CAP = 10.5 * 60
M0 = R.SynRM()
R_RO = M0.R_RO
R_SHAFT = 18.0
RIB = 0.5
N_BAR = 4
GAMMA_D = 45.0          # d axis in the cur() convention (r4_femm v1 calibration, same winding)
PATH = os.path.join(HERE, "_r4_synrm_v2.fem")


def barrier_polys(g, theta):
    """List of closed polygons (x, y) of all barriers, rotor turned by theta [deg]."""
    Rc = g["rc"] * R_RO
    rr = R_RO - RIB
    polys = []
    rho = [math.sqrt(R_RO ** 2 + Rc ** 2 - 2 * R_RO * Rc * math.cos(math.radians(t))) for t in g["ends"]]
    for k in range(4):                                  # poles
        q = theta + 45.0 + 90.0 * k
        for b in range(N_BAR):
            w = g["w"][b]
            pts = []
            for side, rad in ((1, rho[b] + w / 2), (-1, rho[b] - w / 2)):
                c = (rr ** 2 - Rc ** 2 - rad ** 2) / (2 * Rc * rad)
                if abs(c) >= 1:
                    return None
                psi = math.acos(c)                          # in (0, pi): arc from psi to 2pi - psi through pi
                n = 14
                angs = np.linspace(psi, 2 * math.pi - psi, n) if side == 1 else np.linspace(2 * math.pi - psi, psi, n)
                for a in angs:
                    x, y = Rc + rad * math.cos(a), rad * math.sin(a)
                    pts.append((x, y))
            d = math.radians(q + (g["delta"][b] if k % 2 == 0 else -g["delta"][b]))
            pts = [(x * math.cos(d) - y * math.sin(d), x * math.sin(d) + y * math.cos(d)) for x, y in pts]
            polys.append(pts)
    return polys


def valid(g):
    Rc = g["rc"] * R_RO
    rho = [math.sqrt(R_RO ** 2 + Rc ** 2 - 2 * R_RO * Rc * math.cos(math.radians(t))) for t in g["ends"]]
    # q-axis depths of the barrier edges (distance from shaft centre)
    edges = []
    for b in range(N_BAR):
        edges.append((Rc - rho[b] - g["w"][b] / 2, Rc - rho[b] + g["w"][b] / 2))
    if edges[0][0] < R_SHAFT + 3.0:
        return False
    for b in range(N_BAR - 1):
        if edges[b + 1][0] - edges[b][1] < 2.0:          # iron segment between barriers >= 2 mm on q axis
            return False
    if edges[-1][1] > R_RO - 0.8:
        return False
    return barrier_polys(g, 0.0) is not None


def build(g, theta, i_abc):
    m = M0
    sp = 360.0 / m.QS
    tw = sp * m.TOOTH_FRAC
    top, bot = m.layout
    r_mid = 0.5 * (m.R_SI + m.R_SB)
    teeth = [(s * sp - tw / 2, s * sp + tw / 2, R.MAT_CORE, 1.0, R.STATOR, "<None>", 0) for s in range(m.QS)]

    def slots(layer):
        return [(s * sp + tw / 2, (s + 1) * sp - tw / 2, R.MAT_COIL, 1.5, R.STATOR, layer[s][0], layer[s][1] * m.N)
                for s in range(m.QS)]
    r_air = m.R_SO + 10.0
    ann = [(R_RO, R_RO + R.GAP / 2, None, R.MAT_AIR, 0.1, 0),
           (R_RO + R.GAP / 2, m.R_SI, None, R.MAT_AIR, 0.1, 0),
           (m.R_SI, r_mid, teeth + slots(top), R.MAT_AIR, 1.5, R.STATOR),
           (r_mid, m.R_SB, teeth + slots(bot), R.MAT_AIR, 1.5, R.STATOR),
           (m.R_SB, m.R_SO, None, R.MAT_CORE, 2.0, R.STATOR),
           (m.R_SO, r_air, None, R.MAT_AIR, 4.0, 0)]
    R.build(ann, m.L, dict(zip("ABC", i_abc)), r_air)
    # rotor: shaft circle, iron label, barrier polygons (air)
    for a0, a1 in ((0, 180), (180, 360)):
        femm.mi_drawarc(R_SHAFT * math.cos(math.radians(a0)), R_SHAFT * math.sin(math.radians(a0)),
                        R_SHAFT * math.cos(math.radians(a1)), R_SHAFT * math.sin(math.radians(a1)), 180, 2)
    lab = lambda x, y, mat, mesh: (femm.mi_addblocklabel(x, y), femm.mi_selectlabel(x, y),
                                   femm.mi_setblockprop(mat, 0, mesh, "<None>", 0, R.ROTOR, 0), femm.mi_clearselected())
    lab(0.0, 0.0, R.MAT_AIR, 3.0)
    for pts in barrier_polys(g, theta):
        n = len(pts)
        for i in range(n):
            femm.mi_addnode(*pts[i])
        for i in range(n):
            femm.mi_addsegment(*pts[i], *pts[(i + 1) % n])
        cx = sum(p[0] for p in pts[:14]) / 14 * 0.5 + sum(p[0] for p in pts[14:]) / (n - 14) * 0.5
        cy = sum(p[1] for p in pts[:14]) / 14 * 0.5 + sum(p[1] for p in pts[14:]) / (n - 14) * 0.5
        # label at the middle of the band (mid-point of the two arc mid-points)
        mx = 0.5 * (pts[6][0] + pts[n - 7][0])
        my = 0.5 * (pts[6][1] + pts[n - 7][1])
        lab(mx, my, R.MAT_AIR, 0.6)
    d = math.radians(theta)                               # rotor iron label on the d axis, outside the shaft
    lab((R_SHAFT + 1.5) * math.cos(d), (R_SHAFT + 1.5) * math.sin(d), R.MAT_CORE, 0.7)


def solve(g, theta, gamma, amp):
    e = math.radians(2 * theta + gamma)
    cur = [amp * math.cos(e - k * 2 * math.pi / 3) for k in range(3)]
    for attempt in range(4):
        try:
            build(g, theta + 0.02 * attempt, cur)
            femm.mi_saveas(PATH)
            femm.mi_analyze(1)
            femm.mi_loadsolution()
            break
        except Exception:
            if attempt == 3:
                raise
    t = R.torque()
    psi = [femm.mo_getcircuitproperties(c)[2] for c in "ABC"]
    pv = (2 / 3) * (psi[0] + psi[1] * complex(-0.5, math.sqrt(3) / 2) + psi[2] * complex(-0.5, -math.sqrt(3) / 2))
    iv = (2 / 3) * (cur[0] + cur[1] * complex(-0.5, math.sqrt(3) / 2) + cur[2] * complex(-0.5, -math.sqrt(3) / 2))
    return t, pv, iv


def score(g, ipk):
    _, pd, _ = solve(g, 0.0, GAMMA_D, ipk)
    _, pq, _ = solve(g, 0.0, GAMMA_D + 90.0, ipk)
    t, _, _ = solve(g, 0.0, GAMMA_D + 55.0, ipk)
    ld, lq = abs(pd) / ipk, abs(pq) / ipk
    return dict(Ld=ld, Lq=lq, sal=ld / lq, T=abs(t))


def random_geo(rng):
    t1 = rng.uniform(30, 40)
    t4 = rng.uniform(6, 11)
    ends = list(np.linspace(t1, t4, N_BAR))
    kw = rng.uniform(0.35, 0.55)
    return dict(rc=rng.uniform(1.25, 2.2), ends=[round(x, 2) for x in ends], kw=kw,
                delta=[round(rng.uniform(-2.0, 2.0), 2) for _ in range(N_BAR)])


def widths(g):
    Rc = g["rc"] * R_RO
    rho = [math.sqrt(R_RO ** 2 + Rc ** 2 - 2 * R_RO * Rc * math.cos(math.radians(t))) for t in g["ends"]]
    depth = [Rc - r for r in rho]                         # centre-line depths on q axis
    span = [depth[0] - (R_SHAFT + 3.0)] + [depth[b] - depth[b - 1] for b in range(1, N_BAR)]
    g["w"] = [round(max(1.0, g["kw"] * min(span[b], span[min(b + 1, N_BAR - 1)])), 2) for b in range(N_BAR)]
    return g


def main():
    ir = M0.i_rated()
    ipk = math.sqrt(2) * ir
    rng = random.Random(7)
    femm.openfemm(1)
    hist, best = [], None
    # seed: a classic geometry, then random + local refinement
    seeds = [dict(rc=1.6, ends=[36.0, 26.0, 17.0, 8.5], kw=0.45, delta=[0.0] * 4)]
    while time.time() - T0 < SEARCH_CAP:
        if seeds:
            g = seeds.pop()
        elif best is None or rng.random() < 0.35:
            g = random_geo(rng)
        else:                                               # perturb the best
            b = best["geo"]
            g = dict(rc=min(2.4, max(1.15, b["rc"] * math.exp(rng.gauss(0, 0.08)))),
                     ends=[round(min(42, max(4, e + rng.gauss(0, 1.5))), 2) for e in b["ends"]],
                     kw=min(0.62, max(0.3, b["kw"] + rng.gauss(0, 0.04))),
                     delta=[round(min(3, max(-3, d + rng.gauss(0, 0.6))), 2) for d in b["delta"]])
            g["ends"] = sorted(g["ends"], reverse=True)
        g = widths(g)
        if not valid(g):
            continue
        try:
            s = score(g, ipk)
        except Exception as e:                      # mesher / solver failure: skip this geometry
            print("  skipped (FEMM):", str(e)[:60], flush=True)
            continue
        s["geo"] = g
        s["obj"] = s["T"] * min(1.0, s["sal"] / 4.5) ** 0.5          # torque, pushed towards Ld/Lq >= 4.5
        hist.append({k: v for k, v in s.items()})
        if best is None or s["obj"] > best["obj"]:
            best = s
        print(f"  cand {len(hist):3d}: T {s['T']:.2f} N*m, Ld/Lq {s['sal']:.2f} (best T {best['T']:.2f}, "
              f"Ld/Lq {best['sal']:.2f}) {time.time() - T0:.0f} s", flush=True)
    g = best["geo"]
    # ---- final: MTPA angle, then 3-step skew over one slot pitch
    gt = {}
    for gm in (40, 50, 55, 60, 65, 70, 80):
        gt[gm] = abs(solve(g, 0.0, GAMMA_D + gm, ipk)[0])
    g_mtpa = max(gt, key=gt.get)
    sp = 360.0 / M0.QS
    dsk = sp / 3.0
    ths = [0.5 * k for k in range(20)]
    tq = np.zeros((3, len(ths)))
    bt = by = 0.0
    pv_mtpa = iv_mtpa = None
    for j, th in enumerate(ths):
        if time.time() - T0 > CAP:
            print("25-min cap reached in the skew sweep", flush=True)
            tq = tq[:, :j]
            ths = ths[:j]
            break
        for k in range(3):
            # slice k rotor turned by (k-1)*dsk; currents follow the middle slice
            t, pv, iv = solve(g, th + (k - 1) * dsk, GAMMA_D + g_mtpa - 2 * (k - 1) * dsk, ipk)
            tq[k, j] = abs(t)
            if j == 0 and k == 1:
                pv_mtpa, iv_mtpa = pv, iv
                bt = max(R.bmag(0.5 * (M0.R_SI + M0.R_SB), s_ * 10.0) for s_ in range(9))
                by = max(R.bmag(0.5 * (M0.R_SB + M0.R_SO), a) for a in range(0, 90, 5))
        if j % 5 == 0:
            print(f"  skew position {j + 1}/{len(ths)} ({time.time() - T0:.0f} s)", flush=True)
    femm.closefemm()
    sk = tq.mean(axis=0)
    unsk = tq[1]
    T = float(sk.mean())
    rip_sk = float((sk.max() - sk.min()) / T)
    rip_un = float((unsk.max() - unsk.min()) / unsk.mean())
    # losses / efficiency at 1500 rpm
    mass, mlt = M0.masses()
    w = 1500 * 2 * math.pi / 60
    f_e = 1500 / 60 * 2
    Rph = M0.resistance_phase()
    p_cu = 3 * Rph * ir ** 2
    spd = 360.0 / M0.QS
    m_teeth = M0.QS * math.pi * (M0.R_SB ** 2 - M0.R_SI ** 2) * spd * M0.TOOTH_FRAC / 360.0 * M0.L * 1e-9 * R.DENS["steel"]
    p_fe = 1.15 * 1.3 * (IL.p_sinusoidal(f_e, bt) * m_teeth + IL.p_sinusoidal(f_e, by) * (mass["stator_iron"] - m_teeth))
    p_mech = 0.012 * w
    p_out = T * w
    eff = p_out / (p_out + p_cu + p_fe + p_mech)
    pf = abs(math.sin(math.atan2(iv_mtpa.imag, iv_mtpa.real) - math.atan2(pv_mtpa.imag, pv_mtpa.real)))
    # 400 V winding and SiC 3-phase bridge (A2-S inverter type)
    v_lim = 0.92 * 0.95 * 460.0 / math.sqrt(3)
    v_basis = 2 * math.pi * f_e * abs(pv_mtpa) + Rph * ipk
    n400 = int(M0.N * v_lim / v_basis)
    k = n400 / M0.N
    i400 = ir / k
    p_inv = 3 * 0.11 * i400 ** 2 + 3 * 16e3 * (16e-6 + 10e-6 * 2 * math.sqrt(2) / math.pi * i400)
    eff_sys = p_out / (p_out + p_cu + p_fe + p_mech + p_inv + 4.0)
    cad = os.path.join(HERE, "..", "03_cad_renders", "sketch_r4", "synrm", "export", "assembly_report.json")
    out = dict(geometry=dict(g, R_RO=R_RO, R_SHAFT=R_SHAFT, RIB=RIB, n_barriers=N_BAR, L_active=M0.L),
               search=dict(candidates=len(hist), best=dict(Ld=best["Ld"], Lq=best["Lq"], saliency=best["sal"],
                                                            T=best["T"]), history=hist),
               gamma_mtpa_from_d=g_mtpa, torque_vs_gamma=gt, skew=dict(steps=3, angle_deg=sp, positions_deg=ths,
                                                                       slices=tq.tolist()),
               T_mean=T, ripple_skewed=rip_sk, ripple_unskewed=rip_un, Ld_H=best["Ld"], Lq_H=best["Lq"],
               saliency=best["sal"], power_factor=pf, b_tooth=bt, b_yoke=by, I_rms_rated=ir,
               P_out=p_out, P_cu=p_cu, P_fe=p_fe, P_mech=p_mech, eff_motor=eff,
               turns_per_coil_400V=n400, I_rms_400V=i400, P_inverter_W=p_inv, eff_system_400V=eff_sys,
               mass_analytic=mass, seconds=time.time() - T0,
               targets=dict(saliency_gt_4p5=best["sal"] > 4.5, ripple_lt_10=rip_sk < 0.10, eff_gt_90=eff > 0.90))
    json.dump(out, open(OUT, "w"), indent=1, default=float)
    print(f"R4-SynRM v2: T {T:.2f} N*m, Ld/Lq {best['sal']:.2f}, ripple skewed {100 * rip_sk:.1f} % "
          f"(unskewed {100 * rip_un:.1f} %), eff motor {100 * eff:.1f} % / system {100 * eff_sys:.1f} %, PF {pf:.2f}, "
          f"B tooth {bt:.2f} yoke {by:.2f} T, {len(hist)} candidates, {time.time() - T0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
