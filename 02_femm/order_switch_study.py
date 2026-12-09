"""
Stack order x drive study: can rotor + stator pole switching (or switching
poles off) beat the A2-T drive, and which disc order suits it best?

Every coil -- each stator tooth coil and each rotor pole coil -- is its own
FEMM circuit, so any drive can be applied.  Side magnets (end rings + back
irons, turning with the drum) are kept in every case.

Drives, all at the SAME total copper heat (A2-T rated: stator + field):
  sync      A2-T drive: stator 3-phase sine at the best current angle,
            rotor coils steady DC (heat split as A2-T rated)
  sync_off  rotor coils off, all the heat in the stator (3-phase sine)
  free      every coil free at every rotor position (any sign, any size,
            or off): the upper bound of ANY stator + rotor switching scheme.
            Found from the optimality condition of "max torque at fixed
            copper heat":  i_k  ~  (dT/di_k) / R_k,  with
            dT/di_k = d(psi_k)/d(theta)  (co-energy, exact also with
            saturated iron), iterated to a fixed point.

Orders (A2-T discs and coils; S = stator disc, R = rotor coil disc):
  SRS        A2-T as built (rotor poles in line with the magnet poles)
  SRS_shift  same, rotor poles shifted half a pole pitch from the magnets
  RSR        rotor coil discs against the end magnets, one stator between
  SRSRS      five discs (H3 count, no rotor-face magnets)
  RSRSR      five discs, rotor discs outside

Mid radial slice of the A2-T, 3 rotor positions across the 3 deg cogging
period (24 slots / 20 poles), torque scaled x3 to the whole machine (as
dual_switch_study.py).  Coil resistances from results_a2t.json.

Run:  MOTOR_DESIGN=a2t python 02_femm/order_switch_study.py [orders...]
(one FEMM job at a time -- see CLAUDE.md)
Writes 02_femm/order_switch.json (+ order_switch.png via --plot)
"""
import json
import math
import os
import sys
import time

os.environ.setdefault("MOTOR_DESIGN", "a2t")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import femm_model as M  # noqa: E402
import femm  # noqa: E402

P = M.P
OUT = os.path.join(HERE, "order_switch.json")
MID = 1
SCALE = 3.0                       # mid slice -> whole machine (dual_switch_study.py)
POSITIONS = (0.0, 1.0, 2.0)       # deg, across the 3 deg cogging period
DTH = 0.6                         # deg, +- step for d(psi)/d(theta)
ITERS = 6
ORDERS = {"SRS": ("SRS", 0.0), "SRS_shift": ("SRS", 0.5), "RSR": ("RSR", 0.0),
          "SRSRS": ("SRSRS", 0.0), "RSRSR": ("RSRSR", 0.0)}

BASE = json.load(open(os.path.join(HERE, "results_a2t.json")))["electrical"]
N_S_COILS_A2T = P.N_SLOTS * P.N_STATOR_DISCS
I_COIL_S_RMS = P.I_RATED_RMS / P.PARALLEL_PATHS
R_S = BASE["P_cu_stator_W"] / (N_S_COILS_A2T * I_COIL_S_RMS ** 2)          # ohm per stator coil
R_F = BASE["P_field_W"] / (P.N_POLES * P.N_ROTOR_EM_DISCS * P.I_FIELD_RATED ** 2)   # ohm per rotor coil
HEAT = BASE["P_cu_stator_W"] + BASE["P_field_W"]                             # W, every case


def set_order(order):
    """Replace params.stack(): end magnets + back irons, discs in `order`;
    a running gap only between a fixed and a turning layer."""
    seq = [("back_iron_A", "back_iron", P.BACK_IRON_T), ("pm_A", "pm", P.PM_T)]
    prev_turns = True
    for i, c in enumerate(order):
        turns = c == "R"
        if turns != prev_turns:
            seq.append((f"gap{i}", "gap", P.AIRGAP))
        kind = "rotor" if turns else "stator"
        seq.append((f"{kind}_{i + 1}", kind, P.L_ROTOR if turns else P.L_STATOR))
        prev_turns = turns
    if not prev_turns:
        seq.append(("gapB", "gap", P.AIRGAP))
    seq += [("pm_B", "pm", P.PM_T), ("back_iron_B", "back_iron", P.BACK_IRON_T)]
    out, z = [], 0.0
    for name, kind, t in seq:
        out.append((name, kind, round(z, 6), round(z + t, 6)))
        z += t
    P.stack = lambda: out
    P.L_STACK = out[-1][3]


class CoilSlice(M.Slice):
    """Slice with one FEMM circuit per coil."""

    def __init__(self, k, pole_shift):
        super().__init__(k)
        self.pole_shift = pole_shift          # rotor coil poles vs magnets, in pole pitches
        self.coils = []                       # (name, kind, disc, index, turns)

    def regions(self, theta_rotor_deg, pm_on=True):
        L, reg = self.L, []
        self.coils = []

        def add(x0, x1, y0, y1, mat, mesh, group=0, circ="<None>", turns=0, magdir=0):
            reg.append(dict(x0=x0, x1=x1, y0=y0, y1=y1, mat=mat, mesh=mesh,
                            group=group, circ=circ, turns=turns, magdir=magdir))

        def comb(y0, y1, n, pitch, x_off, w_core, w_body, w_coil, margin, t, group, name, kind, nturns):
            for k in range(n):
                xc = x_off + (k + 0.5) * pitch
                a, b = xc - 0.5 * w_core, xc + 0.5 * w_core
                ab, bb = xc - 0.5 * w_body, xc + 0.5 * w_body
                lo, hi = ab - w_coil, bb + w_coil
                circ = f"{name}_{k}"
                self.coils.append((circ, kind, name, k, nturns))
                for (s0, s1) in ((y0, y0 + t), (y1 - t, y1)):
                    add(lo, a, s0, s1, P.MAT_AIR, 0.5)
                    add(a, b, s0, s1, P.MAT_CORE, 0.5, group)
                    add(b, hi, s0, s1, P.MAT_AIR, 0.5)
                if margin > t + 1e-9:
                    for (s0, s1) in ((y0 + t, y0 + margin), (y1 - margin, y1 - t)):
                        add(lo, ab, s0, s1, P.MAT_AIR, 0.6)
                        add(ab, bb, s0, s1, P.MAT_CORE, 0.8, group)
                        add(bb, hi, s0, s1, P.MAT_AIR, 0.6)
                add(lo, ab, y0 + margin, y1 - margin, P.MAT_COIL, 1.2, group, circ, nturns)
                add(ab, bb, y0 + margin, y1 - margin, P.MAT_CORE, 1.2, group)
                add(bb, hi, y0 + margin, y1 - margin, P.MAT_COIL, 1.2, group, circ, -nturns)
                add(hi, xc + pitch - 0.5 * w_body - w_coil, y0, y1, P.MAT_AIR, 1.0)

        x_rot = self.x_of_angle(theta_rotor_deg)
        add(0, L, -self.y_air, 0, P.MAT_AIR, 3.0)
        add(0, L, P.L_STACK, P.L_STACK + self.y_air, P.MAT_AIR, 3.0)
        for name, kind, y0, y1 in P.stack():
            if kind == "back_iron":
                add(0, L, y0, y1, M.back_iron_material(), 1.5, M.GROUP_ROTOR)
            elif kind == "gap":
                n_cell = max(1, round(L / M.GAP_CELL))
                for i in range(n_cell):
                    add(L * i / n_cell, L * (i + 1) / n_cell, y0, y1, P.MAT_AIR, M.GAP_MESH)
            elif kind == "pm":
                w = P.PM_ARC_RATIO * self.tau_p
                for j in range(P.N_POLES):
                    xc = x_rot + (j + 0.5) * self.tau_p
                    add(xc - w / 2, xc + w / 2, y0, y1, P.MAT_PM if pm_on else P.MAT_AIR, 0.6,
                        M.GROUP_ROTOR, magdir=(90 if j % 2 == 0 else 270) if pm_on else 0)
                    add(xc + w / 2, xc + self.tau_p - w / 2, y0, y1, P.MAT_AIR, 0.6)
            elif kind == "stator":
                comb(y0, y1, P.N_SLOTS, self.tau_s, 0.0, self.w_tooth, self.wb_tooth, P.COIL_W_S,
                     P.COIL_AX_MARGIN_S, P.T_SHOE_S, M.GROUP_STATOR, name, "S", P.N_TURNS_S)
            elif kind == "rotor":
                comb(y0, y1, P.N_POLES, self.tau_p, x_rot + self.pole_shift * self.tau_p, self.w_pole,
                     self.wb_pole, P.COIL_W_R, P.COIL_AX_MARGIN_R, P.T_SHOE_R, M.GROUP_ROTOR, name, "R",
                     P.N_TURNS_F)
        return reg

    def build(self, theta_rotor_deg, currents, pm_on=True):
        """As femm_model.Slice.build, with one circuit per coil (and per piece of
        a coil side cut by the periodic boundary, at its share of the current)."""
        theta = theta_rotor_deg
        for _ in range(20):
            try:
                pieces = []
                for g in self.regions(theta, pm_on):
                    for (a, b) in self._wrap(g["x0"], g["x1"]):
                        pieces.append((a, b, g))
                break
            except M.Sliver:
                theta += math.degrees(0.11 / self.r)
        else:
            raise RuntimeError("could not place rotor without slivers")
        L = self.L
        snap_x = M._snapper([v for (a, b, g) in pieces for v in (a, b)] + [0.0, L])
        snap_y = M._snapper([v for (a, b, g) in pieces for v in (g["y0"], g["y1"])])
        pieces = [(snap_x(a), snap_x(b), dict(g, y0=snap_y(g["y0"]), y1=snap_y(g["y1"])))
                  for (a, b, g) in pieces]
        rnd = lambda v: round(v, M.ROUND)
        nodes, hedges, vedges = set(), {}, {}
        for (a, b, g) in pieces:
            a, b, y0, y1 = rnd(a), rnd(b), rnd(g["y0"]), rnd(g["y1"])
            nodes.update([(a, y0), (b, y0), (a, y1), (b, y1)])
            hedges.setdefault(y0, []).append((a, b))
            hedges.setdefault(y1, []).append((a, b))
            vedges.setdefault(a, []).append((y0, y1))
            vedges.setdefault(b, []).append((y0, y1))
        segs, by_y, by_x = set(), {}, {}
        for (x, y) in nodes:
            by_y.setdefault(y, []).append(x)
            by_x.setdefault(x, []).append(y)
        for y, edges in hedges.items():
            xs = sorted(by_y[y])
            for (a, b) in edges:
                pts = [x for x in xs if a <= x <= b]
                segs.update(((pts[i], y), (pts[i + 1], y)) for i in range(len(pts) - 1))
        for x, edges in vedges.items():
            ys = sorted(by_x[x])
            for (a, b) in edges:
                pts = [y for y in ys if a <= y <= b]
                segs.update(((x, pts[i]), (x, pts[i + 1])) for i in range(len(pts) - 1))
        femm.newdocument(0)
        femm.mi_probdef(0, "millimeters", "planar", 1e-8, self.depth, 30)
        for m in {P.MAT_AIR, P.MAT_CORE, M.back_iron_material(), P.MAT_PM, P.MAT_COIL}:
            femm.mi_getmaterial(m)
        for (circ, *_r) in self.coils:
            femm.mi_addcircprop(circ, currents.get(circ, 0.0), 1)
        for (x, y) in nodes:
            femm.mi_addnode(x, y)
        for (p, q) in segs:
            femm.mi_addsegment(p[0], p[1], q[0], q[1])
        ymin, ymax = rnd(-self.y_air), rnd(P.L_STACK + self.y_air)
        femm.mi_addboundprop("A0", 0, 0, 0, 0, 0, 0, 0, 0, 0)
        for (p, q) in segs:
            if p[1] == q[1] and p[1] in (ymin, ymax):
                femm.mi_selectsegment(0.5 * (p[0] + q[0]), p[1])
        femm.mi_setsegmentprop("A0", 0, 1, 0, 0)
        femm.mi_clearselected()
        xL = rnd(L)
        left = sorted((p[1], q[1]) for (p, q) in segs if p[0] == q[0] == 0.0)
        right = sorted((p[1], q[1]) for (p, q) in segs if p[0] == q[0] == xL)
        assert left == right, "periodic boundary edges do not match"
        for i, (ya, yb) in enumerate(left):
            femm.mi_addboundprop(f"pb{i}", 0, 0, 0, 0, 0, 0, 0, 0, 4)
            femm.mi_selectsegment(0.0, 0.5 * (ya + yb))
            femm.mi_selectsegment(xL, 0.5 * (ya + yb))
            femm.mi_setsegmentprop(f"pb{i}", 0, 1, 0, 0)
            femm.mi_clearselected()
        self.split = []                    # (piece circuit, parent coil, fraction)
        for (a, b, g) in pieces:
            x, y = 0.5 * (a + b), 0.5 * (g["y0"] + g["y1"])
            circ = g["circ"]
            full = g["x1"] - g["x0"]
            if circ != "<None>" and (b - a) < full - 1e-6:
                frac = (b - a) / full
                piece = f"{circ}_p{len(self.split)}"
                femm.mi_addcircprop(piece, currents.get(circ, 0.0) * frac, 1)
                self.split.append((piece, circ, frac))
                circ = piece
            femm.mi_addblocklabel(x, y)
            femm.mi_selectlabel(x, y)
            femm.mi_setblockprop(g["mat"], 0, g["mesh"], circ, g["magdir"], g["group"], g["turns"])
            femm.mi_clearselected()
        return theta

    def solve_at(self, theta, currents, path):
        self.build(theta, currents)
        femm.mi_saveas(path.replace("\\", "/"))
        femm.mi_analyze(1)
        femm.mi_loadsolution()
        torque = self.force_wst() * self.r * 1e-3 * SCALE
        psi = {c[0]: femm.mo_getcircuitproperties(c[0])[2] for c in self.coils}
        for piece, parent, frac in self.split:
            psi[parent] += frac * femm.mo_getcircuitproperties(piece)[2]
        return torque, psi


def resistance(kind):
    return R_S if kind == "S" else R_F


def heat(coils, cur):
    return sum(resistance(k) * cur.get(c, 0.0) ** 2 for (c, k, *_r) in coils)


def normalise(coils, cur, watts):
    h = heat(coils, cur)
    s = math.sqrt(watts / h) if h > 0 else 0.0
    return {c: v * s for c, v in cur.items()}


SGN = [1.0]                       # rotation sense of the stator field (set per run)


def sync_currents(sl, theta, angle, i_s_pk, i_f):
    """A2-T style drive: stator coils from the star-of-slots phase sequence,
    q-axis sine at electrical `angle` offset; rotor coils +-i_f by pole."""
    p = P.N_POLES // 2
    cur = {}
    for (c, kind, disc, k, n) in sl.coils:
        if kind == "S":
            ph = P.WINDING_SEQ[k]
            sgn = 1 if ph[1] == "+" else -1
            shift = {"A": 0.0, "B": -2 * math.pi / 3, "C": 2 * math.pi / 3}[ph[0]]
            cur[c] = sgn * i_s_pk / P.PARALLEL_PATHS * math.cos(angle + SGN[0] * p * math.radians(theta) + shift)
        else:
            cur[c] = i_f * (1 if k % 2 == 0 else -1)
    return cur


def run_order(key, path):
    order, shift = ORDERS[key]
    set_order(order)
    sl = CoilSlice(MID, shift)
    sl.regions(0.0)                                  # fills sl.coils
    n_s = sum(1 for c in sl.coils if c[1] == "S")
    n_r = sum(1 for c in sl.coils if c[1] == "R")
    # heat split of the A2-T drive, per coil
    f_share = BASE["P_field_W"] / HEAT
    i_f = math.sqrt(f_share * HEAT / (n_r * R_F)) if n_r else 0.0
    i_s_pk = math.sqrt(2) * P.PARALLEL_PATHS * math.sqrt((1 - (f_share if n_r else 0)) * HEAT / (n_s * R_S))
    i_s_pk_off = math.sqrt(2) * P.PARALLEL_PATHS * math.sqrt(HEAT / (n_s * R_S))
    res = {"order": order, "pole_shift": shift, "n_stator_coils": n_s, "n_rotor_coils": n_r,
           "heat_W": HEAT, "positions": list(POSITIONS)}
    # best current angle for the sync drives (scan at the first position)
    best = {}
    for mode, i_s, i_fr in (("sync", i_s_pk, i_f), ("sync_off", i_s_pk_off, 0.0)):
        scan = []
        for a in range(0, 360, 30):
            t, _ = sl.solve_at(POSITIONS[0], sync_currents(sl, POSITIONS[0], math.radians(a), i_s, i_fr), path)
            scan.append((t, a))
        t0, a0 = max(scan)
        fine = []
        for da in (-10, -5, 0, 5, 10):
            t, _ = sl.solve_at(POSITIONS[0], sync_currents(sl, POSITIONS[0], math.radians(a0 + da), i_s, i_fr),
                               path)
            fine.append((t, a0 + da))
        best[mode] = max(fine)[1]
        if mode == "sync":                    # rotation sense: the right one keeps the torque at 15 deg el.
            trial = []
            for sg in (1.0, -1.0):
                SGN[0] = sg
                t, _ = sl.solve_at(1.5, sync_currents(sl, 1.5, math.radians(best[mode]), i_s, i_fr), path)
                trial.append((t, sg))
            SGN[0] = max(trial)[1]
            res["rotation_sense"] = SGN[0]
        tq = []
        for th in POSITIONS:
            t, _ = sl.solve_at(th, sync_currents(sl, th, math.radians(best[mode]), i_s, i_fr), path)
            tq.append(t)
        res[mode] = dict(torque=tq, mean=sum(tq) / len(tq), angle_deg=best[mode])
        print(f"  {key} {mode}: {res[mode]['mean']:.2f} N*m (angle {best[mode]} deg)", flush=True)
    for name, rotor_free in (("free_stator", False), ("free", True)):
        res[name] = free_drive(sl, path, best, i_s_pk, i_f, rotor_free, key)
    return res


def free_drive(sl, path, best, i_s_pk, i_f, rotor_free, key):
    """Per-coil optimum at each position; rotor_free=False keeps the rotor coils at 0."""
    allowed = [c for c in sl.coils if rotor_free or c[1] == "S"]
    free, rotor_share, detail = [], [], []
    for th in POSITIONS:
        cur = sync_currents(sl, th, math.radians(best["sync"]), i_s_pk, i_f if rotor_free else 0.0)
        cur = normalise(sl.coils, cur, HEAT)
        hist = []
        for it in range(ITERS):
            _, psi_p = sl.solve_at(th + DTH, cur, path)
            _, psi_m = sl.solve_at(th - DTH, cur, path)
            g = {c: (psi_p[c] - psi_m[c]) / math.radians(2 * DTH) * SCALE for c in psi_p}
            opt = normalise(sl.coils, {c: (g[c] / resistance(k) if (c, k) in {(x[0], x[1]) for x in allowed}
                                           else 0.0) for (c, k, *_r) in sl.coils}, HEAT)
            w = 1.0 if it == 0 else 0.5
            cur = normalise(sl.coils, {c: (1 - w) * cur[c] + w * opt[c] for c in cur}, HEAT)
            t, _ = sl.solve_at(th, cur, path)
            hist.append(t)
            print(f"  {key} {'free' if rotor_free else 'free_stator'} @ {th:.1f} deg, iter {it}: {t:.2f} N*m",
                  flush=True)
        free.append(max(hist))
        rh = sum(resistance(k) * cur[c] ** 2 for (c, k, *_r) in sl.coils if k == "R")
        rotor_share.append(rh / HEAT)
        detail.append(dict(theta=th, history=hist,
                           rotor_heat_share=rh / HEAT,
                           currents={c: cur[c] for c in cur}))
    out = dict(torque=free, mean=sum(free) / len(free), rotor_heat_share=rotor_share, detail=detail)
    print(f"  {key} {'free' if rotor_free else 'free_stator'}: {out['mean']:.2f} N*m", flush=True)
    return out


def main():
    keys = [a for a in sys.argv[1:] if a in ORDERS] or list(ORDERS)
    only_fs = "--free-stator" in sys.argv          # add the free_stator case to finished orders
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    out.update(design="a2t", heat_W=HEAT, R_stator_coil=R_S, R_rotor_coil=R_F, scale_mid_to_full=SCALE)
    M.open_femm()
    path = os.path.join(HERE, "_work_order.fem")
    t0 = time.time()
    for key in keys:
        tk = time.time()
        if only_fs and key in out:
            set_order(ORDERS[key][0])
            sl = CoilSlice(MID, ORDERS[key][1])
            sl.regions(0.0)
            n_s = sum(1 for c in sl.coils if c[1] == "S")
            i_s0 = math.sqrt(2) * P.PARALLEL_PATHS * math.sqrt(HEAT / (n_s * R_S))
            out[key]["free_stator"] = free_drive(sl, path, {"sync": out[key]["sync_off"]["angle_deg"]},
                                                 i_s0, 0.0, False, key)
        else:
            out[key] = run_order(key, path)
        out[key]["seconds"] = time.time() - tk
        with open(OUT, "w") as fh:
            json.dump(out, fh, indent=1)
    M.close_femm()
    for ext in (".fem", ".ans"):
        if os.path.exists(path[:-4] + ext):
            os.remove(path[:-4] + ext)
    print(f"\n{'order':10s} {'sync':>8s} {'rotor off':>10s} {'stator free':>12s} {'free':>8s}"
          f"   (N*m at {HEAT:.0f} W copper heat)")
    for key in ORDERS:
        if key in out:
            r = out[key]
            fs = r.get("free_stator", {}).get("mean", float("nan"))
            print(f"{key:10s} {r['sync']['mean']:8.2f} {r['sync_off']['mean']:10.2f} {fs:12.2f} {r['free']['mean']:8.2f}"
                  f"   free rotor heat {100 * sum(r['free']['rotor_heat_share']) / 3:.0f} %")
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
