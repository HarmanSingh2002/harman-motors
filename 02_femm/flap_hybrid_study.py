"""
Flap hybrid study: the user's air-core "flap" motor (flat wedge pancake coils,
8 rotor / 6 stator coils per layer, 5 layers S-R-S-R-S, 4 mm coils, 2 mm
gaps, no iron, no magnets) combined with the sketch-2 principle: permanent-
magnet rings with a laminated back iron on both ends of the stack, turning
with the rotor.

Compared at the flap motor's own size and at equal copper heat:
  flap        air-core coils only, stator 3-phase sine + rotor DC coils
              (sanity check against the user's 0.61 mN*m/W)
  hybrid      + 8-pole magnet rings and back irons at both ends
  hybrid_noR  hybrid with the rotor coils removed (all heat in the stator)
and refinements of the hybrid (thinner running gaps, more poles).

Torque comes only from the radial coil sides (end arcs carry tangential
current -> no torque); the active radial band is solved in 2D slices.
Copper loss uses the full mean turn length of each wedge coil.

Run:  python 02_femm/flap_hybrid_study.py
(one FEMM job at a time -- see CLAUDE.md)
Writes 02_femm/results_flap_hybrid.json and flap_hybrid.png.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import femm_model as M  # noqa: E402

P = M.P
import femm  # noqa: E402

RHO_CU = P.rho_cu()            # ohm*m at the assumed winding temperature
FILL = 0.60                    # copper fill of a coil band (user's slide)
HEAT = 100.0                   # W of copper heat for every comparison
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"

# user's flap geometry (slides)
FLAP = dict(
    n_s=6, span_s=57.6, band_s=10.8, r_s=(14.0, 61.0),      # stator coils per layer
    n_r=8, span_r=43.2, band_r=8.5, r_r=(20.0, 57.0),       # rotor coils per layer
    t_coil=4.0, gap=2.0, n_stator_layers=3, n_rotor_layers=2,
)


def mlt(span_deg, band, r0, r1):
    """Mean turn length [mm] of a wedge pancake coil (band-centre path)."""
    ri, ro = r0 + band / 2, r1 - band / 2
    side = 2 * (r1 - r0 - band)
    arc_o = ro * math.radians(span_deg) - band
    arc_i = max(ri * math.radians(span_deg) - band, 0.0)
    return side + arc_o + arc_i


def copper_volume(d, rotor=True):
    """m^3 of copper (stator, rotor)."""
    vs = d["n_s"] * d["n_stator_layers"] * mlt(d["span_s"], d["band_s"], *d["r_s"]) \
        * d["band_s"] * d["t_coil"] * FILL * 1e-9
    vr = d["n_r"] * d["n_rotor_layers"] * mlt(d["span_r"], d["band_r"], *d["r_r"]) \
        * d["band_r"] * d["t_coil"] * FILL * 1e-9 if rotor else 0.0
    return vs, vr


class FlapSlice(M.Slice):
    """2D slice through the radial coil sides at radius r (depth dr)."""

    def __init__(self, r, depth, d, magnets, t_pm, t_bi, poles):
        self.d, self.magnets, self.t_pm, self.t_bi, self.poles = d, magnets, t_pm, t_bi, poles
        self.r, self.depth = r, depth
        self.L = 2 * math.pi * r
        self.y_air = 10.0
        g, tc = d["gap"], d["t_coil"]
        seq = []
        if magnets:
            seq += [("bi_A", "bi", t_bi), ("pm_A", "pm", t_pm), ("g1", "gap", g)]
        kinds = d.get("kinds", ["S", "R", "S", "R", "S"])
        for i, k in enumerate(kinds):
            seq.append((f"{k}{i}", k, tc))
            if i < len(kinds) - 1:
                seq.append((f"g{i + 2}", "gap", g))
        if magnets:
            seq += [("g_end", "gap", g), ("pm_B", "pm", t_pm), ("bi_B", "bi", t_bi)]
        z, self.layers = 0.0, []
        for name, kind, t in seq:
            self.layers.append((name, kind, z, z + t))
            z += t
        self.length = z
        self.gaps = [(n, a, b) for n, k, a, b in self.layers if k == "gap"]

    def x_of_angle(self, deg):
        return math.radians(deg) * self.r

    def regions(self, theta_rotor_deg, pm_on=True):
        d, L, r = self.d, self.L, self.r
        reg = []

        def add(x0, x1, y0, y1, mat, mesh, group=0, circ="<None>", turns=0, magdir=0):
            reg.append(dict(x0=x0, x1=x1, y0=y0, y1=y1, mat=mat, mesh=mesh, group=group,
                            circ=circ, turns=turns, magdir=magdir))

        def row(y0, y1, items, group, mesh_air=1.0):
            """items: [(x0, x1, mat, circ, turns, magdir, mesh)] -> fill the rest with air."""
            if not items:
                add(0, L, y0, y1, P.MAT_AIR, mesh_air)
                return
            items = sorted(items)
            x = items[0][0]
            start = x
            for (a, b, mat, circ, turns, magdir, mesh) in items:
                if a > x + 1e-9:
                    add(x, a, y0, y1, P.MAT_AIR, mesh_air)
                add(a, b, y0, y1, mat, mesh, group, circ, turns, magdir)
                x = b
            if start + L > x + 1e-9:
                add(x, start + L, y0, y1, P.MAT_AIR, mesh_air)

        add(0, L, -self.y_air, 0, P.MAT_AIR, 3.0)
        add(0, L, self.length, self.length + self.y_air, P.MAT_AIR, 3.0)
        th = theta_rotor_deg
        for name, kind, y0, y1 in self.layers:
            if kind == "gap":
                add(0, L, y0, y1, P.MAT_AIR, 0.5)
            elif kind == "bi":
                add(0, L, y0, y1, P.MAT_CORE, 1.5, M.GROUP_ROTOR)
            elif kind == "pm":
                pitch = 360.0 / self.poles
                items = []
                for j in range(self.poles):
                    c = th + (j + 0.5) * pitch
                    w = 0.8 * pitch
                    mat = P.MAT_PM if pm_on else P.MAT_AIR
                    items.append((r * math.radians(c - w / 2), r * math.radians(c + w / 2), mat,
                                  "<None>", 0, 90 if j % 2 == 0 else 270, 1.0))
                row(y0, y1, items, M.GROUP_ROTOR)
            elif kind == "S":
                items = []
                n, span, band = d["n_s"], d["span_s"], d["band_s"]
                seq = P.winding_sequence(n, self.poles // 2)
                for k in range(n):
                    c = (k + 0.5) * 360.0 / n
                    ph, sgn = seq[k][0], (1 if seq[k][1] == "+" else -1)
                    a = r * math.radians(c - span / 2)
                    b = r * math.radians(c + span / 2)
                    items += [(a, a + band, P.MAT_COIL, ph, sgn, 0, 1.0),
                              (b - band, b, P.MAT_COIL, ph, -sgn, 0, 1.0)]
                row(y0, y1, items, M.GROUP_STATOR)
            elif kind == "R":
                items = []
                n, span, band = d["n_r"], d["span_r"], d["band_r"]
                pitch = 360.0 / max(n, 1)
                for j in range(n):
                    c = th + (j + 0.5) * pitch
                    sgn = 1 if j % 2 == 0 else -1
                    a = r * math.radians(c - span / 2)
                    b = r * math.radians(c + span / 2)
                    items += [(a, a + band, P.MAT_COIL, "F", sgn, 0, 1.0),
                              (b - band, b, P.MAT_COIL, "F", -sgn, 0, 1.0)]
                row(y0, y1, items, M.GROUP_ROTOR)
        return reg


def make_slices(d, magnets, t_pm, t_bi, poles, rotor_coils):
    """Radial strips over the band where radial coil sides exist."""
    s0, s1 = d["r_s"][0] + d["band_s"], d["r_s"][1] - d["band_s"]
    r0, r1 = d["r_r"][0] + d["band_r"], d["r_r"][1] - d["band_r"]
    edges = sorted({s0, s1} | ({r0, r1} if rotor_coils else set()))
    mids = []
    for a, b in zip(edges, edges[1:]):
        n = max(1, round((b - a) / 10.0))
        mids += [(a + (k + 0.5) * (b - a) / n, (b - a) / n) for k in range(n)]
    out = []
    for r, dr in mids:
        dd = dict(d)
        if not (rotor_coils and r0 <= r <= r1):
            dd["n_r"] = 0
        if not (s0 <= r <= s1):
            dd["n_s"] = 0
        out.append(FlapSlice(r, dr, dd, magnets, t_pm, t_bi, poles))
    return out


def solve_torque(slices, at_s_pk, angle, at_r, theta):
    """Total torque [N*m] for stator ampere-turn amplitude at_s_pk (per coil
    side, sine, current-vector angle `angle`), rotor DC ampere-turns at_r."""
    P.PARALLEL_PATHS = 1
    total, bmax = 0.0, 0.0
    cur = [at_s_pk * math.cos(angle - k * 2 * math.pi / 3) for k in range(3)]
    for s in slices:
        P.L_STACK = s.length
        s.build_and_solve(theta, cur, at_r, True,
                          os.path.join(HERE, "_work_flap.fem"))
        try:
            total += s.force_wst() * s.r * 1e-3
        except Exception as e:                         # noqa: BLE001
            if "No area selected" not in str(e):       # strip has no rotor parts:
                raise                                  # no torque on it
            femm.mo_clearblock()
        for name, kind, y0, y1 in s.layers:
            if kind == "bi":
                for i in range(90):
                    bmax = max(bmax, s.b_mag((i + 0.5) * s.L / 90, 0.5 * (y0 + y1)))
    return total, bmax


def evaluate(label, d, magnets, rotor_coils, t_pm=3.0, t_bi=6.0, poles=8, heat_split=0.5):
    """Mean torque at HEAT watts of copper loss, best current angle, averaged
    over rotor positions across one electrical period."""
    vs, vr = copper_volume(d, rotor=rotor_coils)
    p_s = HEAT * (heat_split if rotor_coils else 1.0)
    p_r = HEAT - p_s if rotor_coils else 0.0
    js = math.sqrt(p_s / (RHO_CU * vs))                       # A/m^2 rms
    at_s_pk = math.sqrt(2) * js * d["band_s"] * d["t_coil"] * FILL * 1e-6
    at_r = math.sqrt(p_r / (RHO_CU * vr)) * d["band_r"] * d["t_coil"] * FILL * 1e-6 if vr else 0.0
    slices = make_slices(d, magnets, t_pm, t_bi, poles, rotor_coils)
    pp = poles // 2
    # best current angle at theta = 0, then direction of travel
    angs = [2 * math.pi * k / 12 for k in range(12)]
    t0 = [solve_torque(slices, at_s_pk, a, at_r, 0.0)[0] for a in angs]
    a0 = angs[max(range(12), key=lambda k: t0[k])]
    period = 360.0 / pp
    th_list = [period * k / 6 for k in range(6)]
    best = None
    for sgn in (1, -1):
        res = [solve_torque(slices, at_s_pk, a0 + sgn * pp * math.radians(th), at_r, th)
               for th in th_list]
        tq = [x[0] for x in res]
        if best is None or sum(tq) > sum(best[0]):
            best = (tq, max(x[1] for x in res))
    tq, bmax = best
    mean = sum(tq) / len(tq)
    # active mass: copper + resin discs (+ magnets, back iron)
    resin = 1.2e-6 * (d["n_stator_layers"] * math.pi * (d["r_s"][1] ** 2 - d["r_s"][0] ** 2)
                      + d["n_rotor_layers"] * math.pi * (d["r_r"][1] ** 2 - d["r_r"][0] ** 2)) \
        * d["t_coil"] * 1e-3 * 1000 * 0.5                    # half of each disc is resin
    m_cu = (vs + vr) * P.DENSITY["copper"]
    area = math.pi * (d["r_r"][1] ** 2 - d["r_r"][0] ** 2)
    m_pm = 2 * area * 0.8 * t_pm * 1e-9 * P.DENSITY["ndfeb"] if magnets else 0.0
    m_bi = 2 * area * t_bi * 1e-9 * P.DENSITY["steel"] if magnets else 0.0
    mass = m_cu + resin + m_pm + m_bi
    out = dict(label=label, torque_mNm=1e3 * mean, mNm_per_W=1e3 * mean / HEAT,
               torque_ripple=(max(tq) - min(tq)) / mean if mean else None,
               at_stator_pk=at_s_pk, at_rotor=at_r, J_stator_rms_A_mm2=js / 1e6,
               back_iron_peak_T=bmax if magnets else None, magnets_kg=m_pm,
               active_mass_kg=mass, Nm_per_kg=mean / mass,
               poles=poles, gap_mm=d["gap"], t_pm=t_pm if magnets else 0, t_bi=t_bi if magnets else 0)
    print(f"{label:52s} {out['torque_mNm']:8.1f} mN*m at {HEAT:.0f} W -> {out['mNm_per_W']:6.2f} mN*m/W | "
          f"active mass {mass:.2f} kg, magnets {m_pm:.2f} kg | back iron "
          f"{bmax:.2f} T" if magnets else
          f"{label:52s} {out['torque_mNm']:8.1f} mN*m at {HEAT:.0f} W -> {out['mNm_per_W']:6.2f} mN*m/W | "
          f"active mass {mass:.2f} kg", flush=True)
    return out


def main():
    t0 = time.time()
    M.open_femm()
    rows = []
    rows.append(evaluate("flap: air-core, stator sine + rotor DC (check)", FLAP, False, True))
    rows.append(evaluate("hybrid: flap stack + end magnets, rotor coils on", FLAP, True, True))
    rows.append(evaluate("hybrid, rotor coils removed (all heat in stator)", FLAP, True, False))
    thin = dict(FLAP, gap=1.0)
    rows.append(evaluate("hybrid, no rotor coils, 1 mm running gaps", thin, True, False))
    rows.append(evaluate("hybrid, no rotor coils, 1 mm gaps, 16 poles / 12 coils",
                         dict(thin, n_s=12, span_s=28.8, band_s=5.4), True, False, poles=16))
    # refinement: the empty rotor layers removed -> the three stator layers
    # merge into one 12 mm coreless stator between the two magnet rotors
    merged = dict(thin, n_s=12, span_s=28.8, band_s=5.4, kinds=["S"], t_coil=12.0,
                  n_stator_layers=1, n_rotor_layers=0)
    rows.append(evaluate("refined: one 12 mm coreless stator, 16 poles, 1 mm gaps",
                         merged, True, False, poles=16))
    M.close_femm()
    for f in ("_work_flap.fem", "_work_flap.ans"):
        if os.path.exists(os.path.join(HERE, f)):
            os.remove(os.path.join(HERE, f))
    with open(os.path.join(HERE, "results_flap_hybrid.json"), "w") as f:
        json.dump(dict(heat_W=HEAT, fill=FILL, rows=rows, seconds=round(time.time() - t0)), f,
                  indent=1)
    plot(rows)
    print(f"{time.time() - t0:.0f} s")


def plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                         "axes.titlesize": 11, "axes.titleweight": "bold",
                         "axes.titlelocation": "left"})
    fig, ax = plt.subplots(figsize=(11, 4.6))
    labels = [r["label"] for r in rows][::-1]
    vals = [r["mNm_per_W"] for r in rows][::-1]
    bars = ax.barh(labels, vals, color=[SERIES[0]] * (len(vals) - 1) + [SERIES[1]], height=0.6)
    for b, v in zip(bars, vals):
        ax.text(v * 1.06, b.get_y() + b.get_height() / 2, f"{v:.2f}", va="center",
                fontsize=9, color=INK)
    ax.set_xscale("log")
    ax.set_xlabel("torque per watt of copper heat (mN·m / W) at 100 W, log scale")
    ax.set_title("Air-core flap stack vs. flap stack between magnet rings (Ø156 mm, same coils)")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "flap_hybrid.png"), dpi=140)


if __name__ == "__main__":
    main()
