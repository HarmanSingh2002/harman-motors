"""
Rotor-electromagnet sweep: how much of the torque can the wound rotor discs
(sketch items 2, 4) carry, and what does it cost in mass?

Sweeps end-ring magnet thickness PM_T against rotor disc length L_ROTOR (the
field-coil height grows with it), everything else as in 01_specs/params.py.
For each design, at rated stator current on the q-axis:
    T_off    field coils off (magnets only)
    T_rated  field at the rated current density  (J_F_RATED)
    T_boost  field at twice that                   (short-time boost)
and the peak |B| in teeth / rotor poles / back iron in the boost case.
Rotor-EM torque share = (T - T_off) / T.

Mass: Pass 2 CAD mass (03_cad_renders/export/assembly_report.json) plus the
change in magnets, rotor discs (cores, field copper, carrier, axle rail,
per mm of disc length, calibrated on the CAD parts) and drum / axle length.

Run:  python 02_femm/rotor_em_sweep.py [--quick]
(one FEMM script at a time -- see CLAUDE.md)
Writes 02_femm/rotor_em_sweep.json and rotor_em_sweep.png.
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
import axial_v1_check as C  # noqa: E402

P = M.P
QUICK = "--quick" in sys.argv
PM_LIST = [2.0, 1.5, 1.0, 0.5, 0.0] if not QUICK else [2.0, 0.0]
LR_LIST = [10.0, 16.0, 22.0, 28.0] if not QUICK else [10.0, 28.0]
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]   # validated order
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"

BASE = dict(PM_T=P.PM_T, L_ROTOR=P.L_ROTOR)
_stack_orig = P.stack


def _stack_no_pm():
    """Stack without the magnet layers (PM_T = 0 design), z re-packed."""
    out, z = [], 0.0
    for name, kind, z0, z1 in _stack_orig():
        if kind == "pm":
            continue
        out.append((name, kind, round(z, 6), round(z + z1 - z0, 6)))
        z += z1 - z0
    return out


def set_design(pm_t, l_rotor):
    P.PM_T, P.L_ROTOR = (pm_t if pm_t > 0 else 1.0), l_rotor
    P.stack = _stack_orig if pm_t > 0 else _stack_no_pm
    P.L_COIL_R = P.L_ROTOR - 2 * P.COIL_AX_MARGIN_R
    P.A_COIL_F = P.COIL_W_R * P.L_COIL_R * 1e-6
    P.L_STACK = P.stack()[-1][3]


def field_current(j):
    """Field-coil current [A] for current density j [A/m^2] in this window."""
    return j * P.A_COIL_F * P.FILL_F / P.N_TURNS_F


# ---------------------------------------------------------------------------
# mass model (kg), relative to the Pass 2 CAD assembly
# ---------------------------------------------------------------------------
def rotor_disc_mass_per_mm():
    """kg per mm of rotor-disc length, both discs: cores + carrier + axle rail
    (steel / composite) and field copper (per mm of coil height)."""
    d = P.DENSITY
    core_area = sum(P.core_arc_width(r, P.N_POLES, P.SLOT_W_R) * 0.1
                    for r in [P.R_CORE_I + 0.1 * (k + 0.5)
                              for k in range(int(10 * (P.R_CORE_O - P.R_CORE_I)))])
    cores = P.N_POLES * core_area * d["steel"]
    # CAD calibration (rotor_2 parts of the Pass 2 export, mm^3 per mm)
    carrier, rail, coil_window = 5046.0, 1805.0, 9358.0
    comp = (carrier + rail) * d["composite"]
    copper = coil_window * P.FILL_F * d["copper"]
    return 2 * (cores + comp) * 1e-9, 2 * copper * 1e-9


def structure_mass_per_mm():
    """kg per mm of active stack: aluminium drum shell + stainless axle."""
    d = P.DENSITY
    return (P.annulus_area(P.R_DRUM_I, P.R_DRUM_O) * d["aluminium"]
            + P.annulus_area(P.R_AXLE_BORE, P.R_AXLE_O) * d["steel"]) * 1e-9


def mass(pm_t, l_rotor, base_total):
    iron, cu = rotor_disc_mass_per_mm()
    dl = l_rotor - BASE["L_ROTOR"]
    d_rotor = (iron + cu) * dl
    d_stack = (2 * dl + 2 * (pm_t - BASE["PM_T"])) * structure_mass_per_mm()
    area = sum(P.annulus_area(a, b) for a, b in P.CORE_SECTIONS) * P.PM_ARC_RATIO
    pm = 2 * area * pm_t * 1e-9 * P.DENSITY["ndfeb"]
    pm0 = 2 * area * BASE["PM_T"] * 1e-9 * P.DENSITY["ndfeb"]
    rotor_em = (iron + cu) * l_rotor          # both rotor discs incl. carriers
    return dict(total=base_total + d_rotor + d_stack + pm - pm0, magnets=pm,
                rotor_em_discs=rotor_em)


# ---------------------------------------------------------------------------
def evaluate(mach, i_pk, sign, want_b):
    """Torques for one design (rotor at a fixed position), sum over slices."""
    th = 0.13 * 360.0 / P.POLE_PAIRS
    i_rated = field_current(P.J_F_RATED)
    nl = mach.run(th, (0, 0, 0), i_rated)
    d = cmath.phase(C.space_vector(nl["psi"]))
    cur = C.abc(i_pk, d + sign * math.pi / 2)
    out = {}
    for key, i_f in (("off", 0.0), ("rated", i_rated), ("boost", 2 * i_rated)):
        r = mach.run(th, cur, i_f, want_b=(want_b and key == "boost"))
        out[key] = r["torque"]
        if r["b"]:
            out["b_boost"] = {k: max(x[k] for x in r["b"])
                              for k in ("stator_tooth", "rotor_pole", "back_iron")}
    out["i_field_rated"] = i_rated
    return out


def main():
    t0 = time.time()
    with open(os.path.join(HERE, "..", "03_cad_renders", "export", "assembly_report.json")) as f:
        base_total = json.load(f)["mass_total_kg"]
    i_pk = P.I_RATED_RMS * math.sqrt(2)
    M.open_femm()

    # torque direction for this geometry: decided once on the Pass 2 design
    set_design(BASE["PM_T"], BASE["L_ROTOR"])
    mach = C.Machine()
    th = 0.13 * 360.0 / P.POLE_PAIRS
    nl = mach.run(th, (0, 0, 0), P.I_FIELD_RATED)
    d = cmath.phase(C.space_vector(nl["psi"]))
    tp = mach.run(th, C.abc(i_pk, d + math.pi / 2), P.I_FIELD_RATED)["torque"]
    sign = 1.0 if tp > 0 else -1.0

    rows = []
    for pm_t in PM_LIST:
        for l_r in LR_LIST:
            set_design(pm_t, l_r)
            mach = C.Machine()
            if pm_t == 0:
                for s in mach.slices:                  # magnets absent
                    s.gaps = P.layers("gap")
            r = evaluate(mach, i_pk, sign, want_b=True) if pm_t > 0 else \
                evaluate_no_pm(mach, i_pk, sign)
            m = mass(pm_t, l_r, base_total)
            row = dict(PM_T=pm_t, L_ROTOR=l_r, T_off=r["off"], T_rated=r["rated"],
                       T_boost=r["boost"],
                       share_rated=(r["rated"] - r["off"]) / r["rated"],
                       share_boost=(r["boost"] - r["off"]) / r["boost"],
                       b_boost=r.get("b_boost"), mass=m,
                       field_power_rated_W=field_power(),
                       torque_per_kg_rated=r["rated"] / m["total"],
                       stack_mm=P.L_STACK)
            rows.append(row)
            b = row["b_boost"] or {}
            print(f"PM {pm_t:3.1f} mm  rotor disc {l_r:4.1f} mm | T off {r['off']:6.2f}  "
                  f"rated {r['rated']:6.2f}  boost {r['boost']:6.2f} N*m | EM share "
                  f"{100 * row['share_rated']:5.1f} % / {100 * row['share_boost']:5.1f} % | "
                  f"mass {m['total']:5.2f} kg (magnets {m['magnets']:.2f}) | "
                  f"B boost tooth {b.get('stator_tooth', 0):.2f} pole {b.get('rotor_pole', 0):.2f} "
                  f"BI {b.get('back_iron', 0):.2f} | field {row['field_power_rated_W']:.0f} W", flush=True)
    M.close_femm()
    mach.cleanup()
    set_design(BASE["PM_T"], BASE["L_ROTOR"])
    with open(os.path.join(HERE, "rotor_em_sweep.json"), "w") as f:
        json.dump(dict(stator_current_rms=P.I_RATED_RMS, J_field_rated=P.J_F_RATED,
                       rows=rows, seconds=round(time.time() - t0)), f, indent=1)
    plot(rows)
    print(f"{mach.n_solves} solves in last design; total {time.time() - t0:.0f} s")


def evaluate_no_pm(mach, i_pk, sign):
    """PM_T = 0: no magnets, field coils only (T_off is zero by construction)."""
    th = 0.13 * 360.0 / P.POLE_PAIRS
    i_rated = field_current(P.J_F_RATED)
    out = {"off": 0.0}
    for key, i_f in (("rated", i_rated), ("boost", 2 * i_rated)):
        nl = mach.run(th, (0, 0, 0), i_f, pm_on=False)
        d = cmath.phase(C.space_vector(nl["psi"]))
        r = mach.run(th, C.abc(i_pk, d + sign * math.pi / 2), i_f, pm_on=False,
                     want_b=(key == "boost"))
        out[key] = r["torque"]
        if r["b"]:
            out["b_boost"] = {k: max(x[k] for x in r["b"])
                              for k in ("stator_tooth", "rotor_pole", "back_iron")}
    return out


def field_power():
    """Rated field copper loss [W] for the current rotor-disc length."""
    mlt = P.mean_turn_length(P.N_POLES, P.SLOT_W_R, P.COIL_W_R) * 1e-3
    v_cu = 2 * P.N_POLES * mlt * P.A_COIL_F * P.FILL_F
    return P.rho_cu() * P.J_F_RATED ** 2 * v_cu


def plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                         "axes.titlesize": 11, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "legend.frameon": False})
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    for c, pm_t in zip(SERIES, PM_LIST):
        rs = [r for r in rows if r["PM_T"] == pm_t]
        lab = f"magnets {pm_t:.1f} mm" if pm_t > 0 else "no magnets"
        x = [r["L_ROTOR"] for r in rs]
        ax[0].plot(x, [100 * r["share_rated"] for r in rs], color=c, lw=2, marker="o", ms=5, label=lab)
        ax[1].plot([r["mass"]["total"] for r in rs], [r["T_rated"] for r in rs],
                   color=c, lw=2, marker="o", ms=5, label=lab)
        ax[2].plot([r["mass"]["total"] for r in rs], [r["T_boost"] for r in rs],
                   color=c, lw=2, marker="o", ms=5, label=lab)
    ax[0].set_title("Torque share of the rotor electromagnets\nat rated field current")
    ax[0].set_xlabel("rotor disc length (mm)  — field-coil height = length − 2")
    ax[0].set_ylabel("share of rated torque (%)")
    ax[0].set_ylim(0, 108)
    ax[1].set_title("Rated torque vs. motor mass\n(rated stator + rated field current)")
    ax[2].set_title("Boost torque vs. motor mass\n(rated stator + 2× field current)")
    for a in ax[1:]:
        a.set_xlabel("total motor mass (kg)")
        a.set_ylabel("torque (N·m)")
        a.set_ylim(bottom=0)
    base = [r for r in rows if r["PM_T"] == BASE["PM_T"] and r["L_ROTOR"] == BASE["L_ROTOR"]]
    if base:
        b = base[0]
        ax[1].annotate("Pass 2 design", (b["mass"]["total"], b["T_rated"]), xytext=(10, -18),
                       textcoords="offset points", fontsize=9, color=INK,
                       arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax[0].legend(loc="upper left", bbox_to_anchor=(0.0, 0.88), fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "rotor_em_sweep.png"), dpi=140)


if __name__ == "__main__":
    main()
