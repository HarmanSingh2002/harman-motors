"""
Shared pieces of the multi-topology FEMM sweep (02_femm/sweep/).

* mass: analytic active parts + structure = STRUCT_K x outer shell area.
  STRUCT_K is calibrated on the sketch-2 Pass 3 CAD (results_p3.json design,
  3.81 kg structure on 125,342 mm^2 of shell) so every topology carries the
  same structural allowance per unit of envelope.
* iron loss: AK Steel M-19 hysteresis + eddy + excess fit (02_femm/iron_loss.py)
  at the fundamental frequency and the sampled flux density; rotor-side iron
  and segmented-magnet (4 pieces per pole) losses are added with the ratio
  measured in the full Pass 3 / r1 loss runs (ROTOR_LOSS_RATIO).
* targets (user brief, 48 V, 1500 rpm): torque >= 14.2 N*m, iron < 1.65 T,
  rotor field power <= 100 W, and either
    A: electromagnet torque share >= 25 % at < 13 kg, or
    B: >= 1.4 N*m/kg with functional field control (boost and weakening).
"""
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FEMM_DIR = os.path.dirname(HERE)
sys.path.insert(0, FEMM_DIR)
import iron_loss as IL  # noqa: E402

STRUCT_K = 3.04e-5             # kg / mm^2 of outer shell area (Pass 3 calibration)
ROTOR_LOSS_RATIO = 0.55        # rotor iron + magnet loss / stator iron loss: full runs gave
                               # 0.42 (r1: 14.4 / 34.2 W) and 0.75 (p3: 14.8 / 19.8 W)
T_TARGET, B_LIMIT, FIELD_W_MAX = 14.2, 1.65, 100.0
SHARE_A, MASS_A = 0.25, 13.0
NMKG_B, FIELD_CTRL_MIN = 1.4, 0.10   # field control functional if it moves flux >= 10 % each way
SPEED = 1500.0
CSV_PATH = os.path.join(FEMM_DIR, "sweep_results.csv")
PNG_PATH = os.path.join(FEMM_DIR, "sweep_summary.png")
FIELDS = ["id", "sketch", "variant", "slots", "poles", "gap_mm", "magnet_mm", "rotor_em_path",
          "iron_layer", "torque_Nm", "torque_check_Nm", "torque_check_dev", "em_share",
          "field_boost_pct", "field_weaken_pct", "field_W", "b_peak_T", "mass_kg", "Nm_per_kg",
          "P_cu_W", "P_fe_W", "efficiency", "pass_basic", "pass_A", "pass_B", "notes"]


def shell_mass(r_out_mm, length_mm):
    return STRUCT_K * (2 * math.pi * r_out_mm ** 2 + 2 * math.pi * r_out_mm * length_mm)


def iron_loss_W(f_e, b_stator, stator_iron_kg):
    """Stator teeth loss from the M-19 fit, plus the rotor/magnet allowance."""
    p = IL.p_sinusoidal(f_e, b_stator) * stator_iron_kg
    return float(p * (1 + ROTOR_LOSS_RATIO))


def judge(row):
    basic = (row["torque_Nm"] >= T_TARGET - 0.05 and row["b_peak_T"] < B_LIMIT
             and row["field_W"] <= FIELD_W_MAX)
    ctrl = min(row["field_boost_pct"], row["field_weaken_pct"]) >= 100 * FIELD_CTRL_MIN
    row["pass_basic"] = bool(basic)
    row["pass_A"] = bool(basic and row["em_share"] >= SHARE_A and row["mass_kg"] < MASS_A)
    row["pass_B"] = bool(basic and row["Nm_per_kg"] >= NMKG_B and ctrl)
    return row


def log(row):
    new = not os.path.exists(CSV_PATH)
    with open(CSV_PATH, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
        if new:
            w.writeheader()
        w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()})


def read_rows():
    if not os.path.exists(CSV_PATH):
        return []
    with open(CSV_PATH) as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k in ("torque_Nm", "em_share", "Nm_per_kg", "mass_kg", "b_peak_T", "efficiency",
                  "field_boost_pct", "field_weaken_pct", "field_W"):
            r[k] = float(r[k])
        for k in ("pass_basic", "pass_A", "pass_B"):
            r[k] = r[k] == "True"
    return rows


def plot():
    """Pareto chart: torque per kg vs electromagnet torque share."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = read_rows()
    if not rows:
        return
    ink, ink2, grid = "#191919", "#666666", "#e6e6e6"
    colors = {"1 radial": "#257de0", "2 axial": "#f47230", "3 hybrid": "#00b894"}
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": ink2, "axes.labelcolor": ink2,
                         "xtick.color": ink2, "ytick.color": ink2, "text.color": ink,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": grid, "grid.linewidth": 0.8,
                         "axes.titlesize": 11, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "legend.frameon": False})
    fig, ax = plt.subplots(figsize=(11, 6.5))
    ax.axvline(100 * SHARE_A, color=ink2, lw=0.8, ls="--")
    ax.axhline(NMKG_B, color=ink2, lw=0.8, ls="--")
    ax.text(100 * SHARE_A + 0.6, 0.02, "target A: 25 % share (< 13 kg)", fontsize=8.5, color=ink2,
            rotation=90, va="bottom", transform=ax.get_xaxis_transform())
    for sk, c in colors.items():
        rs = [r for r in rows if r["sketch"] == sk]
        if not rs:
            continue
        ok = [r for r in rs if r["pass_basic"]]
        bad = [r for r in rs if not r["pass_basic"]]
        ax.scatter([100 * r["em_share"] for r in ok], [r["Nm_per_kg"] for r in ok], s=55, color=c,
                   edgecolor="white", linewidth=1.5, zorder=3, label=f"sketch {sk} (meets torque/B/field W)")
        ax.scatter([100 * r["em_share"] for r in bad], [r["Nm_per_kg"] for r in bad], s=45,
                   facecolor="none", edgecolor=c, linewidth=1.6, zorder=3, label=f"sketch {sk} (fails a limit)")
    # Pareto front over all rows that meet the basic limits
    ok = sorted([r for r in rows if r["pass_basic"]], key=lambda r: -r["em_share"])
    front, best = [], -1
    for r in ok:
        if r["Nm_per_kg"] > best:
            front.append(r)
            best = r["Nm_per_kg"]
    if front:
        ax.plot([100 * r["em_share"] for r in front], [r["Nm_per_kg"] for r in front], color=ink2,
                lw=1.2, zorder=2, label="Pareto front (passing designs)")
    rank_path = os.path.join(FEMM_DIR, "sweep_ranking.json")
    top = []
    if os.path.exists(rank_path):
        with open(rank_path) as f:
            top = [x["id"] for x in json.load(f)["ranking"][:3]]
    for r in rows:
        if r["id"] in top or r["Nm_per_kg"] >= 1.4 or r["em_share"] >= 0.24:
            lab = f"{r['id']} (#{top.index(r['id']) + 1})" if r["id"] in top else r["id"]
            ax.annotate(lab, (100 * r["em_share"], r["Nm_per_kg"]), xytext=(6, 4),
                        textcoords="offset points", fontsize=8.5, color=ink)
    ax.text(0.30, NMKG_B + 0.02, "target B: 1.4 N·m/kg (+ field control)", ha="left",
            transform=ax.get_yaxis_transform(), fontsize=8.5, color=ink2)
    ax.set_xlabel("rated torque share from the wireless rotor electromagnets (%)")
    ax.set_ylabel("torque per kg (N·m/kg), sized to 14.2 N·m where scalable")
    ax.set_title(f"Multi-topology sweep: {len(rows)} candidates (FEMM 2D, 48 V, 1500 rpm)")
    ax.set_xlim(left=-2)
    ax.set_ylim(bottom=0)
    ax.legend(loc="center right", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(PNG_PATH, dpi=140)
    plt.close(fig)
