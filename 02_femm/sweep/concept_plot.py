"""Chart for the Pass 8 concept sweep: 02_femm/concept_sweep.json -> concept_sweep.png.
Left: N*m/kg of every concept / category machine (hollow = fails the 1.65 T limit);
right: specific power W/kg at each machine's own rated speed.  One hue per
family (concept vs. power category), fixed order."""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "concept_sweep.json")
PNG = os.path.join(HERE, "..", "concept_sweep.png")
ORDER = ["K0", "K1", "K2a", "K2b", "K2c", "K3", "K4a", "K4b", "K4c", "K4d", "K4e", "K4f", "K4g",
         "P1", "P2", "P3", "P2b", "P4", "P4b", "P4d", "P4e", "P5"]
COL = {"concept": "#257de0", "category": "#f47230"}


def main():
    res = json.load(open(SRC))
    rows = [(k, res[k]) for k in ORDER if k in res and "failed" not in res[k]]
    ink, ink2, grid = "#191919", "#666666", "#e6e6e6"
    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": ink2, "axes.labelcolor": ink2,
                         "xtick.color": ink2, "ytick.color": ink2, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.grid": True, "axes.grid.axis": "x",
                         "grid.color": grid, "axes.titlesize": 11, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "legend.frameon": False})
    fig, ax = plt.subplots(1, 2, figsize=(15, 8.5), sharey=True)
    ys = list(range(len(rows)))[::-1]
    for y, (k, r) in zip(ys, rows):
        fam = "concept" if r["family"] == "concept" else "category"
        c = COL[fam]
        ok = r["iron_ok"]
        for a, key in ((ax[0], "Nm_per_kg"), (ax[1], "W_per_kg")):
            a.barh(y, r[key], 0.7, color=c if ok else "white", edgecolor=c, linewidth=1.5, zorder=3)
            a.text(r[key], y, f" {r[key]:.2f}" if key == "Nm_per_kg" else f" {r[key]:.0f}",
                   va="center", fontsize=8.5, color=ink)
    labels = [f"{k}  {r['family'] if r['family'] != 'concept' else ''} {r['label']}".replace("  ", " ")
              for k, r in rows]
    ax[0].set_yticks(ys)
    ax[0].set_yticklabels(labels, fontsize=8.5)
    ax[0].set_title("Torque per kg (N*m/kg)")
    ax[1].set_title("Specific power at the machine's rated speed (W/kg)")
    ax[0].axvline(1.80, color=ink2, lw=0.8, ls="--")
    ax[0].text(1.82, ys[0] + 0.6, "A2-T master 1.80", fontsize=8, color=ink2)
    from matplotlib.patches import Patch
    ax[1].legend(handles=[Patch(color=COL["concept"], label="concept on A2-T (1500 rpm)"),
                          Patch(color=COL["category"], label="power category (own size / speed)"),
                          Patch(facecolor="white", edgecolor=ink2, label="fails 1.65 T")],
                 loc="upper right", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(PNG, dpi=150)
    print("wrote", PNG)


if __name__ == "__main__":
    main()
