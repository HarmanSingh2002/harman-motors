"""Chart for the wing sweep: 02_femm/wing_sweep.json -> 02_femm/wing_sweep.png.
Two panels (no dual axis): N*m/kg and mN*m per W of copper heat, variants
grouped by design; hollow bars = fails a limit (torque / peak B / field W)."""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "wing_sweep.json")
PNG = os.path.join(HERE, "..", "wing_sweep.png")
VARIANTS = [("W0", "base"), ("W1", "more, thinner wings"), ("W2", "fewer, fatter wings"),
            ("W3", "copper weighted outward")]
COLORS = {"W0": "#257de0", "W1": "#f47230", "W2": "#00b894", "W3": "#f2a600"}   # fixed slot order
DESIGNS = [("a2t", "A2-T"), ("a2c", "A2-C"), ("a2f", "A2-F"), ("a3f", "A3-F"), ("r2", "R2 radial")]


def main():
    res = json.load(open(SRC))
    ink, ink2, grid = "#191919", "#666666", "#e6e6e6"
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": ink2, "axes.labelcolor": ink2,
                         "xtick.color": ink2, "ytick.color": ink2, "text.color": ink,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "axes.grid.axis": "y", "grid.color": grid,
                         "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
                         "legend.frameon": False})
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.6))
    w = 0.19
    for ax, key, title in ((axes[0], "Nm_per_kg", "Torque per kg (N*m/kg)"),
                           (axes[1], "mNm_per_W", "Torque per watt of copper heat (mN*m/W)")):
        for i, (v, vlab) in enumerate(VARIANTS):
            for j, (tag, _) in enumerate(DESIGNS):
                r = res.get(f"{tag}-{v}")
                if r is None:
                    continue
                x = j + (i - 1.5) * (w + 0.02)
                ok = r["pass_basic"]
                ax.bar(x, r[key], w, color=COLORS[v] if ok else "white", edgecolor=COLORS[v],
                       linewidth=1.6, label=vlab if j == 0 else None, zorder=3)
        for j, (tag, _) in enumerate(DESIGNS):     # label the best passing bar of each design
            cands = [(res[f"{tag}-{v}"][key], i) for i, (v, _) in enumerate(VARIANTS)
                     if f"{tag}-{v}" in res and res[f"{tag}-{v}"]["pass_basic"]]
            if cands:
                val, i = max(cands)
                ax.text(j + (i - 1.5) * (w + 0.02), val, f"{val:.2f}" if key == "Nm_per_kg" else f"{val:.0f}",
                        ha="center", va="bottom", fontsize=8.5, color=ink)
        ax.set_xticks(range(len(DESIGNS)))
        ax.set_xticklabels([d[1] for d in DESIGNS])
        ax.set_title(title)
    axes[0].legend(loc="upper right", fontsize=9)
    fig.suptitle("Air-core 'wing' findings applied to the 5 designs  (hollow = fails torque / 1.65 T / field-power limit)",
                 x=0.01, ha="left", fontsize=11, color=ink2)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(PNG, dpi=150)
    print("wrote", PNG)


if __name__ == "__main__":
    main()
