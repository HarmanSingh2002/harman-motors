"""
Save the FEMM models of one S-series design (s1 / s2 / s3) at rated load, rotor at theta = 0, one
file per radial slice: axial_<tag>_<slice>.fem (+ .ans), the same files axial_v1_check.py keeps for
A2-S.  Also writes the field picture bfield_<tag>.png and the fine-step torque plot torque_<tag>.png
(from results_<tag>.json -> ripple_fine; no extra solves).  All values are simulated (FEMM).

Run (one FEMM job at a time, see CLAUDE.md):
    MOTOR_DESIGN=s1 python 02_femm/save_s_models.py
"""
import json
import math
import os
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import femm_model as M  # noqa: E402
import axial_v1_check as AC  # noqa: E402

P = M.P
M.GAP_CONTOUR_STEP = 10.0


def main():
    t0 = time.time()
    tag = P.DESIGN_TAG
    if tag not in ("s1", "s2", "s3"):
        raise SystemExit(f"MOTOR_DESIGN must be s1, s2 or s3 (got {tag})")
    res = json.load(open(os.path.join(HERE, f"results_{tag}.json")))
    nl = res["no_load"]
    if AC.SIX:
        AC.SHIFT[0] = math.radians(nl["set2_shift_deg"])
    p, sgn, d0 = P.POLE_PAIRS, nl["direction"], math.radians(nl["delta0_deg"])
    i_pk = P.I_RATED_RMS * math.sqrt(2)
    cur = AC.drive(i_pk, d0 + sgn * math.pi / 2)          # theta = 0, q-axis current
    mach = AC.Machine()
    names = AC.SLICE_NAMES
    M.open_femm()
    r = mach.run(0.0, cur, 0.0, save_as=[f"axial_{tag}_{n}.fem" for n in names])
    grids = []
    for k, s in enumerate(mach.slices):                    # reload each saved solution for the picture
        s.build_and_solve(0.0, cur, 0.0, True, os.path.join(HERE, f"axial_{tag}_{names[k]}.fem"))
        grids.append(AC.b_grid(s, 380, 140))
    M.close_femm()
    mach.cleanup()
    print(f"{tag}: saved {', '.join(f'axial_{tag}_{n}.fem/.ans' for n in names)}; "
          f"torque at theta 0 = {r['torque']:.2f} N*m  [{time.time() - t0:.0f} s]")

    # field picture (same style as bfield_a2s.png)
    l_max = max(s.L for s in mach.slices)
    fig, ax = plt.subplots(len(grids), 1, figsize=(14, 2.0 + 2.9 * len(grids)), squeeze=False)
    ax = ax[:, 0]
    for k, (a, grid) in enumerate(zip(ax, grids)):
        s = mach.slices[k]
        im = a.imshow(grid, origin="lower", extent=[0, s.L, 0, P.L_STACK], cmap="Blues",
                      vmin=0, vmax=2.0, aspect="equal", interpolation="bilinear")
        a.set_xlim(0, l_max * 1.09)
        a.grid(False)
        a.set_title(f"{tag.upper()}: |B| at rated load (simulated), {names[k]} slice (unrolled at r = {s.r:.0f} mm)")
        a.set_ylabel("axial z (mm)")
        for name, kind, z0, z1 in P.stack():
            if kind in ("stator", "rotor", "back_iron"):
                a.text(s.L + l_max * 0.006, 0.5 * (z0 + z1), name.replace("_", " "), va="center", fontsize=8)
    ax[-1].set_xlabel("circumferential position (mm)")
    fig.tight_layout(rect=(0, 0, 0.93, 1))
    cb = fig.colorbar(im, cax=fig.add_axes((0.94, 0.25, 0.012, 0.5)))
    cb.set_label("|B| (T)")
    fig.savefig(os.path.join(HERE, f"bfield_{tag}.png"), dpi=130)
    plt.close(fig)

    # torque vs rotor position from the fine-step ripple check
    rf = res["ripple_fine"]
    fig, a = plt.subplots(figsize=(9, 4))
    a.plot(rf["theta_deg"], rf["torque"], color="#2a6fb0", lw=2, marker="o", ms=3)
    a.axhline(rf["mean"], color="#888", lw=1, ls="--", label=f"mean {rf['mean']:.2f} N·m")
    a.set_title(f"{tag.upper()} torque at rated current over one electrical cycle (simulated, FEMM)\n"
                f"ripple {100 * rf['ripple_pk_pk']:.1f} % peak-to-peak, {rf['step_deg']}° steps")
    a.set_xlabel("rotor position (mechanical degrees)")
    a.set_ylabel("torque (N·m)")
    lo, hi = min(rf["torque"]), max(rf["torque"])
    a.set_ylim(lo - 2 * (hi - lo), hi + 2 * (hi - lo))
    a.legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, f"torque_{tag}.png"), dpi=140)
    plt.close(fig)
    print(f"{tag}: wrote bfield_{tag}.png, torque_{tag}.png")


if __name__ == "__main__":
    main()
