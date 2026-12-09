"""
Pass 4, step 1 -- "both sides switch" study on the Pass 3 geometry.

Question: if the rotor electromagnets (discs 2, 4) also switch polarity --
coordinated with the stator over an optical link -- does the motor make more
torque than with steady-DC rotor coils?

Stator drive in every case: 6-step switched DC (two phases conduct, 120 deg
blocks), commutated from rotor position, current vector held nearest the
q-axis.  DC-link current chosen for the same stator copper loss as the Pass 3
sine drive:  2 Idc^2 R = 3 Irms^2 R  ->  Idc = sqrt(1.5) Irms.
Rotor coils: +-I_f square wave has the same copper loss as steady I_f.

Cases (rated and boost field current):
  A  rotor steady DC, magnets on            (Pass 3 machine, 6-step drive)
  B  rotor flips every half electrical period, stator flips WITH it
     (coordinated over the optical link), magnets on
  U  rotor flips, stator NOT coordinated (plain 6-step), magnets on,
     flip timing swept
  C  as B but magnets off   (pure electromagnet, both sides switching)
  D  rotor steady DC, magnets off (pure electromagnet, rotor steady)

Solved on the mid radial slice over one electrical period (24 positions) and
scaled to the whole machine with the ratio full/mid measured on case A.

Run:  python 02_femm/dual_switch_study.py
(one FEMM job at a time -- see CLAUDE.md)
Writes 02_femm/results_dual_switch.json and dual_switch.png.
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
N_POS = 24
MID = 1
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]   # validated order
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def six_step(i_dc, angle):
    """Phase currents of the 6-step state whose current space vector lies
    nearest `angle` (rad).  Each state: one phase +Idc, one -Idc, one off."""
    best = None
    for a in range(3):
        for b in range(3):
            if a == b:
                continue
            cur = [0.0, 0.0, 0.0]
            cur[a], cur[b] = i_dc, -i_dc
            err = abs(cmath.phase(C.space_vector(cur) * cmath.exp(-1j * angle)))
            if best is None or err < best[0]:
                best = (err, cur)
    return best[1]


def main():
    t0 = time.time()
    with open(os.path.join(HERE, f"results_{P.DESIGN_TAG}.json")) as f:
        ref = json.load(f)
    d0 = math.radians(ref["no_load"]["delta0_deg"])
    sgn = ref["no_load"]["direction"]
    p = P.POLE_PAIRS
    period = 360.0 / p
    thetas = [period * k / N_POS for k in range(N_POS)]
    i_dc = math.sqrt(1.5) * P.I_RATED_RMS

    def delta(th):
        return d0 + sgn * p * math.radians(th)

    def flip(th, offset_deg=0.0):
        """Rotor polarity: reverses every half electrical period."""
        x = ((p * th + offset_deg) % 360.0) / 360.0
        return 1.0 if x < 0.5 else -1.0

    M.open_femm()
    mach = C.Machine()

    def sweep(rotor_sign, stator_follows, i_f, pm_on, only=(MID,)):
        tq = []
        for th in thetas:
            s = rotor_sign(th)
            cur = six_step(i_dc, delta(th) + sgn * math.pi / 2)
            if stator_follows:
                cur = [s * c for c in cur]
            tq.append(mach.run(th, cur, s * i_f, pm_on=pm_on, only=list(only))["torque"])
        return tq

    def steady(th):
        return 1.0

    # calibration: case A on all slices vs mid slice only
    full_a = sweep(steady, False, P.I_FIELD_RATED, True, only=range(len(mach.slices)))
    mid_a = sweep(steady, False, P.I_FIELD_RATED, True)
    scale = (sum(full_a) / N_POS) / (sum(mid_a) / N_POS)
    print(f"case A full machine {sum(full_a) / N_POS:.2f} N*m, mid x{scale:.3f}", flush=True)

    cases = {}

    def record(key, label, tq_raw, i_f, rotor_switched, full=False):
        """tq_raw: mid-slice torques (scaled to the machine) or, if full, already whole-machine."""
        tq = list(tq_raw) if full else [scale * t for t in tq_raw]
        mean = sum(tq) / len(tq)
        cases[key] = dict(label=label, torque=tq, mean=mean, min=min(tq), max=max(tq),
                          ripple_pk_pk=(max(tq) - min(tq)) / abs(mean) if abs(mean) > 1e-3 else None,
                          i_field=i_f, rotor_switched=rotor_switched)
        print(f"{key:12s} {label:58s} mean {mean:6.2f} N*m  min {min(tq):6.2f}  max {max(tq):6.2f}",
              flush=True)

    for i_f, tag in ((P.I_FIELD_RATED, "rated"), (P.I_FIELD_BOOST, "boost")):
        record(f"A_{tag}", f"A: rotor steady DC, magnets ({tag} field)",
               full_a if tag == "rated" else sweep(steady, False, i_f, True,
                                                   only=range(len(mach.slices))),
               i_f, False, full=True)
        record(f"B_{tag}", f"B: both switch, coordinated, magnets ({tag} field)",
               sweep(flip, True, i_f, True), i_f, True)
        record(f"C_{tag}", f"C: both switch, coordinated, no magnets ({tag} field)",
               sweep(flip, True, i_f, False), i_f, True)
        record(f"D_{tag}", f"D: rotor steady DC, no magnets ({tag} field)",
               sweep(steady, False, i_f, False), i_f, False)
    for off in (0.0, 90.0, 180.0):
        record(f"U_off{int(off)}", f"U: rotor flips, stator not coordinated (offset {off:.0f} deg)",
               sweep(lambda th, o=off: flip(th, o), False, P.I_FIELD_RATED, True),
               P.I_FIELD_RATED, True)
    M.close_femm()
    mach.cleanup()

    a_r = cases["A_rated"]

    res = dict(stator_drive="6-step, equal copper loss to the Pass 3 sine drive",
               i_dc_A=i_dc, mid_to_full_scale=scale, rotor_positions_deg=thetas,
               sine_drive_reference=dict(mean=ref["rotation"]["mean"],
                                         ripple_pk_pk=ref["rotation"]["ripple_pk_pk"]),
               cases=cases, seconds=round(time.time() - t0))
    with open(os.path.join(HERE, "results_dual_switch.json"), "w") as f:
        json.dump(res, f, indent=1)
    print(f"\nsine drive (Pass 3): {ref['rotation']['mean']:.2f} N*m, ripple "
          f"{100 * ref['rotation']['ripple_pk_pk']:.1f} %;  6-step case A: {a_r['mean']:.2f} N*m, "
          f"ripple {100 * a_r['ripple_pk_pk']:.1f} %   ({time.time() - t0:.0f} s)")
    plot(res)


def plot(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                         "axes.titlesize": 11, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "legend.frameon": False})
    cs = res["cases"]
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.0), gridspec_kw=dict(width_ratios=[1.1, 1]))
    groups = [("A", "rotor steady DC\n+ magnets"), ("B", "both switch\n+ magnets"),
              ("C", "both switch\nno magnets"), ("D", "rotor steady DC\nno magnets")]
    x = range(len(groups))
    w = 0.38
    for j, (tag, col) in enumerate((("rated", SERIES[0]), ("boost", SERIES[1]))):
        vals = [cs[f"{g}_{tag}"]["mean"] for g, _ in groups]
        bars = ax[0].bar([i + (j - 0.5) * w for i in x], vals, width=w - 0.04, color=col,
                         label=f"{tag} field current")
        for b, v in zip(bars, vals):
            ax[0].text(b.get_x() + b.get_width() / 2, v + 0.25, f"{v:.1f}", ha="center",
                       fontsize=9, color=INK)
    ax[0].set_xticks(list(x))
    ax[0].set_xticklabels([g[1] for g in groups])
    ax[0].set_ylabel("mean torque (N·m)")
    ax[0].set_title("Mean torque, 6-step stator drive at rated current\n"
                    "(same stator and rotor copper loss in every case)")
    ax[0].legend(loc="upper right")
    ax[0].grid(axis="x", visible=False)
    p = P.POLE_PAIRS
    el = [t * p for t in res["rotor_positions_deg"]]
    for (key, name), c in zip((("A_rated", "A: rotor steady + magnets"),
                               ("B_rated", "B: both switch + magnets"),
                               ("C_rated", "C: both switch, no magnets"),
                               ("D_rated", "D: rotor steady, no magnets"),
                               ("U_off0", "U: rotor flips, stator not synced")), SERIES):
        ax[1].plot(el, cs[key]["torque"], color=c, lw=2, marker="o", ms=3, label=name)
    ax[1].axhline(0, color=INK2, lw=0.8)
    ax[1].set_xticks(range(0, 361, 60))
    ax[1].set_xlabel("rotor position (electrical degrees)")
    ax[1].set_ylabel("torque (N·m)")
    ax[1].set_title("Torque through one electrical cycle, rated field current")
    ax[1].legend(loc="lower left", fontsize=8.5, ncols=2)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "dual_switch.png"), dpi=140)


if __name__ == "__main__":
    main()
