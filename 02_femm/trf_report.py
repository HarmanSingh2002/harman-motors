"""
Sketch 3R report: drive simulation of the stage-3 finalists (02_femm/trf_drive.py
on the 3D maps), switching units off at part load, comparison with A2-S / A2-T /
H3 / h1.  Writes 02_femm/results_trf.json and trf_report.png.

Run after 02_femm/trf_sweep.py stage1..stage3:
    python 02_femm/trf_report.py [--workers 6]
"""
import json
import math
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import trf_sweep as SW  # noqa: E402
import trf_drive as DR  # noqa: E402

T = SW.T
OUT = os.path.join(HERE, "results_trf.json")
SPEEDS = [500, 1000, 1500, 2000, 2400, 3000, 3600, 4200, 4800]
LOAD = [(1500, 0.25), (1500, 0.5), (3000, 0.25), (3000, 0.5), (4200, 0.25)]
SEGMENTS = 4


def geo(n_rings):
    m = T.mass_estimate()
    per = 1.0 / T.N_RINGS
    return dict(m_ph=T.M_PH, n_rings=n_rings, mass_iron_st=m["stator_cores"] * per * n_rings,
                mass_iron_rot=m["rotor_flaps"] * per * n_rings, rot_mat=T.ROTOR_MAT)


def choose_turns(path, i_rms0):
    """Largest N (fewest amps) whose rated torque still fits the bus at SPEED_BASE."""
    best = None
    for n in (4, 5, 6, 8, 10, 12, 14, 16, 20):
        m = DR.Map(path, n)
        k = n / T.N_TURNS
        r = T.coil_resistance() * k * k
        g = geo(T.N_RINGS)
        lo = DR.best(m, 300, r, g, i_rms_max=i_rms0 / k)
        hi = DR.best(m, DR.SPEED_BASE, r, g, i_rms_max=i_rms0 / k)
        if lo and hi and hi["T"] >= 0.97 * lo["T"]:
            best = n
    return best or 4


def finalist(item):
    over, tag = item["over"], item["map"]
    SW.setp(over)
    path = os.path.join(SW.MAPS, tag + ".npz")
    ip, ir = SW.i_pk()
    n = choose_turns(path, ir)
    k = n / T.N_TURNS
    m = DR.Map(path, n)
    r_coil = T.coil_resistance() * k * k
    g = geo(T.N_RINGS)
    i_rated = ir / k
    rated = DR.best(m, 1500, r_coil, g, i_rms_max=i_rated)
    env = []
    for rpm in SPEEDS:
        e = DR.best(m, rpm, r_coil, g, i_rms_max=2 * i_rated)            # peak (2x rated current)
        c = DR.best(m, rpm, r_coil, g, i_rms_max=i_rated)                # continuous
        env.append(dict(rpm=rpm, T_peak=e["T"] if e else 0.0, T_cont=c["T"] if c else 0.0))
    mass = T.mass_estimate()["total"]
    # part load: all active vs switched-off subsets
    t_r = rated["T"]
    part = []
    r_seg = T.coil_resistance(SEGMENTS) * k * k
    for rpm, f in LOAD:
        row = dict(rpm=rpm, load=f, T=f * t_r, options={})
        opts = [("all rings, 1 coil each", r_coil, 1.0), (f"all rings, {SEGMENTS} segments on", r_seg, 1.0)]
        opts += [(f"{j} of {SEGMENTS} segments on", r_seg, j / SEGMENTS) for j in (3, 2, 1)]
        for lab, rr, a in opts:
            b = DR.best(m, rpm, rr, g, i_rms_max=2 * i_rated, t_req=f * t_r, frac=a)
            if b:
                row["options"][lab] = dict(eff=b["eff"], eff_with_drive=b["eff_with_drive"],
                                           loss=b["P_cu"] + b["P_fe"] + b["P_conv"], P_cu=b["P_cu"],
                                           P_fe=b["P_fe"], P_conv=b["P_conv"])
        part.append(row)
    return dict(over=over, map=tag, turns=n, I_rated_rms=i_rated, rated=rated, envelope=env, mass=mass,
                mass_parts=T.mass_estimate(), Nm_per_kg=t_r / mass, OD=T.OD, stack=T.STACK_LENGTH,
                f_1500_Hz=T.NR * 25.0, part_load=part)


def mesh_check(over):
    """Ideal flat-top torque of the best design on the sweep grid and on a finer grid."""
    import trf3d
    SW.setp(over)
    ip, ir = SW.i_pk()
    cur = [0.5 * ip, ip]
    out = {}
    for lab, kw, nth in (("sweep grid (24 cells/pitch, 1 mm)", dict(dr=1.0, dz=1.0), 24),
                         ("fine grid (36 cells/pitch, 0.75 mm)", dict(dr=0.75, dz=0.75), 36)):
        ks = round(over["KS"] * nth / 2) * 2 / nth
        kr = round(over["KR"] * nth / 2) * 2 / nth
        T.KS, T.KR = ks, kr
        ring = trf3d.Ring(nth=nth, **kw)
        pa, _ = trf3d.psi_curve(ring, 0, cur)
        pu, _ = trf3d.psi_curve(ring, nth // 2, cur)
        dw = trf3d.coenergy(cur, pa)[1] - trf3d.coenergy(cur, pu)[1]
        out[lab] = dict(KS=ks, KR=kr, cells=int(np.prod(ring.shape)),
                        T_ideal=T.M_PH * T.NR * dw / (2 * math.pi))
    return out


def main():
    workers = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 5
    sw = json.load(open(SW.OUT))
    with Pool(min(workers, len(sw["stage3"]))) as pool:
        fins = pool.map(finalist, sw["stage3"])
    fins.sort(key=lambda f: -f["Nm_per_kg"])
    ref = {}
    for t in ("a2s", "a2t", "h3"):
        fv = json.load(open(os.path.join(HERE, f"fv3d_{t}.json")))["summary"]
        e = json.load(open(os.path.join(HERE, f"results_{t}.json")))["electrical"]
        mass = json.load(open(os.path.join(HERE, "..", "03_cad_renders", "designs", t, "export",
                                           "assembly_report.json")))["mass_total_kg"]
        ref[t] = dict(T=fv["T_rated_3d_corrected"], mass=mass, Nm_per_kg=fv["T_rated_3d_corrected"] / mass,
                      eff=e["efficiency_total"])
    h1 = json.load(open(os.path.join(HERE, "results_h1.json")))
    ref["h1"] = dict(T=h1["torque_rated"], mass=h1["mass_kg"], Nm_per_kg=h1["Nm_per_kg"], eff=h1["efficiency"])
    mc = mesh_check(fins[0]["over"])
    print("mesh check: " + "; ".join(f"{k}: {v['T_ideal']:.2f} N*m (KS {v['KS']:.2f} KR {v['KR']:.2f}, {v['cells']} cells)"
                                     for k, v in mc.items()))
    out = dict(finalists=fins, reference=ref, mesh_check=mc,
               notes="TF-SRM, 3D ring model (trf3d) + drive simulation (trf_drive); rated = J 5 A/mm^2 rms at "
                     "1500 rpm, 48 V; envelope Ø210 x 100 mm active stack (H3 envelope)")
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    for f in fins:
        o, r = f["over"], f["rated"]
        print(f"NR {o['NR']} KS {o['KS']:.2f} KR {o['KR']:.2f} {o['ROTOR_MAT']} lip {o['LIP_FRAC']} R{o['R_COIL_I']:.0f} "
              f"W{o['W_COIL']:.0f} H{o['H_COIL']:.0f}: {f['turns']} turns, {r['T']:.2f} N*m at 1500 rpm, "
              f"{f['mass']:.2f} kg -> {f['Nm_per_kg']:.3f} N*m/kg, motor eff {100 * r['eff']:.1f} % (with drive "
              f"{100 * r['eff_with_drive']:.1f} %), ripple {100 * r['ripple']:.0f} %, losses Cu {r['P_cu']:.0f} / iron "
              f"{r['P_fe']:.0f} / drive {r['P_conv']:.0f} W, I_rms {r['i_rms']:.0f} A, energy balance "
              f"{100 * r['energy_err']:+.2f} %, table vs loop torque {100 * r['table_vs_loop']:+.1f} %, f {f['f_1500_Hz']:.0f} Hz")
        print("   envelope peak/cont: " + "  ".join(f"{e['rpm']}:{e['T_peak']:.1f}/{e['T_cont']:.1f}" for e in f["envelope"]))
    best = fins[0]
    print("\npart load (best):")
    for row in best["part_load"]:
        print(f"  {row['rpm']} rpm, {100 * row['load']:.0f} % ({row['T']:.1f} N*m): " + " | ".join(
            f"{k}: {100 * v['eff']:.1f} % ({100 * v['eff_with_drive']:.1f} % w/ drive)" for k, v in row["options"].items()))
    print("\nreference: " + ", ".join(f"{k} {v['Nm_per_kg']:.2f} N*m/kg ({100 * v['eff']:.1f} %)" for k, v in ref.items()))
    plot(out)


def plot(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink2, grid = "#666666", "#e6e6e6"
    C = ["#2370cd", "#9c1f6e", "#00a888", "#d9581b"]
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": ink2, "axes.labelcolor": ink2, "xtick.color": ink2,
                         "ytick.color": ink2, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                         "grid.color": grid, "axes.titlesize": 11, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "legend.frameon": False})
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
    sw = json.load(open(SW.OUT))
    for mat, col in (("m19", C[0]), ("smc", C[3])):
        pts = [(r["over"]["NR"], r["Nm_per_kg"]) for r in sw["stage2"] if r["over"]["ROTOR_MAT"] == mat]
        if pts:
            x, y = zip(*pts)
            ax[0].scatter(np.array(x) + (-0.6 if mat == "m19" else 0.6), y, s=22, color=col,
                          label="M-19 laminated flaps" if mat == "m19" else "SMC flaps")
    ax[0].set_title("3D sweep: torque per kg vs flaps per ring")
    ax[0].set_xlabel("rotor flaps per ring (NR)")
    ax[0].set_ylabel("rated torque per kg (N·m/kg)")
    ax[0].legend()
    b = out["finalists"][0]
    rpm = [e["rpm"] for e in b["envelope"]]
    ax[1].plot(rpm, [e["T_peak"] for e in b["envelope"]], color=C[0], lw=2, label="peak (2× rated current)")
    ax[1].plot(rpm, [e["T_cont"] for e in b["envelope"]], color=C[0], lw=2, ls="--", label="continuous")
    ax[1].set_ylim(0, None)
    ax[1].set_title("Best 3R design: torque at 48 V")
    ax[1].set_xlabel("speed (rpm)")
    ax[1].set_ylabel("torque (N·m)")
    ax[1].legend()
    names = ["3R best"] + [k.upper() for k in out["reference"]]
    vals = [b["Nm_per_kg"]] + [v["Nm_per_kg"] for v in out["reference"].values()]
    ax[2].barh(names[::-1], vals[::-1], color=([C[3]] + [C[0]] * (len(vals) - 1))[::-1])
    for k, v in enumerate(vals[::-1]):
        ax[2].text(v + 0.03, k, f"{v:.2f}", va="center", fontsize=9)
    ax[2].set_title("Rated torque per kg")
    ax[2].set_xlabel("N·m/kg")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "trf_report.png"), dpi=140)


if __name__ == "__main__":
    main()
