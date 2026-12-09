"""
Sketch 3E report: the two chosen single-layer designs (FEW and MANY
electromagnets, 02_femm/te_sweep.py stage maps) through the SRM drive
simulation of 02_femm/trf_drive.py, the ways to lower torque at the same rpm,
a mesh check, and the comparison with A2-S / H3 / A2-T / h1 / 3R.

Drive model (trf_drive.py, unchanged; its params module is pointed at
params_te so it reads this machine's NR and N_TURNS): asymmetric half-bridge
per drive unit at 48 V, soft chopping at I_ref, turn-on / turn-off angles and
I_ref optimised at every point, torque from the psi(theta, i) loop, copper +
iron (M-19 Bertotti from the flux waveform) + converter losses.

Drive units:
  MANY  every phase is split into G = NS/6 pairs of opposite electromagnets
        (balanced pull), each pair with its own half-bridge -> 3 G units.
        Lower torque at the same rpm: (a) all on, lower current; (b) switch
        pairs off (j of G on).
  FEW   one half-bridge per phase (G = 1), c = NS/3 coils per phase.
        Switching coils off would leave one-sided magnetic pull, so instead:
        (a) all on, lower current (angles re-tuned), (b) rewire the coils from
        parallel to series (s x the turns, relay per phase) and (c) pulse
        skipping (fire every 2nd / 3rd stroke: same losses per stroke, but the
        torque pulsates at stroke rate).  Axial rotor shift is impossible: each
        flap wraps its electromagnet with 0.5 mm gaps on all four sides.

Run after te_sweep.py maps:
    python 02_femm/te_report.py mesh   (finer-grid check -> te_mesh.json)
    python 02_femm/te_report.py
Writes 02_femm/results_te.json and te_report.png
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")             # one thread per worker process
import json
import math
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params_te as P  # noqa: E402
import te_sweep as S  # noqa: E402
import trf_drive as DR  # noqa: E402

DR.T = P                                           # drive model reads NR, N_TURNS from this machine
OUT = os.path.join(HERE, "results_te.json")
SPEEDS = [500, 1000, 1500, 2000, 2400, 3000, 3600, 4200, 4800]
LOAD = [(1500, 0.25), (1500, 0.5), (3000, 0.25), (3000, 0.5), (4200, 0.25)]


def unit_map(path, n, G):
    m = DR.Map(path, n)
    for a in ("psi", "W", "Tq"):
        setattr(m, a, getattr(m, a) / G)
    m.psi_ref /= G
    return m


def geo(G):
    mp = P.mass_estimate()
    return dict(m_ph=3, n_rings=3 * G, mass_iron_st=mp["stator_cores"], mass_iron_rot=mp["rotor_flaps"], rot_mat="m19")


def r_unit(G, k):
    return P.coil_resistance() / G * k * k


def choose_turns(path, G, ir):
    """Largest N (fewest amps) whose rated torque still fits the 48 V bus at 2400 rpm."""
    best = None
    for n in (4, 5, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 40):
        k = n / P.N_TURNS
        m = unit_map(path, n, G)
        lo = DR.best(m, 300, r_unit(G, k), geo(G), i_rms_max=ir / k)
        hi = DR.best(m, DR.SPEED_BASE, r_unit(G, k), geo(G), i_rms_max=ir / k)
        if lo and hi and hi["T"] >= 0.97 * lo["T"]:
            best = n
    return best or 4


def keep(b):
    return None if b is None else {k: b[k] for k in ("T", "eff", "eff_with_drive", "P_cu", "P_fe", "P_conv", "i_rms",
                                                     "i_pk", "ripple", "th_on", "th_off", "i_ref")}


def design(item):
    role, over, tag = item["role"], item["over"], item["map"]
    S.setp(over)
    path = os.path.join(S.MAPS, tag + ".npz")
    ip, ir = S.i_pk()
    G = P.NS // 6 if role == "many" else 1
    c = P.NS // 3
    n = choose_turns(path, G, ir)
    k = n / P.N_TURNS
    m = unit_map(path, n, G)
    R = r_unit(G, k)
    g = geo(G)
    i_rated = ir / k
    rated = DR.best(m, 1500, R, g, i_rms_max=i_rated)
    env = []
    for rpm in SPEEDS:
        e = DR.best(m, rpm, R, g, i_rms_max=2 * i_rated)
        cc = DR.best(m, rpm, R, g, i_rms_max=i_rated)
        env.append(dict(rpm=rpm, T_peak=e["T"] if e else 0.0, T_cont=cc["T"] if cc else 0.0))
    t_r = rated["T"]
    part = []
    for rpm, f in LOAD:
        row = dict(rpm=rpm, load=f, T=f * t_r, options={})
        row["options"]["all on, lower current"] = keep(DR.best(m, rpm, R, g, i_rms_max=2 * i_rated, t_req=f * t_r))
        if role == "many":
            for j in range(G - 1, 0, -1):
                row["options"][f"{j} of {G} pairs on"] = keep(
                    DR.best(m, rpm, R, g, i_rms_max=2 * i_rated, t_req=f * t_r, frac=j / G))
        else:
            for s in [d for d in range(2, c + 1) if c % d == 0]:
                ms = unit_map(path, n * s, G)
                b = keep(DR.best(ms, rpm, r_unit(G, k * s), g, i_rms_max=2 * i_rated / s, t_req=f * t_r))
                row["options"][f"rewired, {s}x turns"] = b
            for a in (2, 3):
                b = keep(DR.best(m, rpm, R, g, i_rms_max=2 * i_rated, t_req=f * t_r, frac=1 / a))
                if b:
                    b["ripple"] = None                   # pulsating: torque only on 1 of every a strokes
                row["options"][f"pulse skipping, 1 of {a} strokes"] = b
        part.append(row)
    mp = P.mass_estimate()
    return dict(role=role, over=over, map=tag, turns_per_coil=n, units_per_phase=G, coils_per_phase=c,
                half_bridges=3 * G, I_rated_rms=i_rated, rated=rated, envelope=env, part_load=part, mass=mp["total"],
                mass_parts=mp, Nm_per_kg=t_r / mp["total"], OD=P.OD, stack=P.STACK_LENGTH, f_1500_Hz=P.NR * 25.0,
                geometry={k: getattr(P, k) for k in ("NS", "NR", "LIP", "KS_SP", "KS_LEG", "KR", "R_COIL_I", "W_COIL",
                                                     "H_COIL", "H_EFF", "T_SPINE", "T_LEG", "T_ARM", "T_CYL", "T_LIP",
                                                     "R_ST_I", "R_IN", "R_TIP", "Z_ST", "Z_ARM", "R_CYL", "R_LIP",
                                                     "AIRGAP", "J_W", "OD", "STACK_LENGTH")})


MESH = os.path.join(HERE, "te_mesh.json")


def mesh_point(args):
    """Aligned or unaligned psi(i) on the finer grid (dense currents, as the sweep metric)."""
    over, which = args
    S.setp(over)
    ip, ir = S.i_pk()
    cur = [k / 8 * ip for k in range(1, 9)]
    lay = S.te3d.Layer(nth_ts=S.nth(P.NS, "finer"), **S.FINER)
    lay.tol = 4e-3
    off = 0 if which == "al" else int(round(lay.cpr / 2))
    ps, _ = S.te3d.psi_curve(lay, off, cur)
    return dict(NS=over["NS"], which=which, cur=cur, psi=ps, cells=int(np.prod(lay.shape)))


def mesh_run(workers=4):
    """Finer-grid ideal torque of the two designs vs the fine-grid stage C value -> te_mesh.json."""
    sw = json.load(open(S.OUT))
    jobs = [(r["over"], w) for r in sw["stageC"] for w in ("al", "un")]
    with Pool(workers) as pool:
        res = pool.map(mesh_point, jobs, chunksize=1)
    out = []
    for r in sw["stageC"]:
        S.setp(r["over"])
        a = next(x for x in res if x["NS"] == r["over"]["NS"] and x["which"] == "al")
        u = next(x for x in res if x["NS"] == r["over"]["NS"] and x["which"] == "un")
        k = 3 * P.NR / (2 * math.pi)
        t = k * (S.te3d.coenergy(a["cur"], a["psi"])[-1] - S.te3d.coenergy(u["cur"], u["psi"])[-1])
        out.append(dict(NS=r["over"]["NS"], NR=r["over"]["NR"], fine=dict(T_ideal=r["T_rated"], cells=r["cells"]),
                        finer=dict(T_ideal=t, cells=a["cells"])))
        print(f"mesh {r['over']['NS']}/{r['over']['NR']}: fine {r['T_rated']:.3f} N*m ({r['cells']} cells), "
              f"finer {t:.3f} N*m ({a['cells']} cells), {100 * (r['T_rated'] / t - 1):+.2f} %", flush=True)
    json.dump(out, open(MESH, "w"), indent=1, default=float)


def plot(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink2, grid = "#666666", "#e6e6e6"
    C = {"few": "#2370cd", "many": "#d9581b", "ref": "#9aa0a8"}
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": ink2, "axes.labelcolor": ink2, "xtick.color": ink2,
                         "ytick.color": ink2, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                         "grid.color": grid, "axes.titlesize": 11, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "legend.frameon": False})
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
    tr = out["trend"]
    ns = sorted({t["NS"] for t in tr})
    y = [max(t["Nm_per_kg"] for t in tr if t["NS"] == v) for v in ns]
    ax[0].plot(ns, y, color=ink2, lw=1.5, marker="o", label="sweep: ideal torque at J rated, best per NS")
    for d in out["designs"]:
        ax[0].scatter([d["geometry"]["NS"]], [d["Nm_per_kg"]], s=80, color=C[d["role"]], zorder=3,
                      label=f"{d['role'].upper()}: {d['geometry']['NS']}/{d['geometry']['NR']} (48 V drive sim)")
    ax[0].set_title("Best torque per kg vs electromagnets in the layer")
    ax[0].set_xlabel("electromagnets (NS)")
    ax[0].set_ylabel("rated N·m/kg")
    ax[0].set_ylim(0, None)
    ax[0].legend(loc="lower right")
    for d in out["designs"]:
        rpm = [e["rpm"] for e in d["envelope"]]
        ax[1].plot(rpm, [e["T_peak"] for e in d["envelope"]], color=C[d["role"]], lw=2,
                   label=f"{d['role'].upper()} peak")
        ax[1].plot(rpm, [e["T_cont"] for e in d["envelope"]], color=C[d["role"]], lw=2, ls="--",
                   label=f"{d['role'].upper()} continuous")
    ax[1].set_ylim(0, None)
    ax[1].set_title("Torque at 48 V")
    ax[1].set_xlabel("speed (rpm)")
    ax[1].set_ylabel("torque (N·m)")
    ax[1].legend()
    names = [f"3E-{d['role'].upper()}" for d in out["designs"]] + [k.upper() for k in out["reference"]]
    vals = [d["Nm_per_kg"] for d in out["designs"]] + [v["Nm_per_kg"] for v in out["reference"].values()]
    cols = [C[d["role"]] for d in out["designs"]] + [C["ref"]] * len(out["reference"])
    ax[2].barh(names[::-1], vals[::-1], color=cols[::-1])
    for kk, v in enumerate(vals[::-1]):
        ax[2].text(v + 0.03, kk, f"{v:.2f}", va="center", fontsize=9)
    ax[2].set_title("Rated torque per kg")
    ax[2].set_xlabel("N·m/kg")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "te_report.png"), dpi=140)


def main():
    sw = json.load(open(S.OUT))
    fine = {r["over"]["NS"]: r for r in sorted(sw["stageC"], key=lambda r: r["Nm_per_kg"])}
    items = []
    for mp in sw["maps"]:
        role = "few" if mp["over"]["NS"] in S.FEW else "many"
        items.append(dict(role=role, over=mp["over"], map=mp["map"]))
    with Pool(2) as pool:
        designs = pool.map(design, items)
    mesh = json.load(open(MESH)) if os.path.exists(MESH) else []     # from: te_report.py mesh
    designs.sort(key=lambda d: d["role"])
    trend = []
    for r in [r for k in ("stageQ0", "stageQ") for r in sw.get(k, []) if r.get("metric") == "dense8"]:
        trend.append(dict(NS=r["over"]["NS"], NR=r["over"]["NR"], LIP=r["over"]["LIP"], Nm_per_kg=r["Nm_per_kg"]))
    trf = json.load(open(os.path.join(HERE, "results_trf.json")))
    ref = dict(trf["reference"])
    ref["3r"] = dict(Nm_per_kg=trf["finalists"][0]["Nm_per_kg"], eff=trf["finalists"][0]["rated"]["eff"],
                     T=trf["finalists"][0]["rated"]["T"], mass=trf["finalists"][0]["mass"])
    out = dict(designs=designs, fine_best_per_NS={str(k): v for k, v in fine.items()}, trend=trend, reference=ref,
               mesh_check=mesh,
               notes="sketch 3E: one layer of separate C-core electromagnets with own coils, iron flaps wrapping them; "
                     "te3d (3D FV, FEMM-checked) + trf_drive; J 5 A/mm^2 rms, 48 V, OD <= 210, active length <= 100")
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    for d in designs:
        r, gm = d["rated"], d["geometry"]
        print(f"\n{d['role'].upper()}: {gm['NS']} electromagnets / {gm['NR']} flaps, lip {gm['LIP']}, "
              f"{d['turns_per_coil']} turns/coil (map), {d['half_bridges']} half-bridges")
        print(f"  rated 1500 rpm: {r['T']:.2f} N*m, {d['mass']:.2f} kg -> {d['Nm_per_kg']:.3f} N*m/kg, motor eff "
              f"{100 * r['eff']:.1f} % (with drive {100 * r['eff_with_drive']:.1f} %), ripple {100 * r['ripple']:.0f} %, "
              f"Cu {r['P_cu']:.0f} / iron {r['P_fe']:.0f} / drive {r['P_conv']:.0f} W, I_rms {r['i_rms']:.0f} A, "
              f"energy balance {100 * r['energy_err']:+.2f} %, OD {d['OD']:.0f} stack {d['stack']:.0f}, "
              f"f {d['f_1500_Hz']:.0f} Hz")
        print("  envelope peak/cont: " + "  ".join(f"{e['rpm']}:{e['T_peak']:.1f}/{e['T_cont']:.1f}"
                                                   for e in d["envelope"]))
        for row in d["part_load"]:
            print(f"  {row['rpm']} rpm {100 * row['load']:.0f} % ({row['T']:.1f} N*m): " + " | ".join(
                f"{k}: {100 * v['eff_with_drive']:.1f} %" if v else f"{k}: n/a" for k, v in row["options"].items()))
    for mc in out["mesh_check"]:
        print(f"mesh check {mc['NS']}/{mc['NR']}: fine {mc['fine']['T_ideal']:.3f} / finer {mc['finer']['T_ideal']:.3f} N*m "
              f"({100 * (mc['fine']['T_ideal'] / mc['finer']['T_ideal'] - 1):+.2f} %)")
    plot(out)


if __name__ == "__main__":
    if "mesh" in sys.argv[1:]:
        mesh_run()
    else:
        main()
