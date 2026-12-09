"""
Sketch 3R sweep (magnet-free transverse-flux switched-reluctance motor,
01_specs/params_trf.py), 3D ring model 02_femm/trf3d.py (validated against
FEMM axisymmetric by 02_femm/trf_axi.py).  numpy only (no FEMM) -> runs on
several processes in parallel.

Rated current: J_rated 5 A/mm^2 rms in the coil (as the A2 / H3 family); an
SRM phase conducts about 1/M_PH of the time, so the flat-top current is
I_pk = I_rms sqrt(M_PH).

  stage 1  cross-section screen, axisymmetric (full flap coverage = the aligned
           ring): aligned co-energy at I_pk per kg of machine, over
           R_COIL_I x W_COIL x H_COIL x iron scale x LIP_FRAC x rotor material
  stage 2  3D sectors for the best cross-sections x NR x (KS, KR):
           aligned / unaligned psi(i)  ->  ideal flat-top average torque
           T = M_PH NR (W'_a - W'_u)(I_pk) / 2 pi  per set, N*m/kg
  stage 3  full psi(theta, i) maps of the finalists (for 02_femm/trf_drive.py)

Run:  python 02_femm/trf_sweep.py [stage1|stage2|stage3] [--workers 6]
Writes 02_femm/trf_sweep.json (all stages) and trf_maps/<id>.npz
"""
import itertools
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params_trf as T  # noqa: E402
import trf3d  # noqa: E402

OUT = os.path.join(HERE, "trf_sweep.json")
MAPS = os.path.join(HERE, "trf_maps")
BASE = {k: getattr(T, k) for k in dir(T) if k.isupper()}
IRON_AX = ("T_LEG", "T_ARM")                     # axial iron: costs stack length
IRON_RAD = ("T_SPINE", "T_CYL", "T_LIP")          # radial iron
STACK_MAX = 100.0     # mm active stack: the H3 envelope (210 x 111 mm overall) -- without a length cap
                      # torque per kg just keeps rising with ring size (stage-1 finding)
NTH = 24
KSKR = [(10, 12), (12, 12), (12, 14)]            # cells of NTH under a U-core / a flap
NRS = (12, 18, 24, 36)


CAP_OFF = [False]


def setp(over):
    for k, v in BASE.items():
        setattr(T, k, v)
    for keys, name in ((IRON_AX, "iron_ax"), (IRON_RAD, "iron_rad")):
        for k in keys:
            setattr(T, k, BASE[k] * over.get(name, 1.0))
    for k, v in over.items():
        if not k.startswith("iron") and k != "cap":
            setattr(T, k, v)
    CAP_OFF[0] = over.get("cap") is False
    T.update()


def i_pk():
    i_rms = T.J_RATED * T.A_COIL * 1e-6 * T.FILL / T.N_TURNS
    return i_rms * math.sqrt(T.M_PH), i_rms


def ok():
    try:
        T.check()
    except AssertionError:
        return False
    return T.STACK_LENGTH <= STACK_MAX + 1e-9 or CAP_OFF[0]


def mass_kg():
    return T.mass_estimate()["total"]


# ---------------------------------------------------------------- stage 1
def s1_case(over):
    setp(over)
    if not ok():
        return None
    ip, ir = i_pk()
    cur = [0.5 * ip, ip, 1.5 * ip]
    ring = trf3d.Ring(full_cover=True)
    ps, bs = trf3d.psi_curve(ring, 0, cur)
    w = trf3d.coenergy(cur, ps)[1]
    m = mass_kg()
    return dict(over=over, OD=T.OD, stack=T.STACK_LENGTH, mass=m, I_pk=ip, psi=ps, W_aligned_full=w,
                metric=w / m, b_stator=bs[1]["stator"], b_rotor=bs[1]["rotor"])


def stage1(workers):
    grid = dict(R_COIL_I=(45.0, 55.0, 65.0, 75.0), W_COIL=(14.0, 18.0, 24.0, 30.0), H_COIL=(8.0, 12.0, 16.0, 20.0),
                iron_ax=(0.5, 0.625, 0.75, 1.0), iron_rad=(1.0, 1.5), LIP_FRAC=(0.0, 0.5, 1.0),
                ROTOR_MAT=("m19", "smc"))
    keys = list(grid)
    cases = [dict(zip(keys, v)) for v in itertools.product(*grid.values())]
    t0 = time.time()
    with Pool(workers) as pool:
        res = [r for r in pool.map(s1_case, cases) if r]
    res.sort(key=lambda r: -r["metric"])
    print(f"stage 1: {len(res)} valid of {len(cases)} cross-sections, {time.time() - t0:.0f} s")
    for r in res[:15]:
        print(f"  {r['over']}  W'a {r['W_aligned_full']:.2f} J  {r['mass']:.1f} kg  metric {r['metric']:.3f}  "
              f"B st {r['b_stator']:.2f} rot {r['b_rotor']:.2f}")
    return res


def shortlist(res, n=12):
    """Best n, but keep both rotor materials and every lip option represented."""
    out, seen = [], set()
    for r in res:
        k = (r["over"]["ROTOR_MAT"], r["over"]["LIP_FRAC"])
        if k not in seen:
            out.append(r)
            seen.add(k)
    for r in res:
        if len(out) >= n:
            break
        if r not in out:
            out.append(r)
    return [r["over"] for r in out[:n]]


# ---------------------------------------------------------------- stage 2
def s2_case(args):
    over, nr, (ns, nk) = args
    over = dict(over, NR=nr, KS=ns / NTH, KR=nk / NTH)
    setp(over)
    if not ok():
        return None
    ip, ir = i_pk()
    cur = [0.5 * ip, ip, 2.0 * ip]
    ring = trf3d.Ring(nth=NTH)
    pa, ba = trf3d.psi_curve(ring, 0, cur)
    pu, bu = trf3d.psi_curve(ring, NTH // 2, cur)
    wa, wu = trf3d.coenergy(cur, pa), trf3d.coenergy(cur, pu)
    dw = wa - wu
    t_rated = T.M_PH * T.NR * dw[1] / (2 * math.pi) * T.N_SETS
    t_peak = T.M_PH * T.NR * dw[2] / (2 * math.pi) * T.N_SETS
    m = mass_kg()
    p_cu = T.N_RINGS * ir ** 2 * T.coil_resistance()
    return dict(over=over, OD=T.OD, stack=T.STACK_LENGTH, mass=m, mass_parts=T.mass_estimate(), I_pk=ip,
                I_rms=ir, psi_a=pa, psi_u=pu, ratio=pa[1] / pu[1], dW=list(dw), T_rated=t_rated, T_peak=t_peak,
                Nm_per_kg=t_rated / m, P_cu=p_cu, b_aligned=ba[1], b_peak=ba[2], f_1500=T.NR * 25.0)


def stage2(short, workers):
    cases = [(o, nr, kk) for o in short for nr in NRS for kk in KSKR]
    t0 = time.time()
    with Pool(workers) as pool:
        res = []
        for k, r in enumerate(pool.imap_unordered(s2_case, cases)):
            if r:
                res.append(r)
                print(f"  [{k + 1}/{len(cases)}] NR {r['over']['NR']:2d} KS {r['over']['KS']:.2f} KR {r['over']['KR']:.2f} "
                      f"{r['over']['ROTOR_MAT']} lip {r['over']['LIP_FRAC']}: T {r['T_rated']:5.2f} N*m, "
                      f"{r['Nm_per_kg']:.3f} N*m/kg, ratio {r['ratio']:.2f}  ({time.time() - t0:.0f} s)", flush=True)
    res.sort(key=lambda r: -r["Nm_per_kg"])
    return res


# ---------------------------------------------------------------- stage 3
def s3_case(over):
    setp(over)
    ip, ir = i_pk()
    cur = [f * ip for f in (0.25, 0.5, 0.75, 1.0, 1.5, 2.0)]
    ring = trf3d.Ring(nth=NTH)
    offs = list(range(0, NTH // 2 + 1, 2))
    psi = np.zeros((len(offs), len(cur)))
    bst = np.zeros_like(psi)
    for a, off in enumerate(offs):
        ps, bs = trf3d.psi_curve(ring, off, cur)
        psi[a] = ps
        bst[a] = [b["stator"] for b in bs]
    tag = ("nr{NR}_ks{KS:.2f}_kr{KR:.2f}_{ROTOR_MAT}_lip{LIP_FRAC}_r{R_COIL_I:.0f}_w{W_COIL:.0f}_h{H_COIL:.0f}"
           "_ia{iron_ax}_ir{iron_rad}").format(**over)
    os.makedirs(MAPS, exist_ok=True)
    theta = np.radians(np.array(offs) * (360.0 / T.NR) / NTH)      # mech rad from aligned
    np.savez(os.path.join(MAPS, tag + ".npz"), theta=theta, i=np.array(cur), psi=psi, b_stator=bst)
    return dict(over=over, map=tag)


def main():
    stage = next((a for a in sys.argv[1:] if a.startswith("stage")), "stage1")
    workers = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 6
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    out["notes"] = dict(J_rated_A_mm2=T.J_RATED / 1e6, OD_max=T.OD_MAX, airgap=T.AIRGAP, nth=NTH,
                        model="trf3d (validated vs FEMM axisymmetric within 2 %)",
                        torque="ideal flat-top SRM average: M_PH * NR * (W'a - W'u)(I_pk) / 2 pi")
    if stage == "stage1":
        res = stage1(workers)
        out["stage1"] = res
        out["shortlist"] = shortlist(res)
    elif stage == "stage2":
        out["stage2"] = stage2(out["shortlist"], workers)
        best = out["stage2"][:10]
        print("\nbest 10 (ideal flat-top, rated J):")
        for r in best:
            o = r["over"]
            print(f"  NR {o['NR']} KS {o['KS']:.2f} KR {o['KR']:.2f} R {o['R_COIL_I']:.0f} W {o['W_COIL']:.0f} H {o['H_COIL']:.0f} "
                  f"iron {o['iron_ax']}/{o['iron_rad']} lip {o['LIP_FRAC']} {o['ROTOR_MAT']}: {r['T_rated']:.2f} N*m, {r['mass']:.2f} kg, "
                  f"{r['Nm_per_kg']:.3f} N*m/kg, peak {r['T_peak']:.1f}, OD {r['OD']:.0f}, stack {r['stack']:.0f}")
    elif stage == "stage2b":
        # direct 3D sweep (stage 1's aligned-only screen favoured flat, leaky coil windows: aligned /
        # unaligned flux ratio only ~1.2 in 3D): taller windows, narrower flaps; + uncapped tall rings
        base = dict(iron_ax=0.5, iron_rad=1.0, LIP_FRAC=1.0, ROTOR_MAT="m19")
        short = [dict(base, R_COIL_I=r, W_COIL=w, H_COIL=h) for r in (55.0, 70.0)
                 for (w, h) in ((8.0, 14.0), (14.0, 14.0), (20.0, 14.0), (14.0, 10.0))]
        tall = [dict(base, R_COIL_I=55.0, W_COIL=w, H_COIL=h, iron_ax=1.0, cap=False)
                for (w, h) in ((10.0, 24.0), (14.0, 30.0), (20.0, 40.0))]
        cases = [(o, nr, kk) for o in short for nr in (12, 24) for kk in ((8, 8), (8, 10), (10, 12))]
        cases += [(o, nr, kk) for o in tall for nr in (12, 24) for kk in ((8, 8), (10, 12))]
        t0 = time.time()
        with Pool(workers) as pool:
            res = [r for r in pool.imap_unordered(s2_case, cases) if r]
        res.sort(key=lambda r: -r["Nm_per_kg"])
        out["stage2b"] = res
        out["stage2"] = sorted(out.get("stage2", []) + [r for r in res if r["over"].get("cap") is not False],
                               key=lambda r: -r["Nm_per_kg"])
        print(f"stage 2b: {len(res)} cases, {time.time() - t0:.0f} s")
        for r in res[:12]:
            o = r["over"]
            print(f"  {'UNCAPPED ' if o.get('cap') is False else ''}NR {o['NR']} KS {o['KS']:.2f} KR {o['KR']:.2f} "
                  f"R {o['R_COIL_I']:.0f} W {o['W_COIL']:.0f} H {o['H_COIL']:.0f}: ratio {r['ratio']:.2f}, "
                  f"T {r['T_rated']:.2f} N*m, {r['mass']:.2f} kg, {r['Nm_per_kg']:.3f} N*m/kg, stack {r['stack']:.0f}")
    elif stage == "stage3x":
        # lower switching frequency: the best cross-section with 12 and 18 flaps per ring
        b0 = out["stage2"][0]["over"]
        extra = [dict(b0, NR=nr) for nr in (12, 18)]
        with Pool(2) as pool:
            out["stage3"] = out.get("stage3", []) + pool.map(s3_case, extra)
    elif stage == "stage3":
        fin = [r["over"] for r in out["stage2"][:5]]
        with Pool(min(workers, len(fin))) as pool:
            out["stage3"] = pool.map(s3_case, fin)
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=1, default=float)


if __name__ == "__main__":
    main()
