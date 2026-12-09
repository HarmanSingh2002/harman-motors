"""
Sketch 3E sweep: one layer of separate electromagnets, magnet-free
(01_specs/params_te.py), 3D model 02_femm/te3d.py (checked against FEMM by
02_femm/te_axi_check.py, within 1.3 %).  numpy only -> parallel processes.

Torque metric (as sketch 3R): ideal flat-top SRM average at the rated current
density J 5 A/mm^2 rms (I_pk = I_rms sqrt(3), each phase conducts 1/3 of the
time):  T = 3 NR (W'_aligned - W'_unaligned)(I_pk) / 2 pi,  ranked by N*m/kg.

  stageA   random feasible sections for every NS/NR (3-phase: NR = 2/3 or 4/3 NS)
           x LIP (4-sided wrap or 3-sided), medium grid
  stageB   local refinement around the best 3 of each NS (2 rounds)
  stageB3/B4  extra rounds (scale 0.06 / 0.04) on the few / many classes only
  stageP   parallel compass (pattern) search from the best of every few / many NS/NR
  stageQ0  re-score the best 2 of every NS/NR with the dense co-energy (8 currents)
  stageQ   pattern search again on the dense metric (combinations within 85 % of their class leader)
  stageC   fine grid on the best 3 of each NS (+ stress-torque cross-check)
  maps     psi(theta, i) of the two chosen designs (few / many electromagnets)
           on the fine grid -> te_maps/<tag>.npz (for 02_femm/te_report.py)

Arc fractions are multiples of 1/8 of the stator pitch (KS) and 1/12 or 1/6 of
the flap pitch (KR), so every arc is an even number of cells on both grids
(cores and flaps stay symmetric about their centres).

Run:  python 02_femm/te_sweep.py stageA [--workers 8]
Writes 02_femm/te_sweep.json
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")             # one thread per worker process (parallel sweep)
import json
import math
import random
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params_te as P  # noqa: E402
import te3d  # noqa: E402

OUT = os.path.join(HERE, "te_sweep.json")
MAPS = os.path.join(HERE, "te_maps")
BASE = {k: getattr(P, k) for k in dir(P) if k.isupper() and not callable(getattr(P, k))}
COMBOS = [(6, 4), (6, 8), (12, 8), (12, 16), (18, 12), (18, 24), (24, 16), (24, 32), (30, 20), (36, 24)]
SCREEN = dict(dr=1.5, dz=1.5)
FINE = dict(dr=1.0, dz=1.0)
FINER = dict(dr=0.75, dz=0.75)             # mesh check only
GRIDS = dict(screen=SCREEN, fine=FINE, finer=FINER)
FEW, MANY = (6, 12), (24, 30, 36)          # 18 is shown in the trend only
WINNERS = ((12, 8), (24, 16))              # few / many designs taken past stage Q (fine, maps, drive, CAD)


def nth(ns, grid):
    base = 32 if ns == 6 else 16
    return base * dict(screen=1, fine=2, finer=3)[grid]


def kr_step(ns, nr):
    return 1 / 12 if nr * 3 == 2 * ns else 1 / 6


def setp(over):
    for k, v in BASE.items():
        setattr(P, k, v)
    for k, v in over.items():
        if k == "t_ax":
            P.T_LEG = P.T_ARM = v
        elif k == "t_rad":
            P.T_CYL = P.T_LIP = v
        else:
            setattr(P, k, v)
    P.update()


def i_pk():
    i_rms = P.J_RATED * P.A_COIL * 1e-6 * P.FILL / P.N_TURNS
    return i_rms * math.sqrt(P.M_PH), i_rms


def evaluate(over, grid="screen", stress=False):
    setp(over)
    if P.fits():
        return None
    ip, ir = i_pk()
    # co-energy needs a dense current axis: the aligned psi(i) knee is sharp, and a 3-point
    # trapezoid (0, I/2, I) under-read W' by 9-16 % (checked against 16 points and the
    # Maxwell-stress torque, 2026-12-02); 8 points (I/8 steps) are within 0.6 %
    cur = [k / 8 * ip for k in range(1, 9)] + ([] if grid == "screen" else [1.5 * ip, 2.0 * ip])
    lay = te3d.Layer(nth_ts=nth(P.NS, grid), **GRIDS[grid])
    lay.tol = 1e-2 if grid == "screen" else 4e-3
    pa, ba = te3d.psi_curve(lay, 0, cur)
    mut = lay.psi(0) / lay.psi()
    pu, bu = te3d.psi_curve(lay, int(round(lay.cpr / 2)), cur)
    dw = te3d.coenergy(cur, pa) - te3d.coenergy(cur, pu)
    k = 3 * P.NR / (2 * math.pi)
    m = P.mass_estimate()
    out = dict(over=over, grid=grid, OD=P.OD, stack=P.STACK_LENGTH, mass=m["total"], mass_parts=m, I_pk=ip,
               I_rms=ir, psi_a=pa, psi_u=pu, ratio=pa[7] / pu[7], T_rated=k * dw[7], Nm_per_kg=k * dw[7] / m["total"],
               b_aligned=ba[7], metric="dense8", mutual=mut, f_1500=P.NR * 25.0, cells=int(np.prod(lay.shape)))
    if len(cur) > 8:
        out["T_peak"] = k * dw[-1]
    if stress:
        # co-energy vs Maxwell-stress torque at a quarter flap pitch, rated current
        q = int(round(lay.cpr / 4))
        w = []
        c8 = cur[:8]
        for off in (q - 1, q + 1):
            p, _ = te3d.psi_curve(lay, off, c8)
            w.append(te3d.coenergy(c8, p)[-1])
        te3d.psi_curve(lay, q, c8)                    # same continuation path, ends at I_pk
        out["torque_check"] = dict(coenergy=(w[1] - w[0]) / (2 * lay.dth), stress=lay.torque_stress())
    return out


def sane():
    """Sampling rules (not hard limits): standard SRM pole-arc rules -- pole arc at least
    0.9 x the stroke (tau_r / 3) and pole + flap arc within one flap pitch (no overlap
    when unaligned) -- and a balanced flux path: spine section 0.4..1.5 x the top
    pole face, plate and flap-arm sections at least 0.35 x the spine section."""
    b_s, b_r = P.KS_LEG * P.TAU_S, P.KR * P.TAU_R
    if b_s < 0.9 * P.TAU_R / 3 or b_s + b_r > 1.05 * P.TAU_R:
        return False
    r_sp = 0.5 * (P.R_ST_I + P.R_COIL_I)
    a_sp = P.KS_SP * P.TAU_S * r_sp * P.T_SPINE
    a_pole = b_s * 0.5 * (P.R_IN + P.R_TIP) * (P.R_TIP - P.R_IN)
    if not 0.4 <= a_sp / a_pole <= 1.5:
        return False
    a_plate = b_s * P.R_COIL_I * P.T_LEG
    a_arm = b_r * P.R_COIL_I * P.T_ARM
    return a_plate >= 0.35 * a_sp and a_arm >= 0.35 * a_sp


def sample(ns, nr, lip, rng):
    """Random feasible section (rejection sampling)."""
    krs = kr_step(ns, nr)
    for _ in range(4000):
        ks_sp = rng.choice([1, 2, 3, 4, 5]) / 8
        ks_leg = rng.choice([j for j in (2, 3, 4, 5, 6, 7) if j / 8 >= ks_sp]) / 8
        kr = rng.choice([j * krs for j in range(1, int(0.75 / krs) + 1) if 0.2 <= j * krs <= 0.67])
        over = dict(NS=ns, NR=nr, LIP=lip, KS_SP=ks_sp, KS_LEG=ks_leg, KR=round(kr, 6),
                    R_COIL_I=round(rng.uniform(45, 85), 1), W_COIL=round(rng.uniform(3, 22), 1),
                    H_COIL=round(rng.uniform(10, 60), 1), T_SPINE=round(rng.uniform(5, 22), 1),
                    t_ax=round(rng.uniform(3, 12), 1), t_rad=round(rng.uniform(3, 10), 1))
        setp(over)
        if not P.fits() and sane():
            return over
    return None


def perturb(over, rng, scale):
    ns, nr = over["NS"], over["NR"]
    krs = kr_step(ns, nr)
    for _ in range(2000):
        o = dict(over)
        for k, (lo, hi) in dict(R_COIL_I=(40, 95), W_COIL=(2, 30), H_COIL=(6, 80), T_SPINE=(3, 30),
                                t_ax=(2, 16), t_rad=(2, 14)).items():
            o[k] = round(float(np.clip(o[k] * math.exp(rng.gauss(0, scale)), lo, hi)), 1)
        if rng.random() < 0.3:
            o["KS_SP"] = min(7 / 8, max(1 / 8, o["KS_SP"] + rng.choice([-1, 1]) / 8))
        if rng.random() < 0.3:
            o["KS_LEG"] = min(7 / 8, max(o["KS_SP"], o["KS_LEG"] + rng.choice([-1, 1]) / 8))
        o["KS_LEG"] = max(o["KS_LEG"], o["KS_SP"])
        if rng.random() < 0.3:
            o["KR"] = round(min(0.75, max(krs, o["KR"] + rng.choice([-1, 1]) * krs)), 6)
        if rng.random() < 0.1:
            o["LIP"] = 1 - o["LIP"]
        setp(o)
        if not P.fits() and sane():
            return o
    return None


def run(cases, workers, grid="screen", stress=False, label=""):
    t0 = time.time()
    res = []
    args = [(c, grid, stress) for c in cases]
    with Pool(workers) as pool:
        for k, r in enumerate(pool.imap_unordered(_ev, args)):
            if r:
                res.append(r)
                o = r["over"]
                print(f"  {label}[{k + 1}/{len(cases)}] {o['NS']}/{o['NR']} lip{o['LIP']}: T {r['T_rated']:.2f} N*m "
                      f"{r['mass']:.2f} kg -> {r['Nm_per_kg']:.3f} N*m/kg, ratio {r['ratio']:.2f}, "
                      f"B {r['b_aligned']['stator']:.2f}  ({time.time() - t0:.0f} s)", flush=True)
    return res


CONT = ("R_COIL_I", "W_COIL", "H_COIL", "T_SPINE", "t_ax", "t_rad")


def neighbours(over, rel):
    """Pattern-search moves: each continuous size +/- rel (at least 0.2 mm, 0.1 mm grid),
    each arc fraction +/- one quantum; only feasible, sane sections."""
    krs = kr_step(over["NS"], over["NR"])
    moves = []
    for k in CONT:
        d = max(rel * over[k], 0.2)
        for sgn in (-1, 1):
            o = dict(over)
            o[k] = round(over[k] + sgn * d, 1)
            moves.append(o)
    for k, q in (("KS_SP", 1 / 8), ("KS_LEG", 1 / 8), ("KR", krs)):
        for sgn in (-1, 1):
            o = dict(over)
            o[k] = round(over[k] + sgn * q, 6)
            o["KS_LEG"] = max(o["KS_LEG"], o["KS_SP"])
            moves.append(o)
    for a, b, f in (("R_COIL_I", "t_rad", 1.0), ("R_COIL_I", "W_COIL", 1.0),    # slide along the OD limit
                    ("H_COIL", "t_ax", 0.25)):                               # and along the stack limit (stack = H + 4 t_ax + 2 gap)
        d = max(rel * over[b], 0.2)
        for sgn in (-1, 1):
            o = dict(over)
            o[a] = round(over[a] + sgn * d / f, 1)
            o[b] = round(over[b] - sgn * d, 1)
            moves.append(o)
    o = dict(over)                                            # widen spine and plates together
    o["KS_SP"], o["KS_LEG"] = round(over["KS_SP"] + 1 / 8, 6), round(over["KS_LEG"] + 1 / 8, 6)
    moves.append(o)
    ok = []
    for o in moves:
        if not (0 < o["KS_SP"] <= o["KS_LEG"] < 1 and 0.15 <= o["KR"] <= 0.75):
            continue
        setp(o)
        if not P.fits() and sane():
            ok.append(o)
    return ok


def _key(o):
    return tuple(sorted((k, round(float(v), 6)) for k, v in o.items()))


def pattern_search(starts, workers, rel0=0.08, rel_min=0.01, max_it=25):
    """Parallel compass search from several starts at once (one pool)."""
    cur = {i: dict(r) for i, r in enumerate(starts)}
    rel = {i: rel0 for i in cur}
    cache = {_key(r["over"]): r for r in starts}
    hist = []
    t0 = time.time()
    with Pool(workers) as pool:
        for it in range(max_it):
            active = [i for i in cur if rel[i] >= rel_min]
            if not active:
                break
            todo, owners = [], {}
            for i in active:
                for o in neighbours(cur[i]["over"], rel[i]):
                    kk = _key(o)
                    owners.setdefault(kk, []).append(i)
                    if kk not in cache and kk not in [_key(t) for t in todo]:
                        todo.append(o)
            for r in pool.imap_unordered(_ev, [(o, "screen", False) for o in todo]):
                if r:
                    cache[_key(r["over"])] = r
                    hist.append(r)
            for i in active:
                cands = [cache[_key(o)] for o in neighbours(cur[i]["over"], rel[i]) if _key(o) in cache]
                best = max(cands, key=lambda r: r["Nm_per_kg"], default=None)
                o = cur[i]["over"]
                if best and best["Nm_per_kg"] > cur[i]["Nm_per_kg"] * 1.002:
                    cur[i] = best
                else:
                    rel[i] /= 2
                print(f"  P it {it} {o['NS']}/{o['NR']}: {cur[i]['Nm_per_kg']:.4f} N*m/kg "
                      f"(step {rel[i]:.3f}, {len(todo)} new cases, {time.time() - t0:.0f} s)", flush=True)
    return hist, [cur[i] for i in cur]


def _ev(a):
    try:
        return evaluate(*a)
    except Exception as e:                                   # keep the sweep alive, report
        print("FAILED", a[0], repr(e), flush=True)
        return None


def best_per_ns(res, n):
    out = {}
    for r in sorted(res, key=lambda r: -r["Nm_per_kg"]):
        out.setdefault(r["over"]["NS"], [])
        if len(out[r["over"]["NS"]]) < n:
            out[r["over"]["NS"]].append(r)
    return out


def _map_offsets(over):
    setp(over)
    lay = te3d.Layer(nth_ts=nth(P.NS, "fine"), **FINE)
    half = int(round(lay.cpr / 2))
    return sorted(set(int(round(v)) for v in np.linspace(0, half, 9))), half, lay.dth


def map_point(args):
    """One rotor position of one map: psi and stator B at 16 currents (I/8 steps to 2 I_pk)."""
    over, tag, off = args
    setp(over)
    ip, ir = i_pk()
    cur = [k / 8 * ip for k in range(1, 17)]              # I/8 steps to 2 I_pk (co-energy accuracy)
    lay = te3d.Layer(nth_ts=nth(P.NS, "fine"), **FINE)
    ps, bs = te3d.psi_curve(lay, off, cur)
    print(f"  map {tag}: offset {off} done", flush=True)
    return tag, off, cur, ps, [b["stator"] for b in bs]


def map_cases(designs, workers):
    """psi(theta, i) maps, every (design, position) a separate job."""
    jobs, meta = [], {}
    for over, tag in designs:
        offs, half, dth = _map_offsets(over)
        meta[tag] = (over, offs, half, dth)
        jobs += [(over, tag, o) for o in offs]
    with Pool(workers) as pool:
        res = pool.map(map_point, jobs, chunksize=1)
    os.makedirs(MAPS, exist_ok=True)
    out = []
    for tag, (over, offs, half, dth) in meta.items():
        rows = {o: (cur, ps, bs) for t, o, cur, ps, bs in res if t == tag}
        cur = rows[offs[0]][0]
        psi = np.array([rows[o][1] for o in offs])
        bst = np.array([rows[o][2] for o in offs])
        np.savez(os.path.join(MAPS, tag + ".npz"), theta=np.array(offs) * dth, i=np.array(cur), psi=psi, b_stator=bst)
        out.append(dict(over=over, map=tag, offsets=offs, half=half))
    return out


def main():
    stage = next((a for a in sys.argv[1:] if not a.startswith("--") and not a.isdigit()), "stageA")
    workers = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 8
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    rng = random.Random({"stageA": 11, "stageB1": 12, "stageB2": 13, "stageB3": 14, "stageB4": 15}.get(stage, 0))
    pool_res = [r for k in ("stageA", "stageB1", "stageB2", "stageB3", "stageB4", "stageP", "stageQ0", "stageQ") for r in out.get(k, [])]
    dense = [r for r in pool_res if r.get("metric") == "dense8"]
    if stage == "stageA":
        cases = []
        for ns, nr in COMBOS:
            for lip in (0, 1):
                for _ in range(18):
                    o = sample(ns, nr, lip, rng)
                    if o:
                        cases.append(o)
        rng.shuffle(cases)                          # mix cheap and expensive (NS = 6) cases across workers
        print(f"stage A: {len(cases)} cases", flush=True)
        out["stageA"] = run(cases, workers, label="A")
    elif stage in ("stageB1", "stageB2", "stageB3", "stageB4"):
        if stage in ("stageB1", "stageB2"):
            seeds = [r for v in best_per_ns(pool_res, 3).values() for r in v]
        else:                                       # extra rounds: only the two target classes
            seeds = [r for ns, v in best_per_ns(pool_res, 4).items() if ns in FEW + MANY for r in v]
        scale = {"stageB1": 0.18, "stageB2": 0.09, "stageB3": 0.06, "stageB4": 0.04}[stage]
        cases = [c for s in seeds for c in (perturb(s["over"], rng, scale) for _ in range(10)) if c]
        print(f"{stage}: {len(cases)} cases from {len(seeds)} seeds", flush=True)
        out[stage] = run(cases, workers, label=stage[-2:])
    elif stage == "stageP":
        seen, starts = set(), []
        for r in sorted(pool_res, key=lambda r: -r["Nm_per_kg"]):
            key = (r["over"]["NS"], r["over"]["NR"])
            if r["over"]["NS"] in FEW + MANY and key not in seen:
                seen.add(key)
                starts.append(r)
        print(f"stageP: pattern search from {len(starts)} starts", flush=True)
        hist, ends = pattern_search(starts, workers)
        out["stageP"] = hist
        out["stageP_end"] = ends
    elif stage == "stageQ0":                        # re-score the best 2 of every combination, dense metric
        cnt, seeds = {}, []
        for r in sorted(pool_res, key=lambda r: -r["Nm_per_kg"]):
            key = (r["over"]["NS"], r["over"]["NR"])
            if cnt.get(key, 0) < 2:
                cnt[key] = cnt.get(key, 0) + 1
                seeds.append(r["over"])
        print(f"stageQ0: {len(seeds)} cases (dense metric)", flush=True)
        out["stageQ0"] = run(seeds, workers, label="Q0")
    elif stage == "stageQ":                         # pattern search again on the dense metric
        best = {}
        for r in dense:
            key = (r["over"]["NS"], r["over"]["NR"])
            if r["over"]["NS"] in FEW + MANY and r["Nm_per_kg"] > best.get(key, {"Nm_per_kg": 0})["Nm_per_kg"]:
                best[key] = r
        lead = {cls: max(r["Nm_per_kg"] for k, r in best.items() if k[0] in cls) for cls in (FEW, MANY)}
        starts = [r for k, r in best.items() if r["Nm_per_kg"] >= 0.85 * lead[FEW if k[0] in FEW else MANY]]
        print(f"stageQ: pattern search from {len(starts)} starts: "
              + ", ".join(f"{r['over']['NS']}/{r['over']['NR']} {r['Nm_per_kg']:.3f}" for r in starts), flush=True)
        hist, ends = pattern_search(starts, workers, rel0=0.06, rel_min=0.02)
        out["stageQ"] = hist
        out["stageQ_end"] = ends
    elif stage == "stageC":
        cnt, seeds = {}, []                         # the single best of each chosen winner (user, 2026-12-02)
        for r in sorted(dense, key=lambda r: -r["Nm_per_kg"]):
            key = (r["over"]["NS"], r["over"]["NR"])
            if key in WINNERS and cnt.get(key, 0) < 1:
                cnt[key] = 1
                seeds.append(r["over"])
        seeds.sort(key=lambda o: -o["NS"] if o["NS"] == 6 else 0)   # slow NS = 6 cases first
        print(f"stageC: {len(seeds)} cases on the fine grid", flush=True)
        out["stageC"] = run(seeds, workers, grid="fine", stress=True, label="C")
    elif stage == "maps":
        fine = sorted(out["stageC"], key=lambda r: -r["Nm_per_kg"])
        few = next(r for r in fine if r["over"]["NS"] in FEW)
        many = next(r for r in fine if r["over"]["NS"] in MANY)
        designs = [(r["over"], f"{lab}_{r['over']['NS']}_{r['over']['NR']}") for lab, r in (("few", few), ("many", many))]
        out["maps"] = map_cases(designs, workers)
    else:
        raise SystemExit(f"unknown stage {stage}")
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    allr = [r for k in ("stageA", "stageB1", "stageB2", "stageB3", "stageB4", "stageP", "stageQ0", "stageQ") for r in out.get(k, [])]
    if any(r.get("metric") == "dense8" for r in allr):
        allr = [r for r in allr if r.get("metric") == "dense8"]
    if allr:
        print(f"\nbest per NS/NR (screen grid, {allr[0].get('metric', '3-point')} co-energy):")
        seen = {}
        for r in sorted(allr, key=lambda r: -r["Nm_per_kg"]):
            key = (r["over"]["NS"], r["over"]["NR"])
            if key in seen:
                continue
            seen[key] = 1
            o = r["over"]
            print(f"  {o['NS']:2d}/{o['NR']:2d} lip{o['LIP']} KSsp {o['KS_SP']:.3f} KSleg {o['KS_LEG']:.3f} KR {o['KR']:.3f} "
                  f"R {o['R_COIL_I']} W {o['W_COIL']} H {o['H_COIL']} sp {o['T_SPINE']} ax {o['t_ax']} rad {o['t_rad']}: "
                  f"{r['T_rated']:.2f} N*m {r['mass']:.2f} kg {r['Nm_per_kg']:.3f} N*m/kg ratio {r['ratio']:.2f} "
                  f"OD {r['OD']:.0f} stack {r['stack']:.0f}")


if __name__ == "__main__":
    main()
