"""
Direct FEMM axial-pull check for S1 / S2 / S3 (replaces the H3-scaled estimate in
results_s_series.json).  The whole rotating group (end-cap back irons and magnets,
intermediate rotor discs with their face magnets) is shifted axially by +-0.1 mm
against the stator discs in the quasi-3D model (implemented as the stator discs moving by -dz,
the same relative displacement, so the stack extents and outer air box stay fixed) (3 radial slices of the full
circumference, axial_v1_check.Machine); the axial (y) Maxwell-stress force on the
rotor group is summed over the slices.  Central difference
  F(0.1 mm) = (F(+0.1) - F(-0.1)) / 2      (removes the mesh bias of the centred case)
at no load and at rated q-axis current, two rotor positions averaged.
Then: magnetic stiffness, required bearing preload (1.5 x k x 0.02 mm, as
structural_check.py) and 6006 L10 with preload + 100 N fan thrust + 150 N radial.

Run:  python 02_femm/s_series_axial_pull.py [s1 s2 s3]   (one FEMM at a time; 25-min cap)
"""
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()


def worker(tag):
    os.environ["MOTOR_DESIGN"] = tag
    sys.path.insert(0, HERE)
    import axial_v1_check as AV
    import femm
    M, P = AV.M, AV.P
    res = json.load(open(os.path.join(HERE, f"results_{tag}.json")))
    nl = res["no_load"]
    AV.SHIFT[0] = math.radians(nl["set2_shift_deg"])
    sgn, delta0 = nl["direction"], math.radians(nl["delta0_deg"])
    p = P.POLE_PAIRS
    base = P.stack()
    rot_kinds = ("back_iron", "pm", "rotor")

    def shifted(dz):
        out = []
        for name, kind, y0, y1 in base:
            # relative motion: the stator discs move by -dz (the stack extents stay fixed for the outer air box)
            sh = -dz if kind == "stator" else 0.0
            out.append([name, kind, y0 + sh, y1 + sh])
        for i, it in enumerate(out):                         # gaps fill between their neighbours
            if it[1] == "gap":
                it[2], it[3] = out[i - 1][3], out[i + 1][2]
        return [(n, k, round(y0, 6), round(y1, 6)) for n, k, y0, y1 in out]

    fy = {}
    M.open_femm()
    for dz in (+0.1, -0.1):
        P.stack = (lambda d: (lambda: shifted(d)))(dz)
        mach = AV.Machine()
        for lab, irms in (("no_load", 0.0), ("rated", P.I_RATED_RMS)):
            tot = 0.0
            ths = (0.6, 0.6 + 0.25 * 360.0 / p)
            for th in ths:
                acc = [0.0]

                def probe(k, s, used):
                    femm.mo_groupselectblock(M.GROUP_ROTOR)
                    acc[0] += femm.mo_blockintegral(19)
                    femm.mo_clearblock()
                cur = AV.drive(math.sqrt(2) * irms, delta0 + sgn * p * math.radians(th) + sgn * math.pi / 2)
                mach.run(th, cur, 0.0, probe=probe)
                tot += acc[0] / len(ths)
            fy[(dz, lab)] = tot
        mach.cleanup()
    M.close_femm()
    out = {}
    for lab in ("no_load", "rated"):
        f = 0.5 * (fy[(0.1, lab)] - fy[(-0.1, lab)])
        out[lab] = dict(F_at_0p1mm_N=f, F_plus=fy[(0.1, lab)], F_minus=fy[(-0.1, lab)], k_N_per_mm=abs(f) / 0.1)
    print(json.dumps(out))


def main():
    tags = [a for a in sys.argv[1:] if a.startswith("s")] or ["s1", "s2", "s3"]
    sys.path.insert(0, HERE)
    import structural_check as SC
    path = os.path.join(HERE, "results_s_series.json")
    S = json.load(open(path))
    for tag in tags:
        if time.time() - T0 > 25 * 60:
            print("25-min cap reached", flush=True)
            break
        t = time.time()
        r = subprocess.run([sys.executable, __file__, "--worker", tag], capture_output=True, text=True)
        line = [ln for ln in r.stdout.splitlines() if ln.startswith("{")]
        if not line:
            print(tag, "FAILED", r.stderr[-500:], flush=True)
            continue
        d = json.loads(line[-1])
        k = max(d["no_load"]["k_N_per_mm"], d["rated"]["k_N_per_mm"])
        brg = SC.BRG["6006"]
        preload = 1.5 * k * 0.02
        p_eq = SC.deep_groove_P(150.0, preload + 100.0, brg["C0"])
        old = S[tag]["axial"]
        S[tag]["axial"] = dict(method="direct FEMM, rotating group shifted +-0.1 mm, 3 radial slices, central difference",
                               no_load=d["no_load"], rated=d["rated"], k_housing_N_per_mm=k,
                               F_at_0p1mm_kN=k * 0.1 / 1e3, thrust_static_limit_kN=0.5 * brg["C0"] / 1e3,
                               ok_static=k * 0.1 < 0.5 * brg["C0"], required_preload_N=preload,
                               L10_h_1500rpm=SC.l10_hours(brg["C"], p_eq, 1500.0),
                               previous_h3_scaled=dict(k_N_per_mm=old.get("k_housing_N_per_mm"),
                                                       F_kN=old.get("F_at_0p1mm_kN")),
                               seconds=time.time() - t)
        a = S[tag]["axial"]
        print(f"{tag}: k {k:.0f} N/mm (no load {d['no_load']['k_N_per_mm']:.0f}, rated {d['rated']['k_N_per_mm']:.0f}) -> "
              f"{a['F_at_0p1mm_kN']:.2f} kN at 0.1 mm (H3-scaled estimate {old.get('F_at_0p1mm_kN', float('nan')):.2f} kN); "
              f"preload {preload:.0f} N, 6006 L10 {a['L10_h_1500rpm']:.0f} h ({a['seconds']:.0f} s)", flush=True)
        json.dump(S, open(path, "w"), indent=1, default=float)


if __name__ == "__main__":
    if "--worker" in sys.argv:
        worker(sys.argv[sys.argv.index("--worker") + 1])
    else:
        main()
