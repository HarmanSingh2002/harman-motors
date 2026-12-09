"""
FEMM axisymmetric (r-z) model of one sketch-3R ring with FULL coverage (the
U-cores and flaps closed into rings = the aligned position of a TF-SRM with
KS = KR = 1).  Used to validate 02_femm/trf3d.py (Ring(full_cover=True) must
give the same flux linkage) and as a quick aligned-flux check.  Region-tiling
builder as 02_femm/hybrid_model.py; M-19 or a user-defined SMC material.

Run:  python 02_femm/trf_axi.py
(one FEMM job at a time -- see CLAUDE.md)
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params_trf as T  # noqa: E402
import femm  # noqa: E402
import trf3d  # noqa: E402

AIR = 8.0


def regions():
    T.update()
    out = [(T.R_COIL_I, T.R_COIL_O, -T.H_COIL / 2, T.H_COIL / 2, "coil"),
           (T.R_ST_I, T.R_COIL_I, -T.Z_ST, T.Z_ST, "stator"),
           (T.R_COIL_I, T.R_TIP, T.H_COIL / 2, T.Z_ST, "stator"),
           (T.R_COIL_I, T.R_TIP, -T.Z_ST, -T.H_COIL / 2, "stator"),
           (T.R_ARM_I, T.R_CYL[1], T.Z_ARM[0], T.Z_ARM[1], "rotor"),
           (T.R_ARM_I, T.R_CYL[1], -T.Z_ARM[1], -T.Z_ARM[0], "rotor"),
           (T.R_CYL[0], T.R_CYL[1], -T.Z_ARM[0], T.Z_ARM[0], "rotor")]
    if T.LIP_FRAC > 0:
        out += [(T.R_LIP[0], T.R_LIP[1], T.Z_LIP_LO, T.Z_ARM[0], "rotor"),
                (T.R_LIP[0], T.R_LIP[1], -T.Z_ARM[0], -T.Z_LIP_LO, "rotor")]
    return out


def build(i_coil):
    regs = regions()
    r_max, z_max = T.R_CYL[1] + AIR, T.Z_ARM[1] + AIR
    rs = sorted({0.0, r_max} | {round(v, 6) for g in regs for v in g[:2]})
    zs = sorted({-z_max, z_max} | {round(v, 6) for g in regs for v in g[2:4]})

    def cell(i, j):
        rc, zc = 0.5 * (rs[i] + rs[i + 1]), 0.5 * (zs[j] + zs[j + 1])
        for g in regs:
            if g[0] < rc < g[1] and g[2] < zc < g[3]:
                return g[4]
        return "air"
    grid = [[cell(i, j) for j in range(len(zs) - 1)] for i in range(len(rs) - 1)]
    femm.newdocument(0)
    femm.mi_probdef(0, "millimeters", "axi", 1e-8, 0, 30)
    for m in ("Air", "M-19 14 mil", "Copper"):
        femm.mi_getmaterial(m)
    rot_mat = "M-19 14 mil"
    if T.ROTOR_MAT == "smc":
        femm.mi_addmaterial("SMC", 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0)
        for b, h in zip(trf3d.SMC_B[1:-1], trf3d.SMC_H[1:-1]):
            femm.mi_addbhpoint("SMC", float(b), float(h))
        rot_mat = "SMC"
    femm.mi_addcircprop("C", i_coil, 1)
    segs = set()
    ni, nj = len(rs) - 1, len(zs) - 1
    for i in range(ni + 1):
        for j in range(nj):
            a = grid[i - 1][j] if i > 0 else None
            b = grid[i][j] if i < ni else None
            if i in (0, ni) or not (a == b == "coil"):
                segs.add(((rs[i], zs[j]), (rs[i], zs[j + 1])))
    for j in range(nj + 1):
        for i in range(ni):
            a = grid[i][j - 1] if j > 0 else None
            b = grid[i][j] if j < nj else None
            if j in (0, nj) or not (a == b == "coil"):
                segs.add(((rs[i], zs[j]), (rs[i + 1], zs[j])))
    for p in {p for s in segs for p in s}:
        femm.mi_addnode(*p)
    for p, q in segs:
        femm.mi_addsegment(*p, *q)
    femm.mi_addboundprop("A0", 0, 0, 0, 0, 0, 0, 0, 0, 0)
    for p, q in segs:
        if (p[0] == q[0] == r_max) or (p[1] == q[1] and p[1] in (-z_max, z_max)):
            femm.mi_selectsegment(0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]))
    femm.mi_setsegmentprop("A0", 0, 1, 0, 0)
    femm.mi_clearselected()
    coil_done = False
    for i in range(ni):
        for j in range(nj):
            k = grid[i][j]
            if k == "coil":
                if coil_done:
                    continue
                coil_done = True
            rc, zc = 0.5 * (rs[i] + rs[i + 1]), 0.5 * (zs[j] + zs[j + 1])
            femm.mi_addblocklabel(rc, zc)
            femm.mi_selectlabel(rc, zc)
            if k == "coil":
                femm.mi_setblockprop("Copper", 0, 1.0, "C", 0, 0, T.N_TURNS)
            elif k == "stator":
                femm.mi_setblockprop("M-19 14 mil", 0, 0.6, "<None>", 0, 2, 0)
            elif k == "rotor":
                femm.mi_setblockprop(rot_mat, 0, 0.6, "<None>", 0, 1, 0)
            else:
                small = min(rs[i + 1] - rs[i], zs[j + 1] - zs[j]) <= 1.0
                femm.mi_setblockprop("Air", 0, 0.2 if small else 1.5, "<None>", 0, 0, 0)
            femm.mi_clearselected()


def psi(i_coil, path=None):
    build(i_coil)
    femm.mi_saveas((path or os.path.join(HERE, "_work_trf.fem")).replace("\\", "/"))
    femm.mi_analyze(1)
    femm.mi_loadsolution()
    return femm.mo_getcircuitproperties("C")[2]


def main():
    currents = [20.0, 60.0, 120.0]
    femm.openfemm(1)
    out = {}
    for lip in (0.0, 1.0):
        T.LIP_FRAC = lip
        f = [psi(i) for i in currents]
        ring = trf3d.Ring(full_cover=True)
        g = trf3d.psi_curve(ring, 0, currents)[0]
        out[lip] = (f, g)
        print(f"LIP_FRAC {lip}: FEMM axi " + ", ".join(f"{v * 1e3:.2f}" for v in f) + " mWb-t | 3D model (full cover) "
              + ", ".join(f"{v * 1e3:.2f}" for v in g) + " | dev " + ", ".join(f"{100 * (b / a - 1):+.1f}%"
                                                                              for a, b in zip(f, g)), flush=True)
    femm.closefemm()
    for ext in (".fem", ".ans"):
        p = os.path.join(HERE, "_work_trf" + ext)
        if os.path.exists(p):
            os.remove(p)


if __name__ == "__main__":
    main()
