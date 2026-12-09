"""
FEMM axisymmetric check of 02_femm/te3d.py: with full coverage (KS = KR = 1) a
sketch-3E electromagnet becomes axisymmetric and its coil becomes two opposite
ring currents (window side +N i, return side -N i, split around the joint when
LIP = 1).  te3d.Layer(full_cover=True) must give the same flux linkage.

Run:  python 02_femm/te_axi_check.py
(one FEMM job at a time -- see CLAUDE.md)
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params_te as P  # noqa: E402
import femm  # noqa: E402
import te3d  # noqa: E402

AIR = 8.0


def regions():
    P.update()
    h2 = P.H_COIL / 2
    out = []
    for s in (1, -1):
        z0, z1 = sorted((s * P.Z_CS, s * h2))
        out += [(P.R_COIL_I, P.R_COIL_O, z0, z1, "cp"), (P.R_RET0, P.R_ST_I, z0, z1, "cn")]
    out += [(P.R_ST_I, P.R_COIL_I, -h2, h2, "stator"),
            (P.R_IN, P.R_TIP, h2, P.Z_ST, "stator"), (P.R_IN, P.R_TIP, -P.Z_ST, -h2, "stator"),
            (P.R_ARM_I, P.R_CYL[1], P.Z_ARM[0], P.Z_ARM[1], "rotor"),
            (P.R_ARM_I, P.R_CYL[1], -P.Z_ARM[1], -P.Z_ARM[0], "rotor"),
            (P.R_CYL[0], P.R_CYL[1], -P.Z_ARM[0], P.Z_ARM[0], "rotor")]
    if P.LIP:
        out += [(P.R_LIP[0], P.R_LIP[1], P.Z_LIP_LO, P.Z_ARM[0], "rotor"),
                (P.R_LIP[0], P.R_LIP[1], -P.Z_ARM[0], -P.Z_LIP_LO, "rotor")]
    return out


def psi(i_coil):
    regs = regions()
    r_max, z_max = P.R_CYL[1] + AIR, P.Z_ARM[1] + AIR
    rs = sorted({0.0, r_max} | {round(v, 6) for g in regs for v in g[:2]})
    zs = sorted({-z_max, z_max} | {round(v, 6) for g in regs for v in g[2:4]})
    femm.newdocument(0)
    femm.mi_probdef(0, "millimeters", "axi", 1e-8, 0, 30)
    for m in ("Air", "M-19 14 mil", "Copper"):
        femm.mi_getmaterial(m)
    femm.mi_addcircprop("C", i_coil, 1)
    for r in rs:
        for z in zs:
            femm.mi_addnode(r, z)
    for i in range(len(rs)):
        for j in range(len(zs) - 1):
            femm.mi_addsegment(rs[i], zs[j], rs[i], zs[j + 1])
    for j in range(len(zs)):
        for i in range(len(rs) - 1):
            femm.mi_addsegment(rs[i], zs[j], rs[i + 1], zs[j])
    femm.mi_addboundprop("A0", 0, 0, 0, 0, 0, 0, 0, 0, 0)
    for j in range(len(zs) - 1):
        femm.mi_selectsegment(r_max, 0.5 * (zs[j] + zs[j + 1]))
    for i in range(len(rs) - 1):
        for z in (-z_max, z_max):
            femm.mi_selectsegment(0.5 * (rs[i] + rs[i + 1]), z)
    femm.mi_setsegmentprop("A0", 0, 1, 0, 0)
    femm.mi_clearselected()
    a_coil = P.W_COIL * P.H_EFF
    for i in range(len(rs) - 1):
        for j in range(len(zs) - 1):
            rc, zc = 0.5 * (rs[i] + rs[i + 1]), 0.5 * (zs[j] + zs[j + 1])
            k = next((g[4] for g in regs if g[0] < rc < g[1] and g[2] < zc < g[3]), "air")
            femm.mi_addblocklabel(rc, zc)
            femm.mi_selectlabel(rc, zc)
            area = (rs[i + 1] - rs[i]) * (zs[j + 1] - zs[j])
            if k in ("cp", "cn"):
                n = P.N_TURNS * area / a_coil * (1 if k == "cp" else -1)
                femm.mi_setblockprop("Copper", 0, 0.5, "C", 0, 0, n)
            elif k in ("stator", "rotor"):
                femm.mi_setblockprop("M-19 14 mil", 0, 0.5, "<None>", 0, 0, 0)
            else:
                small = min(rs[i + 1] - rs[i], zs[j + 1] - zs[j]) <= 1.0
                femm.mi_setblockprop("Air", 0, 0.2 if small else 1.5, "<None>", 0, 0, 0)
            femm.mi_clearselected()
    path = os.path.join(HERE, "_work_te.fem")
    femm.mi_saveas(path)
    femm.mi_analyze(1)
    femm.mi_loadsolution()
    return femm.mo_getcircuitproperties("C")[2]


def main():
    currents = [10.0, 40.0, 80.0]
    femm.openfemm(1)
    for lip in (0, 1):
        P.LIP = lip
        P.update()
        f = [psi(i) for i in currents]
        lay = te3d.Layer(full_cover=True)
        g = te3d.psi_curve(lay, 0, currents)[0]
        print(f"LIP {lip}: FEMM axi " + ", ".join(f"{v * 1e3:.2f}" for v in f) + " mWb-t | te3d full cover "
              + ", ".join(f"{v * 1e3:.2f}" for v in g) + " | dev "
              + ", ".join(f"{100 * (b / a - 1):+.1f}%" for a, b in zip(f, g)), flush=True)
    femm.closefemm()
    for ext in (".fem", ".ans"):
        p = os.path.join(HERE, "_work_te" + ext)
        if os.path.exists(p):
            os.remove(p)


if __name__ == "__main__":
    main()
