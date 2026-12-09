"""
Axisymmetric (r-z) FEMM model of one ring of the hybrid U-core motor
(sketch 3), from 01_specs/params_hybrid.py.

The cross-section is tiled on the grid of all region boundaries; every cell
gets the material of the region containing it, and edges between two cells of
the same coil are not drawn, so the coil is one block (its turns count once).
Magnets are uniform around the ring (= aligned position of a transverse-flux
machine); torque follows from the flux linkage with the factors K_W, K_LEAK
documented in params_hybrid.py.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params_hybrid as H  # noqa: E402
import femm  # noqa: E402

AIR_MARGIN = 15.0


def regions(pm_on=True):
    """[(r0, r1, z0, z1, kind, magdir)] in priority order (first match wins)."""
    pm = H.MAT_PM if pm_on else H.MAT_AIR
    zs, zr0, zr1 = H.Z_ST, H.Z_ROT_IN, H.Z_ROT_OUT
    return [
        (H.R_COIL_I, H.R_COIL_O, -H.H_COIL / 2, H.H_COIL / 2, "coil", 0),
        (H.R_ST_I, H.R_COIL_I, -zs, zs, "stator", 0),                       # inner leg
        (H.R_COIL_I, H.R_TIP, H.H_COIL / 2, zs, "stator", 0),               # top leg
        (H.R_COIL_I, H.R_TIP, -zs, -H.H_COIL / 2, "stator", 0),             # bottom leg
        (H.R_ARM_I, H.R_TIP, H.Z_PM_AX[0], H.Z_PM_AX[1], pm, 90),           # axial magnets
        (H.R_ARM_I, H.R_TIP, -H.Z_PM_AX[1], -H.Z_PM_AX[0], pm, 90),         #  (both +z)
        (H.R_PM_RAD[0], H.R_PM_RAD[1], 0.0, zs, pm, 0),                     # radial, upper +r
        (H.R_PM_RAD[0], H.R_PM_RAD[1], -zs, 0.0, pm, 180),                  # radial, lower -r
        (H.R_ARM_I, H.R_ROT_CYL[1], zr0, zr1, "rotor", 0),                  # top arm
        (H.R_ARM_I, H.R_ROT_CYL[1], -zr1, -zr0, "rotor", 0),                # bottom arm
        (H.R_ROT_CYL[0], H.R_ROT_CYL[1], -zr0, zr0, "rotor", 0),            # cylinder
    ]


def mesh_of(kind, r0, r1, z0, z1):
    if kind == "air":
        return 0.3 if min(r1 - r0, z1 - z0) <= 1.0 else 2.0
    return {"coil": 1.0, "stator": 0.8, "rotor": 0.8}.get(kind, 0.5)


def build(coil_current, pm_on=True):
    regs = regions(pm_on)
    r_max = H.R_ROT_CYL[1] + AIR_MARGIN
    z_max = H.Z_ROT_OUT + AIR_MARGIN
    rs = sorted({0.0, r_max} | {round(v, 6) for g in regs for v in (g[0], g[1])})
    zs = sorted({-z_max, z_max} | {round(v, 6) for g in regs for v in (g[2], g[3])})

    def cell(i, j):
        rc, zc = 0.5 * (rs[i] + rs[i + 1]), 0.5 * (zs[j] + zs[j + 1])
        for g in regs:
            if g[0] < rc < g[1] and g[2] < zc < g[3]:
                return g
        return None

    grid = [[cell(i, j) for j in range(len(zs) - 1)] for i in range(len(rs) - 1)]
    kind = lambda g: "air" if g is None else g[4]
    femm.newdocument(0)
    femm.mi_probdef(0, "millimeters", "axi", 1e-8, 0, 30)
    for m in (H.MAT_AIR, H.MAT_CORE, H.MAT_PM, H.MAT_COIL):
        femm.mi_getmaterial(m)
    femm.mi_addcircprop("C", coil_current, 1)
    segs = set()
    ni, nj = len(rs) - 1, len(zs) - 1
    for i in range(ni + 1):                     # vertical edges r = rs[i]
        for j in range(nj):
            a = grid[i - 1][j] if i > 0 else None
            b = grid[i][j] if i < ni else None
            if i in (0, ni) or not (kind(a) == kind(b) == "coil"):
                segs.add(((rs[i], zs[j]), (rs[i], zs[j + 1])))
    for j in range(nj + 1):                     # horizontal edges z = zs[j]
        for i in range(ni):
            a = grid[i][j - 1] if j > 0 else None
            b = grid[i][j] if j < nj else None
            if j in (0, nj) or not (kind(a) == kind(b) == "coil"):
                segs.add(((rs[i], zs[j]), (rs[i + 1], zs[j])))
    nodes = {p for s in segs for p in s}
    for p in nodes:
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
            g = grid[i][j]
            k = kind(g)
            if k == "coil":
                if coil_done:
                    continue
                coil_done = True
            rc, zc = 0.5 * (rs[i] + rs[i + 1]), 0.5 * (zs[j] + zs[j + 1])
            femm.mi_addblocklabel(rc, zc)
            femm.mi_selectlabel(rc, zc)
            if k == "coil":
                femm.mi_setblockprop(H.MAT_COIL, 0, 1.0, "C", 0, 0, H.N_TURNS)
            elif k in ("stator", "rotor"):
                femm.mi_setblockprop(H.MAT_CORE, 0, mesh_of(k, rs[i], rs[i + 1], zs[j], zs[j + 1]),
                                     "<None>", 0, 1 if k == "rotor" else 2, 0)
            elif k == "air":
                femm.mi_setblockprop(H.MAT_AIR, 0, mesh_of("air", rs[i], rs[i + 1], zs[j], zs[j + 1]),
                                     "<None>", 0, 0, 0)
            else:                                   # magnet (or air when pm_on=False)
                femm.mi_setblockprop(k, 0, 0.5, "<None>", g[5], 1, 0)
            femm.mi_clearselected()


def solve(coil_current, pm_on=True, path=None):
    build(coil_current, pm_on)
    path = path or os.path.join(HERE, "_work_hybrid.fem")
    femm.mi_saveas(path)
    femm.mi_analyze(1)
    femm.mi_loadsolution()


def flux_linkage():
    return femm.mo_getcircuitproperties("C")[2]


def b_peaks():
    """Peak |B| in stator legs and rotor shell (sampled on a grid)."""
    out = dict(stator=0.0, rotor=0.0)
    zs, zr0, zr1 = H.Z_ST, H.Z_ROT_IN, H.Z_ROT_OUT
    zones = [("stator", H.R_ST_I, H.R_COIL_I, -zs, zs), ("stator", H.R_COIL_I, H.R_TIP, H.H_COIL / 2, zs),
             ("rotor", H.R_ARM_I, H.R_ROT_CYL[1], zr0, zr1),
             ("rotor", H.R_ROT_CYL[0], H.R_ROT_CYL[1], -zr0, zr0)]
    for key, r0, r1, z0, z1 in zones:
        for a in range(1, 10):
            for b in range(1, 10):
                bx, bz = femm.mo_getb(r0 + (r1 - r0) * a / 10, z0 + (z1 - z0) * b / 10)
                out[key] = max(out[key], math.hypot(bx, bz))
    return out


def evaluate():
    """Torque, flux, inductance, saturation, losses and mass for the current params."""
    p = H.POLE_PAIRS
    i_pk = H.I_RATED_RMS * math.sqrt(2)
    solve(0.0, True)
    psi_pm = flux_linkage()                                   # N * phi_axisym
    b_nl = b_peaks()
    solve(i_pk, False)
    l_axi = flux_linkage() / i_pk
    # Peak flux density at peak current (2x rated).  In a transverse-flux
    # machine the phase current peaks when the magnet flux through the U-core
    # passes zero, so the worst case is checked at three points of the cycle:
    # magnets alone (aligned), peak current alone (unaligned) and the 45-deg
    # point (full magnets + 0.707 x peak current, conservative).
    solve(2 * i_pk, False)
    b_i = b_peaks()
    solve(2 * i_pk * math.sqrt(0.5), True)
    b_mix = b_peaks()
    b_pk = {k: max(b_nl[k], b_i[k], b_mix[k]) for k in b_nl}
    psi_eff = psi_pm * H.K_W * H.K_LEAK                       # per ring
    t_rated = H.N_RINGS * 0.5 * p * psi_eff * i_pk
    w_m = H.SPEED_RATED_RPM * 2 * math.pi / 60
    w_e = p * w_m
    e_pk = w_e * psi_eff
    l_eff = l_axi * H.K_W                                     # rough: U-core share of the ring
    pf = math.cos(math.atan(w_e * l_eff * i_pk / e_pk)) if e_pk > 0 else 0.0
    r = H.coil_resistance()
    p_cu = H.N_RINGS * H.I_RATED_RMS ** 2 * r
    m = H.mass_estimate()
    import iron_loss as IL                                    # noqa: E402
    f_e = w_e / (2 * math.pi)
    p_fe = (IL.p_sinusoidal(f_e, b_nl["stator"]) * m["stator_cores"]
            + IL.p_sinusoidal(f_e, 0.5 * b_nl["rotor"]) * m["rotor_shell"])
    p_out = t_rated * w_m
    return dict(torque_rated=t_rated, psi_pm=psi_pm, psi_eff=psi_eff, L_axi=l_axi,
                power_factor=pf, b_noload=b_nl, b_current_only=b_i, b_mixed=b_mix, b_peak=b_pk, f_e=f_e, P_cu=p_cu, P_fe=p_fe,
                efficiency=p_out / (p_out + p_cu + p_fe), mass=m,
                Nm_per_kg=t_rated / m["total"], back_emf_pk=e_pk)


def open_femm():
    femm.openfemm(1)


def close_femm():
    femm.closefemm()
