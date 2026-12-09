"""
Rotor (turns with the drum) magnetic assembly of the axial Harman motor:
two wound-field rotor discs (sketch items 2, 4), the two end-cap back irons
with their thin magnet rings (items 11, 12), the drum-side protective railing
around each stator disc tip (items 13, 15, 17), and the IPT receiver ferrite.  Field coils are in windings.py, the drum in housing.py.

Run:  python 03_cad_renders/rotor.py
"""
import math

from cad_common import (P, Part, ROTOR_ANGLE_DEG, compound, core_solid, export_parts,
                        fuse, polar, revolve, ring, sector, thrust_pads, torus, web)

POLE_PITCH = 360.0 / P.N_POLES
POLE0 = ROTOR_ANGLE_DEG + 0.5 * POLE_PITCH          # angle of pole 0 centre
G, T, C = P.AIRGAP, P.RAIL_LIP_T, P.RAIL_AXIAL_CLEAR
GROOVE_R = 0.52 * P.BALL_D


def rotor_cores(z0, z1):
    solids = []
    for (ra, rb) in P.CORE_SECTIONS:
        pole = core_solid(ra, rb, P.N_POLES, P.SLOT_W_R, z0, z1, P.WAIST_FRAC_R, P.T_SHOE_R)
        solids += polar(pole, P.N_POLES, start_deg=POLE0)
    return compound(solids)


def rotor_carrier(z0, z1):
    """Outer flange (bolts into the drum) + webs + inner rim ring whose narrowed
    tip rides in the axle railing (+ a mid ring between core sections, if any)."""
    zm = 0.5 * (z0 + z1)
    r_step = P.R_IRAIL_LIP_O + P.RAIL_RADIAL_CLEAR
    za, zb = z0 - G + T + C, z1 + G - T - C
    rim = revolve([(P.R_RRIM_O, z0), (r_step, z0), (r_step, za), (P.R_RRIM_I, za),
                   (P.R_RRIM_I, zb), (r_step, zb), (r_step, z1), (P.R_RRIM_O, z1)])
    if not P.TIP_BALLS:
        pass                                           # no tip balls: plain rim tip, runs clear
    elif P.THRUST_PADS:
        hw = GROOVE_R + P.BALL_AX_FLOAT                # flat track: balls guide radially only
        rim = rim.cut(ring(P.R_RRIM_I - 1.0, P.R_BALL_I + GROOVE_R, zm - hw, zm + hw))
    else:
        rim = rim.cut(torus(P.R_BALL_I, GROOVE_R, zm))
    r_coil_o = P.CORE_SECTIONS[-1][1] + P.COIL_W_R
    # thermal fix: aluminium flange ring (rotor_flange) -> only the potting skin stays G10
    flange = ring(r_coil_o, flange_r_i() if P.ROTOR_FLANGE_MAT == "alu" else P.R_DRUM_I, z0, z1)
    mids = [ring(b + P.COIL_W_R, c - P.COIL_W_R, z0, z1)
            for (_, b), (c, _) in zip(P.CORE_SECTIONS, P.CORE_SECTIONS[1:])]
    if not P.ROTOR_FIELD:
        # A2-S iron-pole rotor: no coils -- the potted G10 fills the whole space
        # between the poles (a solid disc with the poles cast in)
        filler = ring(P.R_RRIM_O, r_coil_o, z0, z1).cut(rotor_cores(z0, z1))
        return fuse([flange, rim, filler] + mids)
    rib = web(P.R_RRIM_O - 0.5, r_coil_o + 0.5, P.SLOT_WEB, z0, z1)
    return fuse([flange, rim] + mids + polar(rib, P.N_POLES, start_deg=ROTOR_ANGLE_DEG))


def flange_r_i():
    return P.CORE_SECTIONS[-1][1] + P.COIL_W_R + P.POTTING_GAP


def drum_rail(z0, z1):
    """U-channel railing in the drum around a stator disc tip (items 13, 15, 17)."""
    za, zb = z0 - G, z1 + G
    zm = 0.5 * (z0 + z1)
    rail = revolve([(P.R_DRUM_I, za), (P.R_ORAIL_LIP_I, za), (P.R_ORAIL_LIP_I, za + T),
                    (P.R_ORAIL_I, za + T), (P.R_ORAIL_I, zb - T), (P.R_ORAIL_LIP_I, zb - T),
                    (P.R_ORAIL_LIP_I, zb), (P.R_DRUM_I, zb)])
    if P.TIP_BALLS:
        rail = rail.cut(torus(P.R_BALL_O, GROOVE_R, zm))
    if not P.THRUST_PADS:
        return rail, None
    # thrust pads on both lip faces, over the stator rim tip (lip bore .. R_SRIM_O)
    lo, lo_cut = thrust_pads(P.R_ORAIL_LIP_I, P.R_SRIM_O, za + T, +1)
    hi, hi_cut = thrust_pads(P.R_ORAIL_LIP_I, P.R_SRIM_O, zb - T, -1, 180.0 / P.N_THRUST_PADS)
    return rail.cut(lo_cut).cut(hi_cut), compound([lo, hi])


def magnet_ring(z0, z1):
    """(north, south) compounds: two magnets per pole, one over each core loop."""
    north, south = [], []
    arc = P.PM_ARC_RATIO * POLE_PITCH
    n_seg = P.PM_SEGMENTS
    for (ra, rb) in P.CORE_SECTIONS:
        # n_seg circumferential pieces per pole with thin glue lines between them
        gap_deg = math.degrees(P.PM_SEGMENT_GAP / (0.5 * (ra + rb)))
        seg_arc = (arc - (n_seg - 1) * gap_deg) / n_seg
        for i in range(n_seg):
            off = -0.5 * arc + (i + 0.5) * seg_arc + i * gap_deg
            m = sector(ra, rb, seg_arc, z0, z1)
            north += polar(m, P.N_POLES, start_deg=POLE0 + off, indices=range(0, P.N_POLES, 2))
            south += polar(m, P.N_POLES, start_deg=POLE0 + off, indices=range(1, P.N_POLES, 2))
    return compound(north), compound(south)


def build():
    parts = []
    stack = {n: (z0, z1) for n, _, z0, z1 in P.stack()}
    for end in ("A", "B"):
        z0, z1 = stack[f"back_iron_{end}"]
        parts.append(Part(f"back_iron_{end}", ring(P.R_BACK_IRON_I, P.R_BACK_IRON_O, z0, z1),
                          "back_iron", "rotor", f"end_{end}"))
        north, south = magnet_ring(*stack[f"pm_{end}"])
        parts.append(Part(f"pm_{end}_north", north, "pm_n", "rotor", f"end_{end}"))
        parts.append(Part(f"pm_{end}_south", south, "pm_s", "rotor", f"end_{end}"))
    # Pass 8 concept: thin magnets bonded on both faces of every rotor EM disc
    for name, z0, z1 in P.layers("pm"):
        if name.startswith("pm_r"):
            north, south = magnet_ring(z0, z1)
            layer = "rotor_" + name[4:-1]
            parts.append(Part(f"{name}_north", north, "pm_n", "rotor", layer))
            parts.append(Part(f"{name}_south", south, "pm_s", "rotor", layer))
    for name, z0, z1 in P.layers("rotor"):
        parts.append(Part(f"{name}_cores", rotor_cores(z0, z1), "core", "rotor", name))
        parts.append(Part(f"{name}_carrier", rotor_carrier(z0, z1), "carrier_r", "rotor", name))
        if P.ROTOR_FLANGE_MAT == "alu":
            parts.append(Part(f"{name}_flange", ring(flange_r_i(), P.R_DRUM_I, z0, z1),
                              "alu", "rotor", name))
    for name, z0, z1 in P.layers("stator"):
        rail, pads = drum_rail(z0, z1)
        parts.append(Part(f"{name}_drum_rail", rail, "rail", "rotor", name))
        if pads is not None:
            parts.append(Part(f"{name}_thrust_pads", pads, "pad", "rotor", name))
    # IPT receiver ferrite on the outer face of end cap A
    if P.ROTOR_FIELD:
        parts.append(Part("ipt_rx_ferrite",
                          ring(P.R_IPT_FERRITE[0], P.R_IPT_FERRITE[1],
                               P.Z_DRUM_0 - P.IPT_FERRITE_T, P.Z_DRUM_0),
                          "ferrite", "rotor", "cap_A"))
    return parts


if __name__ == "__main__":
    export_parts("rotor", build())
