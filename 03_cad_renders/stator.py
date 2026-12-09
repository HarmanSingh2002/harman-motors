"""
Stator (fixed) assembly of the axial Harman motor: hollow axle, three
yokeless stator discs (sketch items 1, 3, 5; item 10 = lower half of disc 1),
the axle-side protective railing for the rotor disc tips (items 14, 16), and
the IPT transmitter ferrite.  Coils are in windings.py.

Run:  python 03_cad_renders/stator.py
"""
import math

import cadquery as cq

from cad_common import (P, Part, compound, core_solid, export_parts, fuse, polar,
                        revolve, ring, sector, thrust_pads, torus, val, web)

SLOT_PITCH = 360.0 / P.N_SLOTS
G, T, C = P.AIRGAP, P.RAIL_LIP_T, P.RAIL_AXIAL_CLEAR
GROOVE_R = 0.52 * P.BALL_D


def stator_cores(z0, z1):
    solids = []
    for (ra, rb) in P.CORE_SECTIONS:
        tooth = core_solid(ra, rb, P.N_SLOTS, P.SLOT_W_S, z0, z1, P.WAIST_FRAC_S, P.T_SHOE_S)
        solids += polar(tooth, P.N_SLOTS, start_deg=0.5 * SLOT_PITCH)
    return compound(solids)


def stator_carrier(z0, z1):
    """Hub + webs + rim ring (+ a mid ring between core sections, if any) whose
    narrowed rim tip rides in the drum railing."""
    zm = 0.5 * (z0 + z1)
    r_step = P.R_ORAIL_LIP_I - P.RAIL_RADIAL_CLEAR
    za, zb = z0 - G + T + C, z1 + G - T - C          # tip that sits between the lips
    rim = revolve([(P.R_SRIM_I, z0), (r_step, z0), (r_step, za), (P.R_SRIM_O, za),
                   (P.R_SRIM_O, zb), (r_step, zb), (r_step, z1), (P.R_SRIM_I, z1)])
    if not P.TIP_BALLS:
        pass                                           # no tip balls: plain rim tip, runs clear
    elif P.THRUST_PADS:
        # flat ball track: the balls guide radially only, the pads take the axial load
        hw = GROOVE_R + P.BALL_AX_FLOAT
        rim = rim.cut(ring(P.R_BALL_O - GROOVE_R, P.R_SRIM_O + 1.0, zm - hw, zm + hw))
    else:
        rim = rim.cut(torus(P.R_BALL_O, GROOVE_R, zm))
    mids = [ring(b + P.COIL_W_S, c - P.COIL_W_S, z0, z1)
            for (_, b), (c, _) in zip(P.CORE_SECTIONS, P.CORE_SECTIONS[1:])]
    if P.STATOR_HUB_MAT == "alu":
        # aluminium hub spider (stator_hub) instead of the G10 hub: the carrier keeps
        # only the potting skin under the inner end turns, the webs and the rim
        r_hub = hub_r_o()
        hub = ring(r_hub, r_hub + P.POTTING_GAP, z0, z1)
        r_tip = P.R_SRIM_I + 0.5 if P.CARRIER_WEBS == "rim_hub" else P.R_SRIM_I - P.CARRIER_WEB_GAP
        rib = web(r_hub, r_tip, P.SLOT_WEB, z0, z1)
    else:
        hub = ring(P.R_AXLE_O, P.R_SHUB_O, z0, z1)
        r_tip = P.R_SRIM_I + 0.5 if P.CARRIER_WEBS == "rim_hub" else P.R_SRIM_I - P.CARRIER_WEB_GAP
        rib = web(P.R_SHUB_O - 0.5, r_tip, P.SLOT_WEB, z0, z1)
    return fuse([hub, rim] + mids + polar(rib, P.N_SLOTS))


def hub_r_o():
    return P.R_CORE_I - P.COIL_W_S - P.POTTING_GAP


def coolant_groove_z(z0, z1):
    """Centres of the coolant grooves in one stator hub."""
    return [zc for kind, zc, _ in P.coolant_layout(z0, z1) if kind == "coolant"]


def hub_orings(z0, z1):
    """O-rings in their hub-bore glands, drawn squeezed onto the axle: a
    rectangular section ORING_GLAND_D deep with the cord's cross-section area."""
    w = math.pi / 4 * P.ORING_CS ** 2 / P.ORING_GLAND_D
    return compound([ring(P.R_AXLE_O, P.R_AXLE_O + P.ORING_GLAND_D, zc - 0.5 * w, zc + 0.5 * w)
                     for kind, zc, _ in P.coolant_layout(z0, z1) if kind == "seal"])


def stator_hub(z0, z1):
    """Aluminium hub spider (thermal fix): boss on the axle, HUB_SPOKES spokes
    (HUB_SOLID_FRAC solid), ring under the potted inner end turns.  With
    HUB_COOLANT the boss bore carries water-glycol grooves fed through the axle."""
    r_hub = hub_r_o()
    r_boss, r_ring = P.R_AXLE_O + P.HUB_BOSS_T, r_hub - P.HUB_RING_T
    spoke = sector(r_boss - 0.3, r_ring + 0.3, P.HUB_SOLID_FRAC * 360.0 / P.HUB_SPOKES, z0, z1)
    hub = fuse([ring(P.R_AXLE_O, r_boss, z0, z1), ring(r_ring, r_hub, z0, z1)]
               + polar(spoke, P.HUB_SPOKES))
    if P.HUB_COOLANT:
        for kind, zc, w in P.coolant_layout(z0, z1):
            depth = P.COOLANT_GROOVE_D if kind == "coolant" else P.ORING_GLAND_D
            hub = hub.cut(ring(P.R_AXLE_O - 0.5, P.R_AXLE_O + depth, zc - 0.5 * w, zc + 0.5 * w))
    return hub


def axle_rail(z0, z1):
    """U-channel railing on the axle around a rotor disc tip (items 14, 16)."""
    za, zb = z0 - G, z1 + G
    zm = 0.5 * (z0 + z1)
    rail = revolve([(P.R_AXLE_O, za), (P.R_IRAIL_LIP_O, za), (P.R_IRAIL_LIP_O, za + T),
                    (P.R_IRAIL_O, za + T), (P.R_IRAIL_O, zb - T), (P.R_IRAIL_LIP_O, zb - T),
                    (P.R_IRAIL_LIP_O, zb), (P.R_AXLE_O, zb)])
    if P.TIP_BALLS:
        rail = rail.cut(torus(P.R_BALL_I, GROOVE_R, zm))
    if not P.THRUST_PADS:
        return rail, None
    # thrust pads on both lip faces, under the rotor rim tip (R_RRIM_I .. lip OD)
    lo, lo_cut = thrust_pads(P.R_RRIM_I, P.R_IRAIL_LIP_O, za + T, +1)
    hi, hi_cut = thrust_pads(P.R_RRIM_I, P.R_IRAIL_LIP_O, zb - T, -1, 180.0 / P.N_THRUST_PADS)
    return rail.cut(lo_cut).cut(hi_cut), compound([lo, hi])


def axle():
    shaft = ring(P.R_AXLE_BORE, P.R_AXLE_O, P.Z_AXLE_0, P.Z_AXLE_1)
    if P.HUB_COOLANT:
        # feed + return port per groove (coolant lines run in the bore with the leads)
        for _, z0, z1 in P.layers("stator"):
            for zc in coolant_groove_z(z0, z1):
                shaft = shaft.cut(val(cq.Workplane("YZ").center(0, zc).circle(P.COOLANT_PORT_D / 2)
                                      .extrude(P.R_AXLE_O + 1.0, both=True)))
    return shaft


def build():
    parts = []
    parts.append(Part("axle", axle(), "axle", "stator", "stator_3"))
    for name, z0, z1 in P.layers("stator"):
        parts.append(Part(f"{name}_cores", stator_cores(z0, z1), "core", "stator", name))
        parts.append(Part(f"{name}_carrier", stator_carrier(z0, z1), "carrier_s", "stator", name))
        if P.STATOR_HUB_MAT == "alu":
            parts.append(Part(f"{name}_hub", stator_hub(z0, z1), "alu_fixed", "stator", name))
        if P.HUB_COOLANT:
            parts.append(Part(f"{name}_hub_orings", hub_orings(z0, z1), "oring", "stator", name))
    for name, z0, z1 in P.layers("rotor"):
        rail, pads = axle_rail(z0, z1)
        parts.append(Part(f"{name}_axle_rail", rail, "rail", "stator", name))
        if pads is not None:
            parts.append(Part(f"{name}_thrust_pads", pads, "pad", "stator", name))
    # spacer sleeves between the main bearings and the outer stator hubs
    st = P.layers("stator")
    r_sp = P.BRG_ID / 2 + 3.0
    parts.append(Part("axle_spacer_A", ring(P.R_AXLE_O, r_sp, P.Z_BRG_A[1], st[0][1]),
                      "axle", "stator", "end_A"))
    parts.append(Part("axle_spacer_B", ring(P.R_AXLE_O, r_sp, st[-1][2], P.Z_BRG_B[0]),
                      "axle", "stator", "end_B"))
    if not P.ROTOR_FIELD:              # A2-S: no IPT link
        return parts
    # IPT transmitter ferrite on the fixed mount flange
    z_rx0 = P.Z_DRUM_0 - P.IPT_FERRITE_T - P.IPT_COIL_T
    z_tx1 = z_rx0 - P.IPT_GAP - P.IPT_COIL_T
    parts.append(Part("ipt_tx_ferrite",
                      ring(P.R_IPT_FERRITE[0], P.R_IPT_FERRITE[1], z_tx1 - P.IPT_FERRITE_T, z_tx1),
                      "ferrite", "stator", "mount"))
    return parts


if __name__ == "__main__":
    export_parts("stator", build())
