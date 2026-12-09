"""
Sketch 1 rotor (turns with the shaft): inner rotor = shaft hub + Halbach ring
(item 4); outer rotor cage = wound poles (items 2/6), segmented outer magnets
(items 1/7), laminated back iron and an aluminium shell, joined to the shaft
by the end disc on side B.  Ball-rail rings at both stator ends.  Field
coils are in windings.py.

Run:  python 03_cad_renders/sketch1/rotor.py
"""
import math

from common import (E, L, Part, R, RAIL_EXTRA, R_IPT_FE, Z_END_DISC, Z_FOOT_A, Z_FOOT_B,
                    Z_IPT_RX_FE, Z_ROTOR_A, compound, export_parts, revolve, ring,
                    sector_at, torus)

POLE = 360.0 / R.N_POLES
GROOVE = 0.52 * R.BALL_D


def halbach():
    """Segments grouped by magnetisation direction: radially out (N), in (S),
    and the tangential / diagonal segments between them."""
    nseg = R.N_POLES * R.HALBACH_SEGMENTS
    w = 360.0 / nseg
    per_pair = 2 * R.HALBACH_SEGMENTS
    groups = {"pm_n": [], "pm_s": [], "halbach_t": []}
    for k in range(nseg):
        i = k % per_pair
        key = "pm_n" if i == 0 else "pm_s" if i == R.HALBACH_SEGMENTS else "halbach_t"
        groups[key].append(sector_at(R.R_HAL_I, R.R_HAL_O, w - 0.2, 0, L, k * w))
    return {k: compound(v) for k, v in groups.items() if v}


def poles():
    pole_w, shoe, _ = R.slot_angles_r()
    t = R.T_SHOE_R
    out = []
    for j in range(R.N_POLES):
        c = j * POLE
        s0 = sector_at(R.R_RE_I, R.R_RE_I + t, shoe, 0, L, c)
        body = sector_at(R.R_RE_I + t, R.R_RE_O - t, pole_w, 0, L, c)
        s1 = sector_at(R.R_RE_O - t, R.R_RE_O, shoe, 0, L, c)
        out.append(s0.fuse(body).fuse(s1).clean())
    return compound(out)


def outer_magnets():
    north, south = [], []
    arc = R.PM_ARC_RATIO * POLE
    n = R.PM_SEGMENTS
    rm = 0.5 * (R.R_PM_I + R.R_PM_O)
    gap = math.degrees(0.1 / rm)
    seg = (arc - (n - 1) * gap) / n
    for j in range(R.N_POLES):
        for s in range(n):
            c = j * POLE - arc / 2 + (s + 0.5) * seg + s * gap
            (north if j % 2 == 0 else south).append(sector_at(R.R_PM_I, R.R_PM_O, seg, 0, L, c))
    return compound(north), compound(south)


def hub():
    """Shaft hub: carries the Halbach ring, runs to the end disc; rail grooves at both feet."""
    z0, z1 = Z_ROTOR_A, Z_END_DISC[0]
    r_rail = R.R_HAL_O + RAIL_EXTRA
    prof = [(R.R_SHAFT, z0), (r_rail, z0), (r_rail, Z_FOOT_A[1]), (R.R_HAL_I, Z_FOOT_A[1]),
            (R.R_HAL_I, Z_FOOT_B[0]), (r_rail, Z_FOOT_B[0]), (r_rail, z1), (R.R_SHAFT, z1)]
    h = revolve(prof)
    for zr in (Z_FOOT_A, Z_FOOT_B):
        h = h.cut(torus(0.5 * (R.R_HAL_O + R.R_ST_I), GROOVE, 0.5 * (zr[0] + zr[1])))
    return h


def cage():
    """Aluminium shell + end disc (side B) + inner rail rings of the cage."""
    z0, z1 = Z_ROTOR_A, Z_END_DISC[1]
    shell = ring(R.R_BI_O, R.R_CAN_O, z0, Z_END_DISC[0])
    disc = ring(R.R_SHAFT, R.R_CAN_O, *Z_END_DISC)
    rails = []
    r_i = R.R_RE_I - RAIL_EXTRA
    for zr in ((z0, Z_FOOT_A[1] - 0.0), (Z_FOOT_B[0], Z_END_DISC[0])):
        rr = ring(r_i, R.R_BI_O, *zr)
        rails.append(rr.cut(torus(0.5 * (R.R_ST_O + R.R_RE_I), GROOVE,
                                  0.5 * (Z_FOOT_A[0] + Z_FOOT_A[1]) if zr[0] == z0
                                  else 0.5 * (Z_FOOT_B[0] + Z_FOOT_B[1]))))
    return shell.fuse(disc).clean(), compound(rails)


def build():
    parts = []
    for key, shape in halbach().items():
        parts.append(Part(f"halbach_{key}", shape, key, "rotor", "inner_rotor"))
    parts.append(Part("hub", hub(), "alu", "rotor", "inner_rotor"))
    parts.append(Part("rotor_poles", poles(), "core", "rotor", "rotor_cage"))
    n, s = outer_magnets()
    parts.append(Part("outer_magnets_north", n, "pm_n", "rotor", "rotor_cage"))
    parts.append(Part("outer_magnets_south", s, "pm_s", "rotor", "rotor_cage"))
    parts.append(Part("back_iron", ring(R.R_BI_I, R.R_BI_O, 0, L), "back_iron", "rotor", "rotor_cage"))
    shell, rails = cage()
    parts.append(Part("rotor_cage_shell", shell, "alu", "rotor", "end_disc"))
    parts.append(Part("rotor_cage_rails", rails, "rail", "rotor", "rotor_cage"))
    parts.append(Part("ipt_rx_ferrite", ring(R_IPT_FE[0], R_IPT_FE[1], *Z_IPT_RX_FE),
                      "ferrite", "rotor", "end_disc"))
    return parts


if __name__ == "__main__":
    export_parts("rotor", build())
