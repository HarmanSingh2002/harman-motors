"""
Sketch 1 stator (fixed): yokeless radial teeth (items 3/5) on a carrier
cantilevered from end plate A, with carrier foot rings at both ends that
hold the protective ball-rail grooves.  Coils are in windings.py.

Run:  python 03_cad_renders/sketch1/stator.py
"""
from common import (E, F, L, Part, R, RAIL_EXTRA, Z_FOOT_A, Z_FOOT_B, compound,
                    export_parts, revolve, sector_at, torus)

PITCH = 360.0 / R.N_SLOTS
GROOVE = 0.52 * R.BALL_D


def teeth():
    tooth, shoe, _ = R.slot_angles_s()
    t = R.T_SHOE_S
    out = []
    for k in range(R.N_SLOTS):
        c = (k + 0.5) * PITCH
        s0 = sector_at(R.R_ST_I, R.R_ST_I + t, shoe, 0, L, c)
        body = sector_at(R.R_ST_I + t, R.R_ST_O - t, tooth, 0, L, c)
        s1 = sector_at(R.R_ST_O - t, R.R_ST_O, shoe, 0, L, c)
        out.append(s0.fuse(body).fuse(s1).clean())
    return compound(out)


def foot(z0, z1):
    """Carrier ring below/above the end turns; grooves for both ball rings."""
    r_i, r_o = R.R_ST_I - RAIL_EXTRA, R.R_ST_O + RAIL_EXTRA
    f = revolve([(r_i, z0), (r_o, z0), (r_o, z1), (r_i, z1)])
    zm = 0.5 * (z0 + z1)
    f = f.cut(torus(0.5 * (R.R_HAL_O + R.R_ST_I), GROOVE, zm))
    return f.cut(torus(0.5 * (R.R_ST_O + R.R_RE_I), GROOVE, zm))


def build():
    return [Part("stator_teeth", teeth(), "core", "stator", "stator"),
            Part("stator_foot_A", foot(*Z_FOOT_A), "carrier_s", "stator", "stator"),
            Part("stator_foot_B", foot(*Z_FOOT_B), "carrier_s", "stator", "stator")]


if __name__ == "__main__":
    export_parts("stator", build())
