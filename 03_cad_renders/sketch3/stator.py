"""
Sketch 3 stator (fixed): segmented C-section U-cores (items 1, 2 cores), one
set per ring, each ring shifted 120 deg electrical for its phase, on a
carrier tube clamped to the fixed hollow shaft.  Coils are in windings.py.

Run:  python 03_cad_renders/sketch3/stator.py
"""
from common import (BRG, H, Part, Z_BOT, Z_RINGS, Z_TOP, compound, export_parts, polar,
                    revolve_arc, ring, rot)

POLE = 180.0 / H.POLE_PAIRS                 # pole pitch [deg]
CORE_ARC = 2 * H.K_W * POLE                 # each U-core spans 0.9 of a pole pitch


def ucore_profile(zc):
    """C-section opening outward around the coil, in (r, z)."""
    zs, hh = H.Z_ST, H.H_COIL / 2
    return [(H.R_ST_I, zc - zs), (H.R_TIP, zc - zs), (H.R_TIP, zc - hh), (H.R_COIL_I, zc - hh),
            (H.R_COIL_I, zc + hh), (H.R_TIP, zc + hh), (H.R_TIP, zc + zs), (H.R_ST_I, zc + zs)]


def ucores(k):
    one = revolve_arc(ucore_profile(Z_RINGS[k]), CORE_ARC)
    offset = k * (360.0 / H.POLE_PAIRS) / 3.0            # 120 deg electrical per phase
    return compound(polar(one, H.POLE_PAIRS, start_deg=offset))


def build():
    parts = [Part(f"ucores_ring{k + 1}", ucores(k), "core", "stator", "stator")
             for k in range(H.N_RINGS)]
    tube = ring(H.R_SHAFT, H.R_ST_I - 1.0, Z_BOT + 1.0, Z_TOP - 1.0)
    collars = [ring(H.R_ST_I - 1.0, H.R_ST_I, z - H.Z_ST, z + H.Z_ST) for z in Z_RINGS]
    carrier = tube
    for c in collars:
        carrier = carrier.fuse(c)
    parts.append(Part("stator_carrier", carrier.clean(), "carrier_s", "stator", "stator"))
    parts.append(Part("shaft", ring(H.R_SHAFT - 5.0, H.R_SHAFT, Z_BOT - BRG["W"] - 15.0,
                                    Z_TOP + BRG["W"] + 15.0), "stainless", "stator", "stator"))
    return parts


if __name__ == "__main__":
    export_parts("stator", build())
