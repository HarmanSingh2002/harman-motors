"""
Sketch 3 end caps and bearings: the rotor can is closed by two aluminium end
caps that run on bearings on the fixed hollow shaft (the stator hangs from
the shaft, as in the drawing).

Run:  python 03_cad_renders/sketch3/housing.py
"""
from common import (BRG, H, Part, R_CAN, T_CAP, Z_BOT, Z_TOP, ball_ring, compound,
                    export_parts, ring)


def bearing(z0, z1):
    ri, ro = BRG["ID"] / 2, BRG["OD"] / 2
    races = compound([ring(ri, ri + 2.5, z0, z1), ring(ro - 2.5, ro, z0, z1)])
    return races, ball_ring(0.5 * (ri + ro), 0.4 * (ro - ri), 12, 0.5 * (z0 + z1))


def build():
    parts = []
    ro = BRG["OD"] / 2
    for tag, z0, z1, zb in (("A", Z_BOT - T_CAP, Z_BOT, (Z_BOT - BRG["W"], Z_BOT)),
                            ("B", Z_TOP, Z_TOP + T_CAP, (Z_TOP, Z_TOP + BRG["W"]))):
        cap = ring(ro, R_CAN[1], z0, z1).fuse(ring(ro, ro + 3.0, *zb)).clean()
        parts.append(Part(f"end_cap_{tag}", cap, "alu", "rotor", f"cap_{tag}"))
        races, balls = bearing(*zb)
        parts.append(Part(f"bearing_{tag}_races", races, "race", "rotor", f"cap_{tag}"))
        parts.append(Part(f"bearing_{tag}_balls", balls, "ball", "rotor", f"cap_{tag}"))
    return parts


if __name__ == "__main__":
    export_parts("housing", build())
