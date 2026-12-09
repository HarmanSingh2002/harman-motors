"""
Sketch 1 frame and mechanical parts: end plates A (carries the stator) and
B (carries the wireless transmitter), outer shell, shaft, bearings,
protective ball rings (non-magnetic Si3N4) and the rotor rectifier board.

Run:  python 03_cad_renders/sketch1/housing.py
"""
from common import (Part, R, R_IPT_FE, Z_END_DISC, Z_FOOT_A, Z_FOOT_B, Z_IPT_TX_FE,
                    Z_PLATE_A, Z_PLATE_B, ball_ring, compound, export_parts, ring)


def bearing(z0, z1):
    ri, ro = R.BRG_ID / 2, R.BRG_OD / 2
    races = compound([ring(ri, ri + 2.0, z0, z1), ring(ro - 2.0, ro, z0, z1)])
    balls = ball_ring(0.5 * (ri + ro), 0.35 * (ro - ri), 11, 0.5 * (z0 + z1))
    return races, balls


def build():
    parts = []
    rh0, rh1 = R.R_HOUSING
    w = R.BRG_W
    # bearing A sits under plate A, bearing B above plate B; bosses carry them
    zba = (Z_PLATE_A[1] - w, Z_PLATE_A[1])
    zbb = (Z_PLATE_B[0], Z_PLATE_B[0] + w)
    boss_r = (R.BRG_OD / 2, R.BRG_OD / 2 + 3.0)
    plate_a = ring(boss_r[0], rh1, *Z_PLATE_A).fuse(ring(*boss_r, zba[0], Z_PLATE_A[0])).clean()
    plate_b = ring(boss_r[0], rh1, *Z_PLATE_B).fuse(ring(*boss_r, Z_PLATE_B[1], zbb[1])).clean()
    parts.append(Part("end_plate_A", plate_a, "alu_fixed", "stator", "plate_A"))
    parts.append(Part("end_plate_B", plate_b, "alu_fixed", "stator", "plate_B"))
    parts.append(Part("housing_shell", ring(rh0, rh1, Z_PLATE_A[1], Z_PLATE_B[0]),
                      "alu_fixed", "stator", "housing"))
    parts.append(Part("shaft", ring(0.0, R.R_SHAFT, zba[0] - 6.0, zbb[1] + 25.0),
                      "stainless", "rotor", "inner_rotor"))
    parts.append(Part("ipt_tx_ferrite", ring(R_IPT_FE[0], R_IPT_FE[1], *Z_IPT_TX_FE),
                      "ferrite", "stator", "plate_B"))
    for tag, zz in (("A", zba), ("B", zbb)):
        races, balls = bearing(*zz)
        parts.append(Part(f"bearing_{tag}_races", races, "race", "rotor", f"plate_{tag}"))
        parts.append(Part(f"bearing_{tag}_balls", balls, "ball", "rotor", f"plate_{tag}"))
    for tag, zr in (("A", Z_FOOT_A), ("B", Z_FOOT_B)):
        zm = 0.5 * (zr[0] + zr[1])
        parts.append(Part(f"rail_balls_inner_{tag}",
                          ball_ring(0.5 * (R.R_HAL_O + R.R_ST_I), R.BALL_D, 36, zm),
                          "ball", "rotor", "stator"))
        parts.append(Part(f"rail_balls_outer_{tag}",
                          ball_ring(0.5 * (R.R_ST_O + R.R_RE_I), R.BALL_D, 60, zm),
                          "ball", "rotor", "stator"))
    parts.append(Part("rectifier_pcb", ring(R_IPT_FE[1] + 2.0, R_IPT_FE[1] + 14.0,
                                            Z_END_DISC[1], Z_END_DISC[1] + 1.6),
                      "pcb", "rotor", "end_disc"))
    return parts


if __name__ == "__main__":
    export_parts("housing", build())
