"""
Sketch 3 rotor (items 3, 4): one C-section steel shell per ring (top arm,
outer cylinder, bottom arm, open toward the shaft), magnets alternating N/S
every pole on both arms (axial gaps) and on the cylinder (radial gaps, upper
and lower halves of opposite polarity), an aluminium can tying the rings
together.

Run:  python 03_cad_renders/sketch3/rotor.py
"""
from common import (H, Part, R_CAN, Z_BOT, Z_RINGS, Z_TOP, compound, export_parts,
                    revolve_arc, ring, sector_z)

POLE = 180.0 / H.POLE_PAIRS
MAG_ARC = H.PM_ARC_RATIO * POLE


def shell(zc):
    zi, zo = H.Z_ROT_IN, H.Z_ROT_OUT
    r0, r1, r2 = H.R_ARM_I, H.R_ROT_CYL[0], H.R_ROT_CYL[1]
    prof = [(r0, zc + zi), (r1, zc + zi), (r1, zc - zi), (r0, zc - zi), (r0, zc - zo),
            (r2, zc - zo), (r2, zc + zo), (r0, zc + zo)]
    return revolve_arc(prof, 360.0)


def magnets(zc):
    """{'north': [...], 'south': [...]} for one ring (aligned polarity pattern)."""
    north, south = [], []
    for j in range(2 * H.POLE_PAIRS):
        c = j * POLE
        top = sector_z(H.R_ARM_I, H.R_TIP, MAG_ARC, zc + H.Z_PM_AX[0], zc + H.Z_PM_AX[1], c)
        bot = sector_z(H.R_ARM_I, H.R_TIP, MAG_ARC, zc - H.Z_PM_AX[1], zc - H.Z_PM_AX[0], c)
        up = sector_z(H.R_PM_RAD[0], H.R_PM_RAD[1], MAG_ARC, zc, zc + H.Z_ST, c)
        lo = sector_z(H.R_PM_RAD[0], H.R_PM_RAD[1], MAG_ARC, zc - H.Z_ST, zc, c)
        a, b = (north, south) if j % 2 == 0 else (south, north)
        a += [top, bot, up]
        b.append(lo)
    return north, south


def build():
    parts = []
    for k, zc in enumerate(Z_RINGS):
        parts.append(Part(f"rotor_shell_ring{k + 1}", shell(zc), "back_iron", "rotor", "rotor"))
        n, s = magnets(zc)
        parts.append(Part(f"magnets_N_ring{k + 1}", compound(n), "pm_n", "rotor", "rotor"))
        parts.append(Part(f"magnets_S_ring{k + 1}", compound(s), "pm_s", "rotor", "rotor"))
    parts.append(Part("rotor_can", ring(R_CAN[0], R_CAN[1], Z_BOT, Z_TOP), "alu", "rotor", "rotor"))
    return parts


if __name__ == "__main__":
    export_parts("rotor", build())
