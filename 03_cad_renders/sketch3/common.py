"""
Shared CAD helpers for the hybrid U-core motor (sketch 3).  Geometry from
01_specs/params_hybrid.py; primitives from ../cad_common.py.  Motor axis = Z;
ring k (phase k) is centred at z = k * (ring height + spacing).
"""
import json
import math
import os
import sys

import cadquery as cq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, ".."))
sys.path.append(os.path.join(HERE, "..", "..", "01_specs"))
import params_hybrid as H  # noqa: E402
from cad_common import (COLORS, METALLIC, Part, ball_ring, compound, polar,  # noqa: E402,F401
                        ring, rot, sector, val)

EXPORT_DIR = os.path.join(HERE, "export")
STL_DIR = os.path.join(EXPORT_DIR, "stl")
LAYERS = ["cap_A", "rotor", "stator", "cap_B"]
EXPLODE_CENTER = "stator"
PITCH_Z = H.RING_HEIGHT + H.RING_SPACING
Z_RINGS = [k * PITCH_Z for k in range(H.N_RINGS)]
Z_TOP = Z_RINGS[-1] + H.Z_ROT_OUT
Z_BOT = Z_RINGS[0] - H.Z_ROT_OUT
T_CAN = 1.5
R_CAN = (H.R_ROT_CYL[1], H.R_ROT_CYL[1] + T_CAN)
BRG = dict(ID=2 * H.R_SHAFT, OD=2 * H.R_SHAFT + 25.0, W=13.0)     # 6006-size
T_CAP = 4.0
COLORS.update({"stainless": (0.70, 0.72, 0.75)})
DENS = {"core": 7650, "back_iron": 7650, "race": 7650, "stainless": 7900, "pm_n": 7500, "pm_s": 7500,
        "ball": 3200, "alu": 2700, "alu_fixed": 2700, "carrier_s": 1900,
        "phase_A": 8960 * H.FILL, "phase_B": 8960 * H.FILL, "phase_C": 8960 * H.FILL}


def revolve_arc(profile_rz, arc_deg):
    """Partial solid of revolution about Z (centred on +X) from an (r, z) polygon."""
    s = val(cq.Workplane("XZ").polyline(profile_rz).close()
            .revolve(arc_deg, (0, 0, 0), (0, 1, 0)))
    return rot(s, -arc_deg / 2)


def sector_z(r0, r1, deg, z0, z1, centre):
    return rot(sector(r0, r1, deg, z0, z1), centre)


def export_parts(script, parts):
    os.makedirs(STL_DIR, exist_ok=True)
    assy = cq.Assembly(name=f"sketch3_{script}")
    man = []
    for p in parts:
        rgb = COLORS[p.color]
        assy.add(p.shape, name=p.name, color=cq.Color(*rgb))
        cq.exporters.export(p.shape, os.path.join(STL_DIR, p.name + ".stl"),
                            tolerance=0.03, angularTolerance=0.15)
        man.append(dict(name=p.name, stl="stl/" + p.name + ".stl", color=rgb,
                        metallic=p.color in METALLIC, side=p.side, layer=p.layer,
                        volume_mm3=round(p.shape.Volume(), 1),
                        mass_kg=round(p.shape.Volume() * 1e-9 * DENS[p.color], 4)))
    assy.export(os.path.join(EXPORT_DIR, f"{script}.step"))
    zc = Z_RINGS[len(Z_RINGS) // 2]
    with open(os.path.join(EXPORT_DIR, f"parts_{script}.json"), "w") as f:
        json.dump(dict(script=script, layers=LAYERS, explode_center=EXPLODE_CENTER,
                       section_angle_deg=0.5 * 180.0 / H.POLE_PAIRS,
                       radial_sections=[["radial_section", zc],
                                        ["radial_section_magnets", zc + 0.5 * sum(H.Z_PM_AX)]],
                       parts=man), f, indent=1)
    print(f"sketch3 {script}: {len(parts)} parts, {sum(m['mass_kg'] for m in man):.2f} kg "
          f"-> export/{script}.step + STL")
    return man
