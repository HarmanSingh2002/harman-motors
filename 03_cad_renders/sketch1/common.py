"""
Shared CAD helpers for the radial Harman motor (sketch 1).

Geometry from 01_specs/params_radial.py; generic primitives reused from
03_cad_renders/cad_common.py.  Motor axis = Z, active iron at 0 <= z <= L.
Writes export/<script>.step, export/stl/<part>.stl and
export/parts_<script>.json (manifest read by ../render_blender.py --dir sketch1).
"""
import json
import math
import os
import sys

import cadquery as cq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, ".."))          # after sketch1/: no name clashes
sys.path.append(os.path.join(HERE, "..", "..", "01_specs"))
import params_radial as R  # noqa: E402
from cad_common import (COLORS, METALLIC, Part, ball_ring, compound, polar,  # noqa: E402,F401
                        revolve, ring, rot, sector, torus, val)

EXPORT_DIR = (os.path.join(HERE, "..", "designs", R.DESIGN_TAG, "export")
              if os.environ.get("MOTOR_DESIGN") else os.path.join(HERE, "export"))
os.makedirs(os.path.join(EXPORT_DIR, "stl"), exist_ok=True)
STL_DIR = os.path.join(EXPORT_DIR, "stl")
LAYERS = ["plate_A", "inner_rotor", "stator", "rotor_cage", "end_disc", "plate_B", "housing"]
EXPLODE_CENTER = "stator"

# ---- axial stations (mm) -------------------------------------------------
L = R.L_ACTIVE
E = R.END_TURN
F = 5.0                          # stator carrier "foot" rings (ball-rail zone)
G = R.GAP_END
Z_FOOT_A = (-E - F, -E)
Z_FOOT_B = (L + E, L + E + F)
Z_PLATE_A = (Z_FOOT_A[0] - R.T_END_PLATE, Z_FOOT_A[0])
Z_ROTOR_A = Z_FOOT_A[0] + 1.0    # rotor parts stop 1 mm short of plate A
Z_END_DISC = (Z_FOOT_B[1] + G, Z_FOOT_B[1] + G + R.T_END_DISC)
Z_IPT_RX_FE = (Z_END_DISC[1], Z_END_DISC[1] + R.IPT_FERRITE_T)
Z_IPT_RX = (Z_IPT_RX_FE[1], Z_IPT_RX_FE[1] + R.IPT_COIL_T)
Z_IPT_TX = (Z_IPT_RX[1] + R.IPT_GAP, Z_IPT_RX[1] + R.IPT_GAP + R.IPT_COIL_T)
Z_IPT_TX_FE = (Z_IPT_TX[1], Z_IPT_TX[1] + R.IPT_FERRITE_T)
Z_PLATE_B = (Z_IPT_TX_FE[1], Z_IPT_TX_FE[1] + R.T_END_PLATE)
R_IPT_FE = (R.R_IPT_COIL[0] - 2.0, R.R_IPT_COIL[1] + 2.0)
RAIL_EXTRA = 0.5 * (R.AIRGAP - R.RAIL_RADIAL_CLEAR)   # each rail sticks this far into a gap

COLORS.update({"halbach_t": (0.55, 0.20, 0.60), "stainless": (0.70, 0.72, 0.75)})
DENS = {  # kg/m^3 by colour key (copper at its fill factor)
    "core": 7650, "back_iron": 7650, "race": 7650, "axle": 7900, "stainless": 7900,
    "pm_n": 7500, "pm_s": 7500, "halbach_t": 7500, "ball": 3200, "alu": 2700, "alu_fixed": 2700,
    "carrier_s": 1900, "carrier_r": 1900, "rail": 1900, "pcb": 1900, "ferrite": 4800,
    "phase_A": 8960 * R.FILL_S, "phase_B": 8960 * R.FILL_S, "phase_C": 8960 * R.FILL_S,
    "field": 8960 * R.FILL_F, "ipt_coil": 8960 * 0.5,
}


def sector_at(r0, r1, deg, z0, z1, centre_deg):
    return rot(sector(r0, r1, deg, z0, z1), centre_deg)


def wound_core(r0, r1, body_deg, coil_deg, z0, z1, end, centre_deg, margin):
    """Coil around a radial core: two coil sides (active length) + two end
    blocks bridging over the core end faces."""
    ri, ro = r0 + margin, r1 - margin
    side = coil_deg
    a = sector_at(ri, ro, side, z0, z1, centre_deg - body_deg / 2 - side / 2)
    b = sector_at(ri, ro, side, z0, z1, centre_deg + body_deg / 2 + side / 2)
    span = body_deg + 2 * side
    e0 = sector_at(ri, ro, span, z0 - end, z0, centre_deg)
    e1 = sector_at(ri, ro, span, z1, z1 + end, centre_deg)
    return a.fuse(b).fuse(e0).fuse(e1).clean()


def export_parts(script, parts):
    os.makedirs(STL_DIR, exist_ok=True)
    assy = cq.Assembly(name=f"sketch1_{script}")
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
    with open(os.path.join(EXPORT_DIR, f"parts_{script}.json"), "w") as f:
        json.dump(dict(script=script, layers=LAYERS, explode_center=EXPLODE_CENTER,
                       section_angle_deg=0.5 * 360.0 / R.N_SLOTS,
                       radial_sections=[["radial_section", 0.5 * L],
                                        ["radial_section_endturns", L + 0.5 * E]],
                       parts=man), f, indent=1)
    print(f"sketch1 {script}: {len(parts)} parts, {sum(m['mass_kg'] for m in man):.2f} kg "
          f"-> export/{script}.step + STL")
    return man
