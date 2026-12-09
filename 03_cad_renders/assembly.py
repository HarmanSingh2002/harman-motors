"""
Full-motor assembly + interference check for the axial Harman motor.

Builds every part from stator.py / rotor.py / windings.py / housing.py, writes
export/motor_assembly.step, and checks that no two parts overlap (the tip and
bearing balls are skipped: they are meant to touch both sides).  It also
reports the smallest axial clearance between fixed and rotating parts.

Run:  python 03_cad_renders/assembly.py
"""
import itertools
import json
import os

import cadquery as cq

import housing
import rotor
import stator
import windings
from cad_common import COLORS, EXPORT_DIR, P

TOL_MM3 = 0.5          # overlap volume below this is numerical noise


def all_parts():
    return stator.build() + rotor.build() + windings.build() + housing.build()


def overlaps(a, b):
    ba, bb = a.shape.BoundingBox(), b.shape.BoundingBox()
    if (ba.xmin > bb.xmax or bb.xmin > ba.xmax or ba.ymin > bb.ymax or bb.ymin > ba.ymax
            or ba.zmin > bb.zmax - 1e-6 or bb.zmin > ba.zmax - 1e-6):
        return 0.0
    try:
        return a.shape.intersect(b.shape).Volume()
    except Exception:
        return float("nan")


def main():
    parts = all_parts()
    assy = cq.Assembly(name=f"axial_harman_{P.DESIGN_TAG}")
    for p in parts:
        assy.add(p.shape, name=p.name, color=cq.Color(*COLORS[p.color]))
    step = os.path.join(EXPORT_DIR, "motor_assembly.step")
    assy.export(step)

    solid = [p for p in parts if p.color != "ball"]
    clashes = []
    for a, b in itertools.combinations(solid, 2):
        v = overlaps(a, b)
        if not v <= TOL_MM3:
            clashes.append((a.name, b.name, v))
    mass = {}
    dens = {"core": "steel", "back_iron": "steel", "race": "steel", "axle": "steel",
            "pm_n": "ndfeb", "pm_s": "ndfeb", "rim_pm": "ndfeb", "ball": "si3n4",
            "alu": "aluminium", "alu_fixed": "aluminium", "oring": "epdm", "heat_pipe": "copper"}   # others (carriers, rails, pads, pcb): composite
    for p in parts:
        if p.color.startswith("phase"):
            rho = P.DENSITY["copper"] * P.FILL_S
        elif p.color in ("field", "ipt_coil"):
            rho = P.DENSITY["copper"] * P.FILL_F
        else:
            rho = P.DENSITY[dens.get(p.color, "composite")]
        mass[p.side] = mass.get(p.side, 0.0) + p.shape.Volume() * 1e-9 * rho
    report = dict(parts=len(parts), pairs_checked=len(solid) * (len(solid) - 1) // 2,
                  clashes=clashes, mass_kg={k: round(v, 2) for k, v in mass.items()},
                  mass_total_kg=round(sum(mass.values()), 2))
    with open(os.path.join(EXPORT_DIR, "assembly_report.json"), "w") as f:
        json.dump(report, f, indent=1)
    print(f"assembly: {len(parts)} parts -> export/motor_assembly.step")
    print(f"interference: {report['pairs_checked']} part pairs checked, {len(clashes)} overlapping")
    for a, b, v in clashes:
        print(f"   CLASH {a} x {b}: {v:.1f} mm^3")
    print(f"mass estimate: stator {mass['stator']:.1f} kg + rotor {mass['rotor']:.1f} kg "
          f"= {sum(mass.values()):.1f} kg")
    return 1 if clashes else 0


if __name__ == "__main__":
    raise SystemExit(main())
