"""
Sketch 3 full assembly: STEP export, interference check (static and with the
rotor turned) and mass report -> export/assembly_report.json.

Run:  python 03_cad_renders/sketch3/assembly.py
"""
import itertools
import json
import os

import cadquery as cq

import housing
import rotor
import stator
import windings
from common import COLORS, DENS, EXPORT_DIR, Part, rot

TOL = 0.5


def overlaps(a, b):
    ba, bb = a.BoundingBox(), b.BoundingBox()
    if (ba.xmin > bb.xmax or bb.xmin > ba.xmax or ba.ymin > bb.ymax or bb.ymin > ba.ymax
            or ba.zmin > bb.zmax - 1e-6 or bb.zmin > ba.zmax - 1e-6):
        return 0.0
    try:
        return a.intersect(b).Volume()
    except Exception:
        return float("nan")


def main():
    parts = stator.build() + rotor.build() + windings.build() + housing.build()
    assy = cq.Assembly(name="sketch3_hybrid")
    for p in parts:
        assy.add(p.shape, name=p.name, color=cq.Color(*COLORS[p.color]))
    assy.export(os.path.join(EXPORT_DIR, "motor_assembly.step"))
    solid = [p for p in parts if p.color != "ball"]
    clashes = [(a.name, b.name, v) for a, b in itertools.combinations(solid, 2)
               if not (v := overlaps(a.shape, b.shape)) <= TOL]
    fixed = [p for p in solid if p.side == "stator"]
    moving = [p for p in solid if p.side == "rotor"]
    run_clash = []
    for ang in (4.0, 11.25):
        for b in moving:
            sb = rot(b.shape, ang)
            for a in fixed:
                v = overlaps(a.shape, sb)
                if not v <= TOL:
                    run_clash.append((a.name, b.name, ang, v))
    mass = {}
    for p in parts:
        mass[p.side] = mass.get(p.side, 0.0) + p.shape.Volume() * 1e-9 * DENS[p.color]
    by = {}
    for p in parts:
        by[p.color] = by.get(p.color, 0.0) + p.shape.Volume() * 1e-9 * DENS[p.color]
    rep = dict(parts=len(parts), clashes=clashes, running_clashes=run_clash,
               mass_kg={k: round(v, 3) for k, v in mass.items()},
               mass_by_material={k: round(v, 3) for k, v in sorted(by.items(), key=lambda x: -x[1])},
               mass_total_kg=round(sum(mass.values()), 2))
    with open(os.path.join(EXPORT_DIR, "assembly_report.json"), "w") as f:
        json.dump(rep, f, indent=1)
    print(f"sketch3 assembly: {len(parts)} parts; {len(clashes)} static clashes, "
          f"{len(run_clash)} clashes with the rotor turned; mass {rep['mass_total_kg']} kg")
    for c in clashes + run_clash:
        print("   CLASH", c)
    print("   by material:", ", ".join(f"{k} {v:.2f}" for k, v in rep["mass_by_material"].items()))


if __name__ == "__main__":
    main()
