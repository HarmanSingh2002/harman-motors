"""
Shared CadQuery helpers for the axial Harman motor (design tag in params.DESIGN_TAG).

Motor axis = Z, z = 0 at the outer face of back-iron A (see 01_specs/params.py).
Every script builds a list of Part objects and calls export_parts(), which
writes   export/<script>.step          one coloured STEP assembly
         export/stl/<part>.stl         one STL per part (used by Blender)
         export/parts_<script>.json    manifest: colour, side, explode layer
"""
import json
import math
import os
import sys
from dataclasses import dataclass

import cadquery as cq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params as P  # noqa: E402

# MOTOR_DESIGN=<tag> (01_specs/designs.py): each design builds into designs/<tag>/
DESIGN_DIR = os.path.join(HERE, "designs", P.DESIGN_TAG) if os.environ.get("MOTOR_DESIGN") else HERE
EXPORT_DIR = os.path.join(DESIGN_DIR, "export")
os.makedirs(os.path.join(EXPORT_DIR, "stl"), exist_ok=True)
STL_DIR = os.path.join(EXPORT_DIR, "stl")

# Rotor angle used in the CAD model: pole 0 lines up with stator tooth 0, so
# the axial section plane (through tooth 0) also cuts rotor poles through
# their centres.
ROTOR_ANGLE_DEG = 0.5 * 360.0 / P.N_SLOTS - 0.5 * 360.0 / P.N_POLES
SECTION_ANGLE_DEG = 0.5 * 360.0 / P.N_SLOTS

# Explode layers along the axis, in order (used by render_blender.py)
_DISCS = [n for n, k, z0, z1 in P.stack() if k in ("stator", "rotor")]
LAYERS = ["mount", "cap_A", "end_A"] + _DISCS + ["end_B", "cap_B", "shell"]
EXPLODE_CENTER = _DISCS[len(_DISCS) // 2]

COLORS = {
    "core": (0.42, 0.45, 0.50), "back_iron": (0.30, 0.32, 0.36),
    "pm_n": (0.80, 0.15, 0.15), "pm_s": (0.13, 0.30, 0.68),
    "rim_pm": (0.55, 0.20, 0.60),
    "carrier_s": (0.80, 0.74, 0.55), "carrier_r": (0.55, 0.62, 0.52),
    "rail": (0.72, 0.52, 0.25), "ball": (0.95, 0.95, 0.92),
    "axle": (0.75, 0.77, 0.80), "alu": (0.62, 0.66, 0.72),
    "alu_fixed": (0.45, 0.50, 0.58), "race": (0.55, 0.57, 0.60),
    "phase_A": (0.93, 0.68, 0.10), "phase_B": (0.15, 0.62, 0.35),
    "phase_C": (0.50, 0.32, 0.80), "field": (0.80, 0.45, 0.20),
    # 6-phase set 2 (U, V, W): lighter shades of A, B, C
    "phase_U": (0.98, 0.84, 0.45), "phase_V": (0.50, 0.82, 0.60), "phase_W": (0.74, 0.62, 0.92),
    "ipt_coil": (0.90, 0.58, 0.30), "ferrite": (0.16, 0.16, 0.18),
    "pcb": (0.10, 0.40, 0.22),
    "optic": (0.60, 0.10, 0.14), "heat_pipe": (0.78, 0.45, 0.25),
    "pad": (0.10, 0.62, 0.66),
    "oring": (0.08, 0.08, 0.08),
}
METALLIC = {"core", "back_iron", "axle", "alu", "alu_fixed", "race", "field",
            "phase_A", "phase_B", "phase_C", "phase_U", "phase_V", "phase_W", "ipt_coil"}


@dataclass
class Part:
    name: str
    shape: object            # cq.Shape (Solid or Compound)
    color: str               # key into COLORS
    side: str                # 'stator' (fixed) or 'rotor' (turns with the drum)
    layer: str               # key into LAYERS


# ---------------------------------------------------------------------------
# geometry primitives
# ---------------------------------------------------------------------------
def val(wp):
    v = wp.val()
    return v


def compound(shapes):
    return cq.Compound.makeCompound(list(shapes))


def ring(r_i, r_o, z0, z1):
    return val(cq.Workplane("XY").workplane(offset=z0).circle(r_o).circle(r_i)
               .extrude(z1 - z0))


def revolve(profile_rz):
    """Solid of revolution about Z from a closed (r, z) polygon."""
    return val(cq.Workplane("XZ").polyline(profile_rz).close()
               .revolve(360, (0, 0, 0), (0, 1, 0)))


def torus(r_pitch, r_tube, z):
    return cq.Solid.makeTorus(r_pitch, r_tube, cq.Vector(0, 0, z), cq.Vector(0, 0, 1))


def rot(shape, angle_deg):
    return shape.rotate(cq.Vector(0, 0, 0), cq.Vector(0, 0, 1), angle_deg)


def polar(shape, n, start_deg=0.0, step_deg=None, indices=None):
    step = 360.0 / n if step_deg is None else step_deg
    idx = range(n) if indices is None else indices
    return [rot(shape, start_deg + k * step) for k in idx]


def sector(r_i, r_o, arc_deg, z0, z1):
    """Annular sector centred on the +X axis."""
    h = math.radians(arc_deg) / 2
    pt = lambda r, a: (r * math.cos(a), r * math.sin(a))
    wp = (cq.Workplane("XY").workplane(offset=z0)
          .moveTo(*pt(r_i, -h)).lineTo(*pt(r_o, -h))
          .threePointArc((r_o, 0), pt(r_o, h))
          .lineTo(*pt(r_i, h))
          .threePointArc((r_i, 0), pt(r_i, -h)).close())
    return val(wp.extrude(z1 - z0))


def core_outline(r_a, r_b, n, slot_w, z0, scale=1.0):
    """Workplane holding the closed outline of one petal core section.

    The core is centred on +X; its flanks are parallel to the centre lines of
    the neighbouring slots (parallel-sided slots of width slot_w).  scale < 1
    narrows it circumferentially (the waisted body of the core)."""
    ha = scale * P.core_half_angle(r_a, n, slot_w)
    hb = scale * P.core_half_angle(r_b, n, slot_w)
    pt = lambda r, a: (r * math.cos(a), r * math.sin(a))
    return (cq.Workplane("XY").workplane(offset=z0)
            .moveTo(*pt(r_a, -ha)).lineTo(*pt(r_b, -hb))
            .threePointArc((r_b, 0), pt(r_b, hb))
            .lineTo(*pt(r_a, ha))
            .threePointArc((r_a, 0), pt(r_a, -ha)).close())


def core_solid(r_a, r_b, n, slot_w, z0, z1, waist=0.0, t=1.0):
    """Waisted core: full-width shoes (t thick) at both air-gap faces, body
    narrowed by the fraction `waist` in between."""
    shoe0 = core_outline(r_a, r_b, n, slot_w, z0).extrude(t)
    shoe1 = core_outline(r_a, r_b, n, slot_w, z1 - t).extrude(t)
    body = core_outline(r_a, r_b, n, slot_w, z0 + t, 1 - waist).extrude(z1 - z0 - 2 * t)
    return val(shoe0.union(body).union(shoe1).clean())


def coil_solid(r_a, r_b, n, slot_w, coil_w, z0, z1, waist=0.0):
    """Racetrack coil wrapped around the (waisted) body of one core (centred on +X)."""
    outer = (core_outline(r_a, r_b, n, slot_w, z0, 1 - waist)
             .offset2D(coil_w, "arc").extrude(z1 - z0))
    inner = core_outline(r_a, r_b, n, slot_w, z0, 1 - waist).extrude(z1 - z0)
    return val(outer.cut(inner))


def web(r_i, r_o, thickness, z0, z1):
    """Thin radial rib centred on the +X axis."""
    return val(cq.Workplane("XY").workplane(offset=z0)
               .rect(r_o - r_i, thickness, centered=False)
               .extrude(z1 - z0)).translate(cq.Vector(r_i, -thickness / 2, 0))


def fuse(shapes):
    shapes = list(shapes)
    out = shapes[0]
    for s in shapes[1:]:
        out = out.fuse(s)
    return out.clean()


def ball_ring(r_pitch, d, n, z, start_deg=0.0):
    b = cq.Solid.makeSphere(d / 2, cq.Vector(r_pitch, 0, z))
    return compound(polar(b, n, start_deg))


def thrust_pads(r_i, r_o, z_face, direction, start_deg=0.0):
    """Flat PEEK thrust pads let into a railing lip (structural fix): N_THRUST_PADS
    annular-sector pads of THRUST_PAD_AREA on the lip face z_face, standing
    proud towards `direction` (+1 / -1 along z) so that THRUST_PAD_CLEAR is left
    to the disc tip.  Returns (pads, pockets): cut `pockets` out of the lip."""
    proud = P.RAIL_AXIAL_CLEAR - P.THRUST_PAD_CLEAR
    arc = math.degrees(P.THRUST_PAD_AREA / (r_o - r_i) / (0.5 * (r_i + r_o)))
    za, zb = sorted((z_face - direction * (P.THRUST_PAD_T - proud), z_face + direction * proud))
    zc = z_face                                   # pocket = the part inside the lip
    pad = sector(r_i, r_o, arc, za, zb)
    pocket = sector(r_i, r_o, arc, min(za, zc), max(za, zc)) if direction > 0 else \
        sector(r_i, r_o, arc, min(zb, zc), max(zb, zc))
    n = P.N_THRUST_PADS
    return compound(polar(pad, n, start_deg)), compound(polar(pocket, n, start_deg))


# ---------------------------------------------------------------------------
# export
# ---------------------------------------------------------------------------
def export_parts(script_name, parts):
    os.makedirs(STL_DIR, exist_ok=True)
    assy = cq.Assembly(name=script_name)
    manifest = []
    for p in parts:
        rgb = COLORS[p.color]
        assy.add(p.shape, name=p.name, color=cq.Color(*rgb))
        stl = os.path.join(STL_DIR, p.name + ".stl")
        cq.exporters.export(p.shape, stl, tolerance=0.03, angularTolerance=0.15)
        bb = p.shape.BoundingBox()
        manifest.append(dict(name=p.name, stl="stl/" + p.name + ".stl", color=rgb,
                             metallic=p.color in METALLIC, side=p.side, layer=p.layer,
                             volume_mm3=round(p.shape.Volume(), 1),
                             z_range=[round(bb.zmin, 3), round(bb.zmax, 3)],
                             r_max=round(max(bb.xmax, bb.ymax), 3)))
    step = os.path.join(EXPORT_DIR, script_name + ".step")
    assy.export(step)
    with open(os.path.join(EXPORT_DIR, f"parts_{script_name}.json"), "w") as f:
        json.dump(dict(script=script_name, layers=LAYERS, explode_center=EXPLODE_CENTER, shell_explode=True,
                       section_angle_deg=SECTION_ANGLE_DEG, parts=manifest), f, indent=1)
    vol = sum(m["volume_mm3"] for m in manifest) / 1e3
    print(f"{script_name}: {len(parts)} parts, {vol:.0f} cm^3 -> {os.path.relpath(step, HERE)} "
          f"+ {len(parts)} STL")
    return manifest
