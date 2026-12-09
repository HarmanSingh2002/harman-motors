"""
Sketch 3E CAD: one layer of separate C-core electromagnets with their own
coils, magnet-free, iron flaps wrapping each electromagnet.  Builds one of the
two chosen designs from 02_femm/results_te.json ("few" or "many"
electromagnets); geometry via 01_specs/params_te.py + te_sweep.setp.

  stator  NS laminated C-cores (spine + top / bottom pole plates, open
          outward), each with its own coil around the spine; phases A, B, C
          alternate around the circle.  LIP = 1: plates also run inward over
          the coil's return side, the coil is split around the stainless joint
          web that holds the core to the fixed shaft.  LIP = 0: the joint is
          two prongs on the plates' inner faces.
  rotor   NR iron flaps (top arm, outer cylinder, bottom arm, + inner lips if
          LIP = 1), held by the aluminium drum, end caps on bearings.

Writes <role>/export/sketch3e_<role>.step, stl/*.stl, parts_sketch3e_<role>.json
and assembly_report.json (static + running interference check, CAD vs analytic mass).

Run:  python 03_cad_renders/sketch3e/cad_3e.py few|many
"""
import itertools
import json
import math
import os
import sys

import cadquery as cq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(ROOT, "02_femm"))
from cad_common import COLORS, METALLIC, Part, compound, polar, ring, rot, val  # noqa: E402
import te_sweep as S  # noqa: E402

P = S.P
ROLE = next((a for a in sys.argv[1:] if a in ("few", "many")), "few")
if os.environ.get("TE_OVER"):                  # test hook: build any section (env TE_OVER = json of te_sweep 'over')
    D = dict(role="test", over=json.loads(os.environ["TE_OVER"]), turns_per_coil=0, geometry={})
    ROLE = "test"
else:
    RES = json.load(open(os.path.join(ROOT, "02_femm", "results_te.json")))
    D = next(d for d in RES["designs"] if d["role"] == ROLE)
S.setp(D["over"])
EXPORT_DIR = os.path.join(HERE, ROLE, "export")
STL_DIR = os.path.join(EXPORT_DIR, "stl")
TAU_S, TAU_R = 360.0 / P.NS, 360.0 / P.NR
Z_BOT, Z_TOP = -P.Z_ARM[1], P.Z_ARM[1]
R_DRUM = (P.R_CYL[1], P.R_CYL[1] + P.R_DRUM_WALL)
BRG = dict(ri=P.R_SHAFT, ro=P.R_SHAFT + 12.5, w=13.0)
T_CAP = 4.0
HUB_R = P.R_SHAFT + 4.0
CL = 0.3                                        # coil insulation clearance to iron
LAYERS = ["cap_A", "rotor", "stator", "cap_B"]
COLORS.update({"stainless": (0.70, 0.72, 0.75), "flap": (0.33, 0.35, 0.40)})
METALLIC.update({"stainless", "flap"})
DENS = {"core": 7650, "flap": 7650, "stainless": 7900, "alu": 2700, "race": 7650,
        "phase_A": 8960 * P.FILL, "phase_B": 8960 * P.FILL, "phase_C": 8960 * P.FILL}


def revolve_arc(profile_rz, arc_deg, centre_deg=0.0):
    s = val(cq.Workplane("XZ").polyline(profile_rz).close().revolve(arc_deg, (0, 0, 0), (0, 1, 0)))
    return rot(s, centre_deg - arc_deg / 2)


def box_rz(r0, r1, z0, z1):
    return [(r0, z0), (r1, z0), (r1, z1), (r0, z1)]


def core_shape():
    h2 = P.H_COIL / 2
    spine = revolve_arc(box_rz(P.R_ST_I, P.R_COIL_I, -h2 - 0.01, h2 + 0.01), P.KS_SP * TAU_S)
    top = revolve_arc(box_rz(P.R_IN, P.R_TIP, h2, P.Z_ST), P.KS_LEG * TAU_S)
    bot = revolve_arc(box_rz(P.R_IN, P.R_TIP, -P.Z_ST, -h2), P.KS_LEG * TAU_S)
    return spine.fuse(top).fuse(bot).clean()


def spine_outline():
    a = math.radians(P.KS_SP * TAU_S / 2)
    r0, r1 = P.R_ST_I, P.R_COIL_I
    return (cq.Workplane("XY").moveTo(r0 * math.cos(-a), r0 * math.sin(-a)).lineTo(r1 * math.cos(-a), r1 * math.sin(-a))
            .threePointArc((r1, 0), (r1 * math.cos(a), r1 * math.sin(a))).lineTo(r0 * math.cos(a), r0 * math.sin(a))
            .threePointArc((r0, 0), (r0 * math.cos(-a), r0 * math.sin(-a))).close())


def coil_shape():
    """Coil around the spine (bundle W thick, square corners), split around the joint if LIP."""
    h2 = P.H_COIL / 2 - CL
    spans = [(P.Z_CS, h2), (-h2, -P.Z_CS)] if P.LIP else [(-h2, h2)]
    parts = []
    for z0, z1 in spans:
        outer = val(spine_outline().offset2D(P.W_COIL - CL, "intersection").extrude(z1 - z0)).translate((0, 0, z0))
        inner = val(spine_outline().offset2D(CL, "intersection").extrude(z1 - z0)).translate((0, 0, z0))
        parts.append(outer.cut(inner))
    return parts[0] if len(parts) == 1 else parts[0].fuse(parts[1])


def joint_shape():
    arc = 0.8 * P.KS_SP * TAU_S
    if P.LIP:
        return revolve_arc(box_rz(HUB_R, P.R_ST_I + 0.01, -P.J_W / 2, P.J_W / 2), arc)
    h2 = P.H_COIL / 2
    up = revolve_arc(box_rz(HUB_R, P.R_ST_I + 0.01, h2 + 0.5, P.Z_ST), arc)
    return up.fuse(revolve_arc(box_rz(HUB_R, P.R_ST_I + 0.01, -P.Z_ST, -h2 - 0.5), arc))


def flap_profile():
    c0, c1 = P.R_CYL
    a0, a1 = P.Z_ARM
    if P.LIP:
        l0, l1 = P.R_LIP
        zl = P.Z_LIP_LO
        return [(l0, zl), (l1, zl), (l1, a0), (c0, a0), (c0, -a0), (l1, -a0), (l1, -zl), (l0, -zl), (l0, -a1),
                (c1, -a1), (c1, a1), (l0, a1)]
    r = P.R_ARM_I
    return [(r, a0), (c0, a0), (c0, -a0), (r, -a0), (r, -a1), (c1, -a1), (c1, a1), (r, a1)]


def phase_of(k):
    """Electromagnet k's phase from its offset to the flap grid (0, 1/3, 2/3 of a flap pitch -> A, B, C)."""
    x = (k * TAU_S / TAU_R) % 1.0
    return "ABC"[int(round(3 * x)) % 3]


def build():
    parts = []
    core = core_shape()
    parts.append(Part("cores", compound(polar(core, P.NS)), "core", "stator", "stator"))
    coil = coil_shape()
    for ph in "ABC":
        idx = [k for k in range(P.NS) if phase_of(k) == ph]
        parts.append(Part(f"coils_{ph}", compound(polar(coil, P.NS, indices=idx)), f"phase_{ph}", "stator", "stator"))
    parts.append(Part("joints", compound(polar(joint_shape(), P.NS)), "stainless", "stator", "stator"))
    flap = revolve_arc(flap_profile(), P.KR * TAU_R)
    parts.append(Part("flaps", compound(polar(flap, P.NR)), "flap", "rotor", "rotor"))
    zj = P.Z_ST if not P.LIP else P.J_W / 2 + 2.0
    parts.append(Part("shaft", ring(P.R_SHAFT - 5.0, P.R_SHAFT, Z_BOT - BRG["w"] - 20.0, Z_TOP + BRG["w"] + 20.0),
                      "stainless", "stator", "stator"))
    parts.append(Part("spoke_hub", ring(P.R_SHAFT, HUB_R, -zj, zj), "stainless", "stator", "stator"))
    parts.append(Part("drum", ring(*R_DRUM, Z_BOT, Z_TOP), "alu", "rotor", "rotor"))
    for tag, z0, z1, zb in (("A", Z_BOT - T_CAP, Z_BOT, (Z_BOT - T_CAP - BRG["w"], Z_BOT - T_CAP)),
                            ("B", Z_TOP, Z_TOP + T_CAP, (Z_TOP + T_CAP, Z_TOP + T_CAP + BRG["w"]))):
        cap = ring(BRG["ro"], R_DRUM[1], z0, z1).fuse(ring(BRG["ro"], BRG["ro"] + 3.0, *zb)).clean()
        parts.append(Part(f"end_cap_{tag}", cap, "alu", "rotor", f"cap_{tag}"))
        parts.append(Part(f"bearing_{tag}", compound([ring(BRG["ri"], BRG["ri"] + 2.5, *zb),
                                                      ring(BRG["ro"] - 2.5, BRG["ro"], *zb)]), "race", "rotor",
                          f"cap_{tag}"))
    return parts


def overlaps(a, b):
    ba, bb = a.BoundingBox(), b.BoundingBox()
    if (ba.xmin > bb.xmax or bb.xmin > ba.xmax or ba.ymin > bb.ymax or bb.ymin > ba.ymax
            or ba.zmin > bb.zmax - 1e-6 or bb.zmin > ba.zmax - 1e-6):
        return 0.0
    try:
        return a.intersect(b).Volume()
    except Exception:
        return float("nan")


ALLOWED = [({"joints", "cores"}), ({"joints", "spoke_hub"}), ({"shaft", "spoke_hub"}), ({"drum", "flaps"}),
           ({"drum", "end_cap_A"}), ({"drum", "end_cap_B"}), ({"bearing_A", "end_cap_A"}), ({"bearing_B", "end_cap_B"}),
           ({"bearing_A", "shaft"}), ({"bearing_B", "shaft"})]


def main():
    os.makedirs(STL_DIR, exist_ok=True)
    parts = build()
    assy = cq.Assembly(name=f"sketch3e_{ROLE}")
    man = []
    for p in parts:
        rgb = COLORS[p.color]
        assy.add(p.shape, name=p.name, color=cq.Color(*rgb))
        cq.exporters.export(p.shape, os.path.join(STL_DIR, p.name + ".stl"), tolerance=0.03, angularTolerance=0.12)
        bb = p.shape.BoundingBox()
        man.append(dict(name=p.name, stl="stl/" + p.name + ".stl", color=rgb, metallic=p.color in METALLIC,
                        side=p.side, layer=p.layer, z_range=[bb.zmin, bb.zmax],
                        mass_kg=round(p.shape.Volume() * 1e-9 * DENS[p.color], 4)))
    assy.export(os.path.join(EXPORT_DIR, f"sketch3e_{ROLE}.step"))
    geo = dict(D["geometry"], TAU_S=TAU_S, TAU_R=TAU_R, Z_CS=P.Z_CS, R_RET0=P.R_RET0, R_COIL_O=P.R_COIL_O,
               R_DRUM=R_DRUM, phases=[phase_of(k) for k in range(P.NS)], turns=D["turns_per_coil"])
    with open(os.path.join(EXPORT_DIR, f"parts_sketch3e_{ROLE}.json"), "w") as f:
        json.dump(dict(script=f"sketch3e_{ROLE}", layers=LAYERS, explode_center="stator", section_angle_deg=0.0,
                       radial_sections=[["radial_section", 0.0]], geometry=geo, parts=man), f, indent=1)
    solid = parts
    clashes = [(a.name, b.name, v) for a, b in itertools.combinations(solid, 2)
               if {a.name, b.name} not in ALLOWED and not (v := overlaps(a.shape, b.shape)) <= 0.5]
    fixed = [p for p in solid if p.side == "stator"]
    run = []
    for frac in (0.2, 0.5, 0.8):
        sb = rot(next(p for p in parts if p.name == "flaps").shape, frac * TAU_R)
        for a in fixed:
            v = overlaps(a.shape, sb)
            if not v <= 0.5:
                run.append((a.name, "flaps", frac, v))
    mass = {}
    for m in man:
        key = "coils" if m["name"].startswith("coils") else m["name"]
        mass[key] = mass.get(key, 0.0) + m["mass_kg"]
    ana = P.mass_estimate()
    rep = dict(role=ROLE, parts=len(parts), clashes=clashes, running_clashes=run,
               mass_kg={k: round(v, 3) for k, v in mass.items()}, mass_total_kg=round(sum(mass.values()), 2),
               mass_analytic_kg=round(ana["total"], 2), mass_analytic_parts={k: round(v, 3) for k, v in ana.items()},
               OD_mm=round(2 * R_DRUM[1], 1), stack_mm=round(P.STACK_LENGTH, 1),
               length_overall_mm=round(Z_TOP - Z_BOT + 2 * (T_CAP + BRG["w"]), 1),
               phases=[phase_of(k) for k in range(P.NS)])
    with open(os.path.join(EXPORT_DIR, "assembly_report.json"), "w") as f:
        json.dump(rep, f, indent=1)
    print(f"sketch3e {ROLE}: {P.NS}/{P.NR}, {len(parts)} parts, {len(clashes)} static clashes, {len(run)} running "
          f"clashes; CAD mass {rep['mass_total_kg']} kg (analytic {rep['mass_analytic_kg']}), OD {rep['OD_mm']} mm, "
          f"stack {rep['stack_mm']} mm, overall {rep['length_overall_mm']} mm, phases {''.join(rep['phases'])}")
    print("   CAD " + ", ".join(f"{k} {v:.2f}" for k, v in rep["mass_kg"].items()))
    print("   analytic " + ", ".join(f"{k} {v:.2f}" for k, v in ana.items()))
    for c in clashes + run:
        print("   CLASH", c)


if __name__ == "__main__":
    main()
