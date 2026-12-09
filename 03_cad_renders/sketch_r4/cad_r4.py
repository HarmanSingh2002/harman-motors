"""
R4 CAD (magnet-free reluctance motor, Phase 4): the 2D FEMM cross-sections of
02_femm/r4_femm.py extruded to the active length, plus coils with end turns, a
stepped shaft with 6006 bearings (same bearing as the A2-S / S-series), an
aluminium housing tube (Ø210) and end shields.

    python 03_cad_renders/sketch_r4/cad_r4.py srm|synrm

Writes sketch_r4/<kind>/export/r4_<kind>.step, stl/*.stl, parts_r4_<kind>.json and
assembly_report.json (static + running interference check, CAD mass).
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
from cad_common import COLORS, METALLIC, Part, compound, ring, rot  # noqa: E402
import r4_femm as R  # noqa: E402

KIND = next((a for a in sys.argv[1:] if a in ("srm", "synrm")), "srm")
M = R.SRM() if KIND == "srm" else R.SynRM()
L, EXT = M.L, M.END_EXT
EXPORT_DIR = os.path.join(HERE, KIND, "export")
STL_DIR = os.path.join(EXPORT_DIR, "stl")
R_HOUSE = (M.R_SO, M.R_SO + 5.0)
T_SHIELD = 6.0
BRG = dict(ri=15.0, ro=27.5, w=13.0)                       # 6006
Z_SH0, Z_SH1 = -EXT - 3.0 - T_SHIELD, L + EXT + 3.0       # end-shield inner planes
LAYERS = ["cap_A", "stator", "rotor", "cap_B", "shell"]
COLORS.update({"r4_core": (0.55, 0.58, 0.63), "r4_rotor": (0.40, 0.42, 0.47), "phase_A": (0.91, 0.62, 0.08),
               "phase_B": (0.10, 0.62, 0.32), "phase_C": (0.50, 0.30, 0.85), "shaft": (0.70, 0.72, 0.75)})
METALLIC.update({"r4_core", "r4_rotor", "shaft"})
DENS = {"r4_core": 7650, "r4_rotor": 7650, "phase_A": 8960 * R.FILL, "phase_B": 8960 * R.FILL,
        "phase_C": 8960 * R.FILL, "alu": 2700, "shaft": 7900, "race": 7650}


def asector(r0, r1, a0, a1, z0, z1):
    """Annular sector r0..r1, a0..a1 [deg], extruded z0..z1."""
    am = math.radians(0.5 * (a0 + a1))
    a0r, a1r = math.radians(a0), math.radians(a1)
    p = lambda r, a: (r * math.cos(a), r * math.sin(a))
    wp = (cq.Workplane("XY").workplane(offset=z0).moveTo(*p(r0, a0r)).lineTo(*p(r1, a0r))
          .threePointArc(p(r1, am), p(r1, a1r)).lineTo(*p(r0, a1r)).threePointArc(p(r0, am), p(r0, a0r)).close())
    return wp.extrude(z1 - z0).val()


def fuse(shapes):
    s = shapes[0]
    for t in shapes[1:]:
        s = s.fuse(t)
    return s.clean()


def srm_parts():
    parts = []
    ps = 360.0 / M.NS
    poles = [asector(M.R_SI, M.R_YI + 0.5, k * ps - M.BETA_S / 2, k * ps + M.BETA_S / 2, 0.0, L) for k in range(M.NS)]
    stator = fuse([ring(M.R_YI, M.R_SO, 0.0, L)] + poles)
    parts.append(Part("stator_core", stator, "r4_core", "stator", "stator"))
    sw = (ps - M.BETA_S - 0.6) / 2
    coils = {"A": [], "B": [], "C": []}
    for k in range(M.NS):
        c = k * ps
        span = (c - M.BETA_S / 2 - sw, c + M.BETA_S / 2 + sw)
        body = asector(M.R_SI + 0.3, M.R_YI - 0.3, *span, -EXT + 1.0, L + EXT - 1.0)
        body = body.cut(asector(M.R_SI, M.R_YI + 1.0, c - M.BETA_S / 2 - 0.3, c + M.BETA_S / 2 + 0.3, -0.3, L + 0.3))
        coils["ABC"[k % 3]].append(body)
    for ph, lst in coils.items():
        parts.append(Part(f"coils_{ph}", compound(lst), f"phase_{ph}", "stator", "stator"))
    rpoles = [asector(M.R_RC - 0.5, M.R_RO, j * 360.0 / M.NR - M.BETA_R / 2, j * 360.0 / M.NR + M.BETA_R / 2, 0.0, L)
              for j in range(M.NR)]
    parts.append(Part("rotor_core", fuse([ring(M.R_SHAFT, M.R_RC, 0.0, L)] + rpoles), "r4_rotor", "rotor", "rotor"))
    return parts


def synrm_parts():
    parts = []
    sp = 360.0 / M.QS
    tw = sp * M.TOOTH_FRAC
    teeth = [asector(M.R_SI, M.R_SB + 0.5, s * sp - tw / 2, s * sp + tw / 2, 0.0, L) for s in range(M.QS)]
    parts.append(Part("stator_core", fuse([ring(M.R_SB, M.R_SO, 0.0, L)] + teeth), "r4_core", "stator", "stator"))
    top, _ = M.layout
    coils = {"A": [], "B": [], "C": []}
    for s in range(M.QS):
        coils[top[s][0]].append(asector(M.R_SI + 0.3, M.R_SB - 0.3, s * sp + tw / 2 + 0.2, (s + 1) * sp - tw / 2 - 0.2,
                                        0.0, L))
    for ph, lst in coils.items():
        parts.append(Part(f"coils_{ph}", compound(lst), f"phase_{ph}", "stator", "stator"))
    ends = [ring(M.R_SI + 0.3, M.R_SB - 0.3, -EXT + 1.0, -0.3), ring(M.R_SI + 0.3, M.R_SB - 0.3, L + 0.3, L + EXT - 1.0)]
    parts.append(Part("end_windings", compound(ends), "phase_A", "stator", "stator"))
    v2 = os.path.join(ROOT, "02_femm", "results_r4_synrm_v2.json")
    if os.path.exists(v2):                       # R4-SynRM v2: curved 4-barrier rotor, 3-step skew
        import r4_synrm_v2 as V2
        res = json.load(open(v2))
        g = res["geometry"]
        dsk = 360.0 / M.QS / 3.0
        segs = []
        for k in range(3):
            z0, z1 = k * L / 3.0, (k + 1) * L / 3.0
            seg = ring(V2.R_SHAFT, M.R_RO, z0 + (0.0 if k == 0 else 0.05), z1 - (0.0 if k == 2 else 0.05))
            for pts in V2.barrier_polys(g, (k - 1) * dsk):
                bar = cq.Workplane("XY").workplane(offset=z0 - 1.0).polyline(pts).close().extrude(z1 - z0 + 2.0).val()
                seg = seg.cut(bar)
            segs.append(seg.clean())
        parts.append(Part("rotor_core", compound(segs), "r4_rotor", "rotor", "rotor"))
        return parts
    rotor = ring(M.R_SHAFT, M.R_RO, 0.0, L)
    cuts = []
    for k in range(M.P):
        q = 45.0 + k * 90.0
        for (rb, half, leg) in M.BARRIERS:
            cuts.append(asector(rb[0], rb[1], q - half - leg, q + half + leg, -1.0, L + 1.0))
            for a0, a1 in ((q - half - leg, q - half), (q + half, q + half + leg)):
                cuts.append(asector(rb[1] - 0.01, M.R_RO - M.RIB, a0, a1, -1.0, L + 1.0))
    for c in cuts:
        rotor = rotor.cut(c)
    parts.append(Part("rotor_core", rotor.clean(), "r4_rotor", "rotor", "rotor"))
    return parts


def common_parts():
    parts = []
    z_a, z_b = Z_SH0 - BRG["w"] - 2.0, Z_SH1 + T_SHIELD + BRG["w"] + 2.0
    r_sh = 18.0 if (KIND == "synrm" and os.path.exists(os.path.join(ROOT, "02_femm", "results_r4_synrm_v2.json"))) else M.R_SHAFT
    shaft = fuse([cq.Workplane("XY").workplane(offset=z_a).circle(BRG["ri"]).extrude(z_b - z_a).val(),
                  ring(0.0, r_sh, Z_SH0 + T_SHIELD + 1.0, Z_SH1 - 1.0)])
    parts.append(Part("shaft", shaft, "shaft", "rotor", "rotor"))
    parts.append(Part("housing", ring(*R_HOUSE, Z_SH0 + T_SHIELD, Z_SH1), "alu", "stator", "shell"))
    for tag, z0, zb in (("A", Z_SH0, (Z_SH0 - BRG["w"] + T_SHIELD, Z_SH0 + T_SHIELD)),
                        ("B", Z_SH1, (Z_SH1, Z_SH1 + BRG["w"]))):
        shield = ring(BRG["ro"], R_HOUSE[1], z0, z0 + T_SHIELD).fuse(ring(BRG["ro"], BRG["ro"] + 4.0, *zb)).clean()
        parts.append(Part(f"end_shield_{tag}", shield, "alu", "stator", f"cap_{tag}"))
        parts.append(Part(f"bearing_{tag}", compound([ring(BRG["ri"], BRG["ri"] + 3.0, *zb),
                                                      ring(BRG["ro"] - 3.0, BRG["ro"], *zb)]), "race", "rotor",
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


ALLOWED = [{"housing", "stator_core"}, {"housing", "end_shield_A"}, {"housing", "end_shield_B"},
           {"bearing_A", "end_shield_A"}, {"bearing_B", "end_shield_B"}, {"bearing_A", "shaft"}, {"bearing_B", "shaft"},
           {"shaft", "rotor_core"}]


def main():
    os.makedirs(STL_DIR, exist_ok=True)
    parts = (srm_parts() if KIND == "srm" else synrm_parts()) + common_parts()
    assy = cq.Assembly(name=f"r4_{KIND}")
    man = []
    for p in parts:
        rgb = COLORS[p.color]
        assy.add(p.shape, name=p.name, color=cq.Color(*rgb))
        cq.exporters.export(p.shape, os.path.join(STL_DIR, p.name + ".stl"), tolerance=0.03, angularTolerance=0.12)
        bb = p.shape.BoundingBox()
        man.append(dict(name=p.name, stl="stl/" + p.name + ".stl", color=rgb, metallic=p.color in METALLIC,
                        side=p.side, layer=p.layer, z_range=[bb.zmin, bb.zmax],
                        mass_kg=round(p.shape.Volume() * 1e-9 * DENS[p.color], 4)))
    assy.export(os.path.join(EXPORT_DIR, f"r4_{KIND}.step"))
    with open(os.path.join(EXPORT_DIR, f"parts_r4_{KIND}.json"), "w") as f:
        json.dump(dict(script=f"r4_{KIND}", layers=LAYERS, explode_center="rotor", section_angle_deg=0.0,
                       radial_sections=[["radial_section", 0.5 * L]], parts=man), f, indent=1)
    clashes = [(a.name, b.name, v) for a, b in itertools.combinations(parts, 2)
               if {a.name, b.name} not in ALLOWED and not (v := overlaps(a.shape, b.shape)) <= 0.5]
    rotor = next(p for p in parts if p.name == "rotor_core")
    run = []
    for ang in (7.0, 13.0, 22.0):
        sb = rot(rotor.shape, ang)
        for a in [p for p in parts if p.side == "stator"]:
            v = overlaps(a.shape, sb)
            if not v <= 0.5 and {a.name, "rotor_core"} not in ALLOWED:
                run.append((a.name, "rotor_core", ang, v))
    mass = {m["name"]: m["mass_kg"] for m in man}
    rep = dict(kind=KIND, parts=len(parts), clashes=clashes, running_clashes=run, mass_kg=mass,
               mass_total_kg=round(sum(mass.values()), 2), OD_mm=2 * R_HOUSE[1],
               length_overall_mm=round(Z_SH1 + T_SHIELD - Z_SH0, 1), L_active_mm=L)
    json.dump(rep, open(os.path.join(EXPORT_DIR, "assembly_report.json"), "w"), indent=1)
    print(f"R4 {KIND}: {len(parts)} parts, {len(clashes)} static clashes, {len(run)} running clashes, CAD mass "
          f"{rep['mass_total_kg']} kg, OD {rep['OD_mm']} mm, overall {rep['length_overall_mm']} mm (active {L:.0f})")
    for c in clashes + run:
        print("   CLASH", c)


if __name__ == "__main__":
    main()
