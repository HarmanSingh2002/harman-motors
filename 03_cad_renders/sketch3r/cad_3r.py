"""
Sketch 3R CAD: the best magnet-free transverse-flux switched-reluctance design
from the sweep (02_femm/results_trf.json finalists[0], geometry via
01_specs/params_trf.py + trf_sweep.setp).

Per ring (= one phase), r-z section, axis = Z:
  stator  NR laminated U-cores (spine + top / bottom legs, open outward) around
          a ring coil split into SEGMENTS arcs (switch-off units); each U-core
          hangs from the fixed hollow shaft on a stainless spoke (the "joint")
  rotor   NR iron flaps, each one piece around the core: top arm, outer
          cylinder, bottom arm and two inner lips with a slit for the spoke;
          held by the aluminium drum, closed by end caps on bearings
Rings are stacked axially; ring k's U-cores are turned k/M_PH of a flap pitch.

Writes export/sketch3r.step, export/stl/*.stl, export/parts_sketch3r.json
(manifest for 03_cad_renders/render_blender.py and 05_video/blender_3r.py) and
export/assembly_report.json (static + running interference check, masses).

Run:  python 03_cad_renders/sketch3r/cad_3r.py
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
import trf_sweep as SW  # noqa: E402

T = SW.T
BEST = json.load(open(os.path.join(ROOT, "02_femm", "results_trf.json")))["finalists"][0]
SW.setp(BEST["over"])
SEGMENTS = 4                                   # coil segments per ring (switch-off units, as the part-load study)
SEG_GAP_DEG = 3.0                              # end-turn gap between segments
EXPORT_DIR = os.path.join(HERE, "export")
STL_DIR = os.path.join(EXPORT_DIR, "stl")
PITCH = T.PITCH_DEG
PITCH_Z = T.RING_HEIGHT + T.RING_SPACING
Z_RINGS = [k * PITCH_Z for k in range(T.N_RINGS)]
Z_BOT, Z_TOP = Z_RINGS[0] - T.Z_ARM[1], Z_RINGS[-1] + T.Z_ARM[1]
R_DRUM = (T.R_CYL[1], T.R_CYL[1] + T.R_DRUM_WALL)
BRG = dict(ri=T.R_SHAFT, ro=T.R_SHAFT + 12.5, w=13.0)       # 6006-size on the Ø30 shaft
T_CAP = 4.0
HUB_R = T.R_SHAFT + 4.0                        # spoke hub sleeve on the shaft
LAYERS = ["cap_A", "rotor", "stator", "cap_B"]
COLORS.update({"stainless": (0.70, 0.72, 0.75), "flap": (0.33, 0.35, 0.40)})
METALLIC.update({"stainless", "flap"})
DENS = {"core": 7650, "flap": 7650, "stainless": 7900, "alu": 2700, "race": 7650, "ball": 3200,
        "phase_A": 8960 * T.FILL, "phase_B": 8960 * T.FILL, "phase_C": 8960 * T.FILL}


def revolve_arc(profile_rz, arc_deg, centre_deg=0.0):
    """Solid of revolution about Z over arc_deg, centred on centre_deg."""
    s = val(cq.Workplane("XZ").polyline(profile_rz).close().revolve(arc_deg, (0, 0, 0), (0, 1, 0)))
    return rot(s, centre_deg - arc_deg / 2)


def ucore_profile(zc):
    zs, hh = T.Z_ST, T.H_COIL / 2
    return [(T.R_ST_I, zc - zs), (T.R_TIP, zc - zs), (T.R_TIP, zc - hh), (T.R_COIL_I, zc - hh),
            (T.R_COIL_I, zc + hh), (T.R_TIP, zc + hh), (T.R_TIP, zc + zs), (T.R_ST_I, zc + zs)]


def flap_profile(zc):
    """Closed C around the core: top arm, outer cylinder, bottom arm, two inner lips (slit at z = zc)."""
    l0, l1 = T.R_LIP
    c0, c1 = T.R_CYL
    a0, a1 = T.Z_ARM
    zl = T.Z_LIP_LO
    return [(l0, zc + zl), (l1, zc + zl), (l1, zc + a0), (c0, zc + a0), (c0, zc - a0), (l1, zc - a0),
            (l1, zc - zl), (l0, zc - zl), (l0, zc - a1), (c1, zc - a1), (c1, zc + a1), (l0, zc + a1)]


def core_offset(k):
    return k * PITCH / T.M_PH


def build():
    parts = []
    ks_deg, kr_deg = T.KS * PITCH, T.KR * PITCH
    seg = 360.0 / SEGMENTS
    for k, zc in enumerate(Z_RINGS):
        ph = "ABC"[k]
        off = core_offset(k)
        core = revolve_arc(ucore_profile(zc), ks_deg)
        parts.append(Part(f"ucores_ring{k + 1}", compound(polar(core, T.NR, start_deg=off)), "core", "stator",
                          "stator"))
        spoke = revolve_arc([(HUB_R, zc - T.J_W / 2), (T.R_ST_I + 0.01, zc - T.J_W / 2),
                             (T.R_ST_I + 0.01, zc + T.J_W / 2), (HUB_R, zc + T.J_W / 2)], 0.6 * ks_deg)
        parts.append(Part(f"joints_ring{k + 1}", compound(polar(spoke, T.NR, start_deg=off)), "stainless", "stator",
                          "stator"))
        for s in range(SEGMENTS):
            arc = revolve_arc([(T.R_COIL_I + 0.3, zc - T.H_COIL / 2 + 0.3), (T.R_COIL_O - 0.3, zc - T.H_COIL / 2 + 0.3),
                               (T.R_COIL_O - 0.3, zc + T.H_COIL / 2 - 0.3), (T.R_COIL_I + 0.3, zc + T.H_COIL / 2 - 0.3)],
                              seg - SEG_GAP_DEG, centre_deg=(s + 0.5) * seg)
            parts.append(Part(f"coil_{ph}_seg{s + 1}", arc, f"phase_{ph}", "stator", "stator"))
        flap = revolve_arc(flap_profile(zc), kr_deg)
        parts.append(Part(f"flaps_ring{k + 1}", compound(polar(flap, T.NR)), "flap", "rotor", "rotor"))
    # fixed shaft with the spoke hub sleeve
    parts.append(Part("shaft", ring(T.R_SHAFT - 5.0, T.R_SHAFT, Z_BOT - BRG["w"] - 20.0, Z_TOP + BRG["w"] + 20.0),
                      "stainless", "stator", "stator"))
    parts.append(Part("spoke_hub", ring(T.R_SHAFT, HUB_R, Z_BOT + 1.0, Z_TOP - 1.0), "stainless", "stator", "stator"))
    # rotor drum, end caps, bearings
    parts.append(Part("drum", ring(*R_DRUM, Z_BOT, Z_TOP), "alu", "rotor", "rotor"))
    for tag, z0, z1, zb in (("A", Z_BOT - T_CAP, Z_BOT, (Z_BOT - T_CAP - BRG["w"], Z_BOT - T_CAP)),
                            ("B", Z_TOP, Z_TOP + T_CAP, (Z_TOP + T_CAP, Z_TOP + T_CAP + BRG["w"]))):
        cap = ring(BRG["ro"], R_DRUM[1], z0, z1).fuse(ring(BRG["ro"], BRG["ro"] + 3.0, *zb)).clean()
        parts.append(Part(f"end_cap_{tag}", cap, "alu", "rotor", f"cap_{tag}"))
        parts.append(Part(f"bearing_{tag}", compound([ring(BRG["ri"], BRG["ri"] + 2.5, *zb),
                                                      ring(BRG["ro"] - 2.5, BRG["ro"], *zb)]),
                          "race", "rotor", f"cap_{tag}"))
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


def main():
    os.makedirs(STL_DIR, exist_ok=True)
    parts = build()
    assy = cq.Assembly(name="sketch3r")
    man = []
    for p in parts:
        rgb = COLORS[p.color]
        assy.add(p.shape, name=p.name, color=cq.Color(*rgb))
        cq.exporters.export(p.shape, os.path.join(STL_DIR, p.name + ".stl"), tolerance=0.03, angularTolerance=0.12)
        man.append(dict(name=p.name, stl="stl/" + p.name + ".stl", color=rgb, metallic=p.color in METALLIC,
                        side=p.side, layer=p.layer, z_range=[p.shape.BoundingBox().zmin, p.shape.BoundingBox().zmax],
                        mass_kg=round(p.shape.Volume() * 1e-9 * DENS[p.color], 4)))
    assy.export(os.path.join(EXPORT_DIR, "sketch3r.step"))
    geo = dict(NR=T.NR, M_PH=T.M_PH, KS=T.KS, KR=T.KR, PITCH_DEG=PITCH, Z_RINGS=Z_RINGS, R_SHAFT=T.R_SHAFT,
               R_ST_I=T.R_ST_I, R_COIL_I=T.R_COIL_I, R_COIL_O=T.R_COIL_O, R_TIP=T.R_TIP, Z_ST=T.Z_ST,
               H_COIL=T.H_COIL, Z_ARM=T.Z_ARM, R_CYL=T.R_CYL, R_LIP=T.R_LIP, Z_LIP_LO=T.Z_LIP_LO, J_W=T.J_W,
               AIRGAP=T.AIRGAP, R_DRUM=R_DRUM, OD=2 * R_DRUM[1], STACK=T.STACK_LENGTH, SEGMENTS=SEGMENTS,
               SEG_GAP_DEG=SEG_GAP_DEG, core_offsets=[core_offset(k) for k in range(T.N_RINGS)],
               turns=BEST["turns"])
    with open(os.path.join(EXPORT_DIR, "parts_sketch3r.json"), "w") as f:
        json.dump(dict(script="sketch3r", layers=LAYERS, explode_center="stator", section_angle_deg=0.0,
                       radial_sections=[["radial_section", Z_RINGS[-1]]], geometry=geo, parts=man), f, indent=1)
    # interference: static, then with the rotor turned (flaps sweep over cores and spokes)
    solid = [p for p in parts if p.color not in ("ball",)]
    clashes = [(a.name, b.name, v) for a, b in itertools.combinations(solid, 2)
               if not (v := overlaps(a.shape, b.shape)) <= 0.5 and not
               {a.name, b.name} <= {"shaft", "spoke_hub"} and not
               ("joints" in a.name + b.name and ("ucores" in a.name + b.name or "spoke_hub" in a.name + b.name)) and not
               ({"drum"} & {a.name, b.name} and ("flaps" in a.name + b.name or "end_cap" in a.name + b.name)) and not
               ("bearing" in a.name + b.name and ("end_cap" in a.name + b.name or "shaft" in a.name + b.name))]
    fixed = [p for p in solid if p.side == "stator"]
    moving = [p for p in solid if p.name.startswith("flaps")]
    run = []
    for ang in (0.25 * PITCH, 0.5 * PITCH, 0.8 * PITCH):
        for b in moving:
            sb = rot(b.shape, ang)
            for a in fixed:
                v = overlaps(a.shape, sb)
                if not v <= 0.5:
                    run.append((a.name, b.name, ang, v))
    mass = {}
    for m in man:
        key = m["name"].split("_ring")[0].split("_seg")[0].rstrip("_ABC").replace("coil", "coils")
        mass[key] = mass.get(key, 0.0) + m["mass_kg"]
    rep = dict(parts=len(parts), clashes=clashes, running_clashes=run, mass_kg={k: round(v, 3) for k, v in mass.items()},
               mass_total_kg=round(sum(mass.values()), 2), mass_analytic_kg=round(T.mass_estimate()["total"], 2),
               OD_mm=round(2 * R_DRUM[1], 1), stack_mm=round(T.STACK_LENGTH, 1),
               length_overall_mm=round(Z_TOP - Z_BOT + 2 * (T_CAP + BRG["w"]), 1))
    with open(os.path.join(EXPORT_DIR, "assembly_report.json"), "w") as f:
        json.dump(rep, f, indent=1)
    print(f"sketch3r: {len(parts)} parts, {len(clashes)} static clashes, {len(run)} running clashes; "
          f"CAD mass {rep['mass_total_kg']} kg (analytic {rep['mass_analytic_kg']}), OD {rep['OD_mm']} mm, "
          f"stack {rep['stack_mm']} mm, overall {rep['length_overall_mm']} mm")
    print("   " + ", ".join(f"{k} {v:.2f}" for k, v in rep["mass_kg"].items()))
    for c in clashes + run:
        print("   CLASH", c)


if __name__ == "__main__":
    main()
