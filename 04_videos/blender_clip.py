"""
Short 1080p 60 fps Blender clips of any CAD export for the two lineup videos.

    /Applications/Blender.app/Contents/MacOS/Blender --background --python 04_videos/blender_clip.py -- \
        --dir designs/a2s --style xray|cut|spin --frames 360 --out <dir> [--engine eevee|cycles] [--samples 64]

  spin  real materials, 3/4 view, rotating parts turn one revolution per 3 s
  xray  the drum / caps / housing are see-through, rotating parts turn, flux parts glow
  cut   static half-section, the camera orbits +-35 deg around the stack axis

Reuses 03_cad_renders/render_blender.py (part loading, materials, section cut, lights).
EEVEE by default (fast); --engine cycles uses Cycles on the Metal GPU with denoising.
Writes <out>/f_0001.jpg ...
"""
import math
import os
import sys

import bpy
from mathutils import Matrix, Vector

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "03_cad_renders"))
import render_blender as RB  # noqa: E402

ARGV = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []


def arg(k, d=None):
    return ARGV[ARGV.index(k) + 1] if k in ARGV else d


STYLE = arg("--style", "spin")
FRAMES = int(arg("--frames", "360"))
OUT = arg("--out")
ENGINE = arg("--engine", "eevee")
SAMPLES = int(arg("--samples", "64"))
TILT = math.radians(float(arg("--tilt", "28")))
RES = tuple(int(v) for v in arg("--res", "1600x900").split("x"))
SEE_THROUGH = ("drum", "shell", "end_cap", "cap", "housing", "flange", "frame", "can")


def engine(scene):
    if ENGINE == "cycles":
        scene.cycles.samples = SAMPLES
        return
    for name in ("BLENDER_EEVEE", "BLENDER_EEVEE_NEXT"):
        try:
            scene.render.engine = name
            break
        except TypeError:
            continue
    try:
        scene.eevee.taa_render_samples = SAMPLES
    except AttributeError:
        pass


def xray(obj):
    for mat in obj.data.materials:
        bsdf = mat.node_tree.nodes.get("Principled BSDF")
        if bsdf is None:
            continue
        bsdf.inputs["Alpha"].default_value = 0.12
        try:
            mat.surface_render_method = "BLENDED"
        except AttributeError:
            try:
                mat.blend_method = "BLEND"
            except AttributeError:
                pass


def glow(obj, strength=0.6):
    for mat in obj.data.materials:
        bsdf = mat.node_tree.nodes.get("Principled BSDF")
        if bsdf is None:
            continue
        col = bsdf.inputs["Base Color"].default_value
        for key in ("Emission Color", "Emission"):
            if key in bsdf.inputs:
                bsdf.inputs[key].default_value = col
        if "Emission Strength" in bsdf.inputs:
            bsdf.inputs["Emission Strength"].default_value = strength


def main():
    scene = RB.reset_scene()
    engine(scene)
    scene.render.image_settings.file_format = "JPEG"
    scene.render.image_settings.quality = 92
    scene.render.fps = 60
    parts, layers, _ = RB.load_parts()
    rot = [o for o, e in parts if e.get("side") == "rotor"]
    if STYLE == "cut":
        RB.cut(parts, (0.0, -1.0, 0.0), (0.0, 0.0, 0.0))
    if STYLE == "xray":
        for o, e in parts:
            if any(k in e["name"] for k in SEE_THROUGH):
                xray(o)
            if any(k in e["name"] for k in ("magnet", "pm", "coil", "winding", "flap")):
                glow(o, 0.4)
    # pivot for the rotating group (stack axis = z)
    piv = bpy.data.objects.new("pivot", None)
    scene.collection.objects.link(piv)
    if STYLE in ("spin", "xray"):
        for o in rot:
            o.parent = piv
    os.makedirs(OUT, exist_ok=True)
    base_fwd = Vector((math.cos(TILT), 0.0, -math.sin(TILT)))       # looking across, slightly down the axis
    up = Vector((0.0, 0.0, 1.0))
    # frame once on the whole motor seen from 3/4 (then keep the scale fixed)
    fwd0 = Matrix.Rotation(math.radians(35), 4, "Z") @ base_fwd
    RB.set_camera(scene, fwd0, up, RES, margin=1.18)
    cam = scene.camera
    zs = [(o.matrix_world @ Vector(c)).z for o in scene.objects if o.type == "MESH" and not o.hide_render
          for c in o.bound_box]
    centre = Vector((0.0, 0.0, 0.5 * (min(zs) + max(zs))))       # on the stack axis
    cam.data.clip_end = 6000.0
    for f in range(FRAMES):
        t = f / 60.0
        if STYLE in ("spin", "xray"):
            piv.rotation_euler = (0.0, 0.0, 2 * math.pi * f / FRAMES)          # one revolution per clip (loops)
            fwd = fwd0
        else:
            ang = math.radians(25 * math.sin(2 * math.pi * f / FRAMES)) + math.radians(90)
            fwd = Matrix.Rotation(ang, 4, "Z") @ base_fwd
        fwd = fwd.normalized()
        right = fwd.cross(up).normalized()
        upc = right.cross(fwd).normalized()
        cam.matrix_world = Matrix((right, upc, -fwd)).transposed().to_4x4()
        cam.location = centre - fwd * 1500.0
        if STYLE == "cut" and f == 0:
            RB.add_lights(fwd, right, upc)
        bpy.context.view_layer.update()
        scene.render.filepath = os.path.join(OUT, f"f_{f + 1:04d}.jpg")
        bpy.ops.render.render(write_still=True)
    print("clip done", OUT, FRAMES, "frames", scene.render.engine)


main()
