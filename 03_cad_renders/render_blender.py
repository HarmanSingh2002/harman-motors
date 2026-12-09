"""
Headless Blender renders of the axial Harman motor.

Run (after the four CadQuery scripts have exported their STLs):
    /Applications/Blender.app/Contents/MacOS/Blender --background --python 03_cad_renders/render_blender.py
    ... --python 03_cad_renders/render_blender.py -- --dir sketch1     (another sketch's folder)
(not the `blender` symlink on PATH -- see CLAUDE.md)

Reads   <dir>/export/parts_*.json + <dir>/export/stl/*.stl   (<dir> default: this folder)
A manifest may carry "explode_center" (layer that stays put in the exploded
view) and "radial_sections" ([[name, z], ...]); without them the sketch-2
defaults are used.
Writes  renders/isometric.png, exploded.png, radial_section.png (through a
        stator disc), radial_section_rotor.png (through a rotor disc),
        axial_section.png (half section containing the axis)

Scene units are millimetres; the motor axis is Blender Z.
"""
import glob
import json
import math
import os
import sys

import bpy
from mathutils import Matrix, Vector

HERE = os.path.dirname(os.path.abspath(__file__))
_argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
BASE = os.path.join(HERE, _argv[_argv.index("--dir") + 1]) if "--dir" in _argv else HERE
EXPORT = os.path.join(BASE, "export")
OUT = os.path.join(BASE, "renders")
MANIFEST = {}
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params as P  # noqa: E402

AMBIENT, KEY_LIGHT, FILL_LIGHT = 0.30, 1.9, 0.5
EXPLODE_STEP = 62.0          # mm between neighbouring layers in the exploded view


# ---------------------------------------------------------------------------
# scene setup
# ---------------------------------------------------------------------------
def reset_scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    # Cycles on the Apple Metal GPU (falls back to the CPU if no Metal device is found)
    scene.render.engine = "CYCLES"
    if scene.render.engine == "CYCLES":
        scene.cycles.samples = 64
        scene.cycles.use_denoising = True
        prefs = bpy.context.preferences.addons["cycles"].preferences
        prefs.compute_device_type = "METAL"
        prefs.get_devices()
        gpus = [d for d in prefs.devices if d.type == "METAL"]
        for d in prefs.devices:
            d.use = d.type == "METAL"
        scene.cycles.device = "GPU" if gpus else "CPU"
        print("cycles device:", scene.cycles.device, [d.name for d in gpus])
    else:
        try:
            scene.eevee.taa_render_samples = 64
            scene.eevee.use_gtao = True
        except AttributeError:
            pass
    scene.view_settings.view_transform = "Standard"
    scene.render.image_settings.file_format = "PNG"
    scene.render.film_transparent = False
    # dim ambient light for shading, but a plain white backdrop for the camera
    world = bpy.data.worlds.new("world")
    scene.world = world
    world.use_nodes = True
    nt = world.node_tree
    nt.nodes.clear()
    out = nt.nodes.new("ShaderNodeOutputWorld")
    mix = nt.nodes.new("ShaderNodeMixShader")
    path = nt.nodes.new("ShaderNodeLightPath")
    ambient = nt.nodes.new("ShaderNodeBackground")
    backdrop = nt.nodes.new("ShaderNodeBackground")
    ambient.inputs[0].default_value = (1, 1, 1, 1)
    ambient.inputs[1].default_value = AMBIENT
    backdrop.inputs[0].default_value = (1, 1, 1, 1)
    backdrop.inputs[1].default_value = 1.0
    nt.links.new(path.outputs["Is Camera Ray"], mix.inputs[0])
    nt.links.new(ambient.outputs[0], mix.inputs[1])
    nt.links.new(backdrop.outputs[0], mix.inputs[2])
    nt.links.new(mix.outputs[0], out.inputs["Surface"])
    return scene


def make_material(name, rgb, metallic):
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes["Principled BSDF"]
    bsdf.inputs["Base Color"].default_value = (*rgb, 1.0)
    bsdf.inputs["Metallic"].default_value = 0.35 if metallic else 0.0
    bsdf.inputs["Roughness"].default_value = 0.5 if metallic else 0.65
    return mat


def load_parts():
    """Import every STL once.  Returns list of (object, manifest entry)."""
    parts, layers, section_angle = [], None, 15.0
    for mf in sorted(glob.glob(os.path.join(EXPORT, "parts_*.json"))):
        with open(mf) as f:
            man = json.load(f)
        layers = man["layers"]
        section_angle = man["section_angle_deg"]
        MANIFEST.update({k: v for k, v in man.items() if k != "parts"})
        for entry in man["parts"]:
            before = set(bpy.data.objects)
            bpy.ops.wm.stl_import(filepath=os.path.join(EXPORT, entry["stl"]))
            obj = (set(bpy.data.objects) - before).pop()
            obj.name = entry["name"]
            obj.data.materials.append(
                make_material(entry["name"], entry["color"], entry["metallic"]))
            try:
                obj.data.polygons.foreach_set("use_smooth", [True] * len(obj.data.polygons))
                obj.data.set_sharp_from_angle(angle=math.radians(35))
            except Exception:
                pass
            obj["orig_mesh"] = obj.data.name
            parts.append((obj, entry))
    return parts, layers, section_angle


def add_lights(forward, right, up):
    for o in [o for o in bpy.data.objects if o.type == "LIGHT"]:
        bpy.data.objects.remove(o, do_unlink=True)

    def sun(direction, strength):
        data = bpy.data.lights.new("sun", "SUN")
        data.energy = strength
        data.angle = math.radians(12)
        obj = bpy.data.objects.new("sun", data)
        bpy.context.scene.collection.objects.link(obj)
        obj.rotation_euler = direction.normalized().to_track_quat("-Z", "Y").to_euler()

    sun(forward + 0.45 * right - 0.55 * up, KEY_LIGHT)      # key, from upper left of camera
    sun(forward - 0.7 * right + 0.2 * up, FILL_LIGHT)        # fill


def set_camera(scene, forward, up, res, margin=1.06):
    """Orthographic camera looking along `forward`, framed on everything visible."""
    forward = forward.normalized()
    right = forward.cross(up).normalized()
    up = right.cross(forward).normalized()
    cam = scene.camera
    if cam is None:
        cam = bpy.data.objects.new("cam", bpy.data.cameras.new("cam"))
        scene.collection.objects.link(cam)
        scene.camera = cam
    cam.data.type = "ORTHO"
    lo = [1e9, 1e9, 1e9]
    hi = [-1e9, -1e9, -1e9]
    for obj in scene.objects:
        if obj.type != "MESH" or obj.hide_render or len(obj.data.vertices) == 0:
            continue
        for c in obj.bound_box:
            w = obj.matrix_world @ Vector(c)
            for i, axis in enumerate((right, up, forward)):
                d = w.dot(axis)
                lo[i], hi[i] = min(lo[i], d), max(hi[i], d)
    width, height = hi[0] - lo[0], hi[1] - lo[1]
    aspect = res[0] / res[1]
    cam.data.ortho_scale = margin * (max(width, height * aspect) if aspect >= 1
                                     else max(height, width / aspect))
    centre = (right * 0.5 * (lo[0] + hi[0]) + up * 0.5 * (lo[1] + hi[1])
              + forward * (lo[2] - 500.0))
    cam.matrix_world = Matrix((right, up, -forward)).transposed().to_4x4()
    cam.location = centre
    cam.data.clip_start = 1.0
    cam.data.clip_end = (hi[2] - lo[2]) + 2000.0
    scene.render.resolution_x, scene.render.resolution_y = res
    scene.render.resolution_percentage = 100
    add_lights(forward, right, up)


def restore(parts, explode=None, layers=None):
    """Put every part back (uncut); optionally offset along Z by explode layer."""
    for obj, entry in parts:
        obj.data = bpy.data.meshes[obj["orig_mesh"]]
        obj.hide_render = False
        dz = 0.0
        if explode:
            i = layers.index(entry["layer"]) - layers.index(MANIFEST.get("explode_center", "stator_3"))
            dz = i * explode
            if entry["layer"] == "shell" and MANIFEST.get("shell_explode", "explode_center" not in MANIFEST):
                dz += P.L_STACK + 30.0
        obj.location = (0.0, 0.0, dz)
    bpy.context.view_layer.update()


def cut(parts, normal, point):
    """Remove everything on the +normal side of the plane through `point`."""
    size = 3000.0
    bpy.ops.mesh.primitive_cube_add(size=size)
    cutter = bpy.context.active_object
    n = Vector(normal).normalized()
    cutter.rotation_euler = n.to_track_quat("Z", "Y").to_euler()
    cutter.location = Vector(point) + n * (size / 2)
    bpy.context.view_layer.update()
    for obj, _ in parts:
        mod = obj.modifiers.new("section", "BOOLEAN")
        mod.operation = "DIFFERENCE"
        mod.object = cutter
        try:
            mod.solver = "EXACT"
        except TypeError:
            pass
        dg = bpy.context.evaluated_depsgraph_get()
        mesh = bpy.data.meshes.new_from_object(obj.evaluated_get(dg))
        obj.modifiers.remove(mod)
        obj.data = mesh
        if len(mesh.vertices) == 0:
            obj.hide_render = True
    bpy.data.objects.remove(cutter, do_unlink=True)
    bpy.context.view_layer.update()


def render(scene, name):
    os.makedirs(OUT, exist_ok=True)
    scene.render.filepath = os.path.join(OUT, name + ".png")
    bpy.ops.render.render(write_still=True)
    print("rendered", scene.render.filepath, "engine", scene.render.engine)


# ---------------------------------------------------------------------------
def main():
    scene = reset_scene()
    parts, layers, section_angle = load_parts()
    print(f"loaded {len(parts)} parts")
    Y = Vector((0, 1, 0))

    # 1. isometric, assembled, seen from the output-flange end
    restore(parts)
    iso_dir = Vector((0.62, -0.42, -0.66))
    set_camera(scene, iso_dir, Y, (1800, 1500))
    render(scene, "isometric")

    # 2. exploded along the axis
    restore(parts, explode=EXPLODE_STEP, layers=layers)
    set_camera(scene, Vector((0.80, -0.42, -0.43)), Y, (3000, 1300), margin=1.03)
    render(scene, "exploded")

    # 3. radial sections (plane normal to the axis), seen from the +Z side
    if "radial_sections" in MANIFEST:
        sections = [(n, z) for n, z in MANIFEST["radial_sections"]]
    else:
        stack = {n: (z0, z1) for n, _, z0, z1 in P.stack()}
        sections = [("radial_section", 0.5 * sum(stack["stator_3"])),
                    ("radial_section_rotor", 0.5 * sum(stack["rotor_2"]))]
    for name, z_cut in sections:
        restore(parts)
        cut(parts, (0, 0, 1), (0, 0, z_cut))
        set_camera(scene, Vector((0, 0, -1)), Y, (1800, 1800))
        render(scene, name)

    # 4. axial half section through the axis, tooth 0 and rotor pole 0
    restore(parts)
    a = math.radians(section_angle)
    u = Vector((math.cos(a), math.sin(a), 0))          # in-plane radial direction
    n = Vector((-math.sin(a), math.cos(a), 0))         # removed side
    cut(parts, n, (0, 0, 0))
    set_camera(scene, -n, u, (2400, 2000))
    render(scene, "axial_section")


if __name__ == "__main__":
    main()
