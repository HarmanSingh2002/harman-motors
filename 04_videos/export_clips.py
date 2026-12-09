"""Export the Blender cutaway / X-ray loops and the pole-switching / flux animations of each
video as standalone 1080p60 MP4 clips into <video folder>/clips/ (one ffmpeg at a time)."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import anims as A  # noqa: E402
import vidlib as V  # noqa: E402

SETS = {
    "video1_useful_motors": dict(blender=["a2s_xray", "a2s_cut", "s3_cut", "s3_xray", "r4_cut", "r4_xray"],
                                 anims={"a2s_pole_switching": A.axial_unrolled(2),
                                        "s3_pole_switching": A.axial_unrolled(4, face_magnets=True),
                                        "r4_srm_pole_switching": A.srm_radial()}),
    "video2_reluctance_journey": dict(blender=["a2t_cut", "h3_cut", "r3_xray", "e3few_xray", "e3many_xray"],
                                      anims={"a2t_field_coil_switching": A.axial_unrolled(2, field_coils=True),
                                             "3r_ring_switching": A.rings_3r(), "3e_layer_switching": A.two_layers_3e(),
                                             "leakage_ratio": A.leakage((1.2, 1.82), (4.8, 4.8))}),
}
ENC = ["-c:v", "h264_videotoolbox", "-b:v", "10M", "-pix_fmt", "yuv420p", "-movflags", "+faststart"]
for folder, spec in SETS.items():
    out = os.path.join(HERE, folder, "clips")
    os.makedirs(out, exist_ok=True)
    for name in spec["blender"]:
        src = os.path.join(HERE, "clips", name, "f_%04d.jpg")
        dst = os.path.join(out, f"{name}.mp4")
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "60", "-start_number", "1", "-i", src,
                        "-vf", "scale=1920:1080:force_original_aspect_ratio=decrease,pad=1920:1080:(ow-iw)/2:(oh-ih)/2:white"]
                       + ENC + [dst], check=True)
        print("blender clip", dst, flush=True)
    for name, fn in spec["anims"].items():
        dst = os.path.join(out, f"{name}.mp4")
        p = subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", "1920x1080",
                              "-r", "60", "-i", "-"] + ENC + [dst], stdin=subprocess.PIPE)
        for f in range(12 * 60):
            p.stdin.write(fn(f / 60.0, 12.0).convert("RGB").tobytes())
        p.stdin.close()
        p.wait()
        print("animation clip", dst, flush=True)
