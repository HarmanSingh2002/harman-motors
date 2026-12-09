"""
Sketch 3 windings: one ring coil per phase (items 1, 2 coils), sitting in
the U-cores of its ring.

Run:  python 03_cad_renders/sketch3/windings.py
"""
from common import H, Part, Z_RINGS, export_parts, ring


def build():
    return [Part(f"coil_phase_{ph}", ring(H.R_COIL_I + 0.3, H.R_COIL_O - 0.3,
                                          zc - H.H_COIL / 2 + 0.3, zc + H.H_COIL / 2 - 0.3),
                 f"phase_{ph}", "stator", "stator")
            for ph, zc in zip("ABC", Z_RINGS)]


if __name__ == "__main__":
    export_parts("windings", build())
