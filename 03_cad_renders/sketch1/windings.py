"""
Sketch 1 windings: stator coils (items 3/5, 3-phase, one per tooth),
rotor field coils (items 2/6, DC via the wireless link) and the two
wireless-coupler coils.

Run:  python 03_cad_renders/sketch1/windings.py
"""
from common import (E, L, Part, R, Z_IPT_RX, Z_IPT_TX, compound, export_parts, ring,
                    wound_core)

PITCH = 360.0 / R.N_SLOTS
POLE = 360.0 / R.N_POLES


def stator_coils():
    tooth, _, coil = R.slot_angles_s()
    out = {}
    for ph in "ABC":
        solids = [wound_core(R.R_ST_I, R.R_ST_O, tooth, coil * 0.97, 0, L, E * 0.9,
                             (k + 0.5) * PITCH, R.T_SHOE_S)
                  for k, s in enumerate(R.WINDING_SEQ) if s[0] == ph]
        out[ph] = compound(solids)
    return out


def field_coils():
    pole_w, _, coil = R.slot_angles_r()
    return compound([wound_core(R.R_RE_I, R.R_RE_O, pole_w, coil * 0.97, 0, L, E * 0.9,
                                j * POLE, R.T_SHOE_R) for j in range(R.N_POLES)])


def build():
    parts = [Part(f"stator_coils_{ph}", s, f"phase_{ph}", "stator", "stator")
             for ph, s in stator_coils().items()]
    parts.append(Part("field_coils", field_coils(), "field", "rotor", "rotor_cage"))
    parts.append(Part("ipt_rx_coil", ring(R.R_IPT_COIL[0], R.R_IPT_COIL[1], *Z_IPT_RX),
                      "ipt_coil", "rotor", "end_disc"))
    parts.append(Part("ipt_tx_coil", ring(R.R_IPT_COIL[0], R.R_IPT_COIL[1], *Z_IPT_TX),
                      "ipt_coil", "stator", "plate_B"))
    return parts


if __name__ == "__main__":
    export_parts("windings", build())
