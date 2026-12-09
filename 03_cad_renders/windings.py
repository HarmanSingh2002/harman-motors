"""
Windings of the axial Harman motor v1:
  * stator petals: two racetrack loops per tooth (inner + outer), 3 phases,
    12-slot / 10-pole concentrated winding, one part per disc and phase
  * rotor field petals: two racetrack loops per pole, DC, alternating polarity
  * IPT transmitter (fixed) and receiver (rotating) pancake coils

Run:  python 03_cad_renders/windings.py
"""
from cad_common import (P, Part, ROTOR_ANGLE_DEG, coil_solid, compound, export_parts,
                        polar, ring)

SLOT_PITCH = 360.0 / P.N_SLOTS
POLE_PITCH = 360.0 / P.N_POLES


def stator_coils(z0, z1):
    """{phase: compound} for one stator disc."""
    za, zb = z0 + P.COIL_AX_MARGIN_S, z1 - P.COIL_AX_MARGIN_S
    out = {}
    for ph in ("ABCUVW" if P.SIX_PHASE else "ABC"):
        teeth = [k for k, s in enumerate(P.WINDING_SEQ) if s[0] == ph]
        solids = []
        for (ra, rb) in P.CORE_SECTIONS:
            c = coil_solid(ra, rb, P.N_SLOTS, P.SLOT_W_S, P.COIL_W_S, za, zb, P.WAIST_FRAC_S)
            solids += polar(c, P.N_SLOTS, start_deg=0.5 * SLOT_PITCH, indices=teeth)
        out[ph] = compound(solids)
    return out


def field_coils(z0, z1):
    za, zb = z0 + P.COIL_AX_MARGIN_R, z1 - P.COIL_AX_MARGIN_R
    solids = []
    for (ra, rb) in P.CORE_SECTIONS:
        c = coil_solid(ra, rb, P.N_POLES, P.SLOT_W_R, P.COIL_W_R, za, zb, P.WAIST_FRAC_R)
        solids += polar(c, P.N_POLES, start_deg=ROTOR_ANGLE_DEG + 0.5 * POLE_PITCH)
    return compound(solids)


def build():
    parts = []
    for name, z0, z1 in P.layers("stator"):
        for ph, shape in stator_coils(z0, z1).items():
            parts.append(Part(f"{name}_coils_{ph}", shape, f"phase_{ph}", "stator", name))
    if not P.ROTOR_FIELD:              # A2-S: iron-pole rotor, no field coils, no IPT link
        return parts
    for name, z0, z1 in P.layers("rotor"):
        parts.append(Part(f"{name}_field_coils", field_coils(z0, z1), "field", "rotor", name))
    z_rx1 = P.Z_DRUM_0 - P.IPT_FERRITE_T
    z_rx0 = z_rx1 - P.IPT_COIL_T
    z_tx1 = z_rx0 - P.IPT_GAP
    parts.append(Part("ipt_rx_coil", ring(P.R_IPT_COIL[0], P.R_IPT_COIL[1], z_rx0, z_rx1),
                      "ipt_coil", "rotor", "cap_A"))
    parts.append(Part("ipt_tx_coil",
                      ring(P.R_IPT_COIL[0], P.R_IPT_COIL[1], z_tx1 - P.IPT_COIL_T, z_tx1),
                      "ipt_coil", "stator", "mount"))
    return parts


if __name__ == "__main__":
    export_parts("windings", build())
