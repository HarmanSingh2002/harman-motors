"""
Axial Harman BLDC motor (sketch 2) -- v1 baseline parameters.

SINGLE SOURCE OF TRUTH: the FEMM scripts (02_femm/) and CadQuery scripts
(03_cad_renders/) import everything from here.

Units:  all lengths in millimetres, angles in degrees,
        electrical / magnetic / material values in SI.

Architecture (v1 reading of sketch 2)
-------------------------------------
* Fixed central axle carries the STATOR comb: three yokeless discs
  (sketch items 1, 3, 5 -- seen again as 7, 9, "10" in the lower half),
  each with 12 two-loop "petal" electromagnets (3-phase, 12-slot/10-pole
  concentrated winding).
* Rotating outer drum carries the ROTOR comb: two wound-field discs
  (items 2, 4 -- seen again as 6, 8), each with 10 two-loop petal
  electromagnets fed with DC through an inductive (wireless) coupler,
  plus thin permanent-magnet rings on the two drum end caps (items 11, 12).
* Flux runs axially straight through all five electromagnet layers and
  closes only in the two end-cap back irons (no yokes in between).
* Every disc tip runs on a ring of non-magnetic balls inside a U-channel
  "railing" with a small rim magnet behind it (items 13-17).

Axial coordinate z = 0 is the outer face of back-iron A (IPT / mount side).
"""
import math

MU0 = 4e-7 * math.pi

# --------------------------------------------------------------------------
# 1. Topology
# --------------------------------------------------------------------------
N_PHASES = 3
N_SLOTS = 12                 # stator petals (teeth) per stator disc
N_POLES = 10                 # rotor poles per rotor disc / PM ring
POLE_PAIRS = N_POLES // 2
N_STATOR_DISCS = 3           # sketch items 1, 3, 5
N_ROTOR_EM_DISCS = 2         # sketch items 2, 4
# Phase and polarity of the coil on each stator tooth, in angular order.
# Tooth k is centred at (k + 0.5) * 360/N_SLOTS degrees.
WINDING_SEQ = ["A+", "A-", "B-", "B+", "C+", "C-",
               "A-", "A+", "B+", "B-", "C-", "C+"]
# Rotor pole j is centred at THETA_ROTOR + (j + 0.5) * 360/N_POLES degrees and
# is magnetised along +z for even j, -z for odd j (PM rings and field coils).

# --------------------------------------------------------------------------
# 2. Active radial layout (mm) -- two-loop petal = two core sections
# --------------------------------------------------------------------------
R_CORE_IN_I = 36.0           # inner core section, inner radius
R_CORE_IN_O = 54.0
R_CORE_OUT_I = 66.0          # outer core section
R_CORE_OUT_O = 84.0
CORE_SECTIONS = [(R_CORE_IN_I, R_CORE_IN_O), (R_CORE_OUT_I, R_CORE_OUT_O)]
R_ACTIVE_MEAN = 0.5 * (R_CORE_IN_I + R_CORE_OUT_O)

# Stator petals
COIL_W_S = 4.5               # coil bundle width around each stator core
SLOT_WEB = 1.0               # carrier web between neighbouring coil sides
SLOT_W_S = 2 * COIL_W_S + SLOT_WEB          # parallel-sided slot width
# Rotor petals
COIL_W_R = 5.0               # field coil bundle width
SLOT_W_R = 2 * COIL_W_R + SLOT_WEB

# --------------------------------------------------------------------------
# 3. Axial layout (mm)
# --------------------------------------------------------------------------
AIRGAP = 0.8                 # every one of the 6 running gaps
BACK_IRON_T = 11.0           # steel flux-return ring in each end cap
PM_T = 2.5                   # end-ring magnet thickness (items 11, 12)
L_STATOR = 22.0              # stator disc (core) axial length
L_ROTOR = 24.0               # rotor EM disc (core) axial length
COIL_AX_MARGIN = 1.0         # coil sits this far inside each disc face
L_COIL_S = L_STATOR - 2 * COIL_AX_MARGIN
L_COIL_R = L_ROTOR - 2 * COIL_AX_MARGIN

PM_ARC_RATIO = 0.75          # magnet arc / pole pitch
R_BACK_IRON_I = 32.0
R_BACK_IRON_O = 88.0


def stack():
    """Ordered axial stack: list of (name, kind, z0, z1).

    kind: 'back_iron' | 'pm' | 'gap' | 'stator' | 'rotor'
    """
    seq = [("back_iron_A", "back_iron", BACK_IRON_T),
           ("pm_A", "pm", PM_T),               # sketch item 11
           ("gap1", "gap", AIRGAP),
           ("stator_1", "stator", L_STATOR),   # item 1
           ("gap2", "gap", AIRGAP),
           ("rotor_2", "rotor", L_ROTOR),      # item 2
           ("gap3", "gap", AIRGAP),
           ("stator_3", "stator", L_STATOR),   # item 3
           ("gap4", "gap", AIRGAP),
           ("rotor_4", "rotor", L_ROTOR),      # item 4
           ("gap5", "gap", AIRGAP),
           ("stator_5", "stator", L_STATOR),   # item 5
           ("gap6", "gap", AIRGAP),
           ("pm_B", "pm", PM_T),               # item 12
           ("back_iron_B", "back_iron", BACK_IRON_T)]
    out, z = [], 0.0
    for name, kind, t in seq:
        out.append((name, kind, round(z, 6), round(z + t, 6)))
        z += t
    return out


def layers(kind):
    """[(name, z0, z1)] for every stack layer of the given kind."""
    return [(n, z0, z1) for n, k, z0, z1 in stack() if k == kind]


L_STACK = stack()[-1][3]     # total active stack length

# --------------------------------------------------------------------------
# 4. Structure (mm)
# --------------------------------------------------------------------------
# Fixed axle (non-magnetic stainless), hollow for the stator leads
R_AXLE_O = 15.0
R_AXLE_BORE = 6.0
Z_AXLE_0 = -48.0
Z_AXLE_1 = L_STACK + 45.0

# Stator disc carrier (glass-fibre composite, potted with the coils)
R_SHUB_O = 31.0                              # hub on the axle
R_MID_RING_S = (R_CORE_IN_O + COIL_W_S, R_CORE_OUT_I - COIL_W_S)
# Rotor disc carrier
R_MID_RING_R = (R_CORE_IN_O + COIL_W_R, R_CORE_OUT_I - COIL_W_R)

# Rotating drum
R_DRUM_I = 100.0
R_DRUM_O = 105.0
END_CAP_T = 5.0              # aluminium plate outside each back iron
Z_DRUM_0 = -END_CAP_T
Z_DRUM_1 = L_STACK + END_CAP_T

# Main bearings (6906 size, hybrid ceramic: non-magnetic Si3N4 balls)
BRG_ID = 30.0
BRG_OD = 47.0
BRG_W = 9.0
BRG_BALL_D = 4.5
BRG_N_BALLS = 14
Z_BRG_A = (-4.0, -4.0 + BRG_W)
Z_BRG_B = (L_STACK + 4.0 - BRG_W, L_STACK + 4.0)

# Tip modules: balls + protective railing + rim magnet (sketch items 13-17)
BALL_D = 4.0                 # Si3N4 tip balls
GROOVE_DEPTH = 1.2           # ball groove depth in each rail
RAIL_LIP_T = 2.6             # axial thickness of each railing lip
RAIL_AXIAL_CLEAR = 0.4       # lip-to-disc clearance; must stay < AIRGAP
RAIL_RADIAL_CLEAR = 0.6
RIM_PM_AXIAL = 4.0
RIM_PM_SEGMENTS = 12
RIM_PM_ARC_DEG = 10.0        # outer (drum) rim magnets
RIM_PM_ARC_I_DEG = 25.0      # inner (axle) rim magnets
# -- outer modules: stator disc tips against the drum (items 13, 15, 17)
R_SRIM_I = R_CORE_OUT_O + COIL_W_S           # stator rim ring starts here
R_SRIM_O = 93.5
R_BALL_O = R_SRIM_O + BALL_D / 2 - GROOVE_DEPTH      # ball pitch radius
R_ORAIL_I = R_BALL_O + BALL_D / 2 - GROOVE_DEPTH     # drum rail bore
R_ORAIL_LIP_I = 90.0
R_RIM_PM_O = (96.8, 98.8)
N_BALLS_O = 48
# -- inner modules: rotor disc tips against the axle (items 14, 16)
R_RRIM_O = R_CORE_IN_I - COIL_W_R            # rotor inner rim ring ends here
R_RRIM_I = 24.5
R_BALL_I = R_RRIM_I - BALL_D / 2 + GROOVE_DEPTH
R_IRAIL_O = R_BALL_I - BALL_D / 2 + GROOVE_DEPTH     # axle rail OD
R_IRAIL_LIP_O = 28.0
R_RIM_PM_I = (17.0, 19.0)
N_BALLS_I = 20

# Inductive power transfer (IPT) coupler for the rotor field -- sits between
# the fixed mount flange and the outer face of drum end cap A
R_IPT_COIL = (45.0, 75.0)
R_IPT_FERRITE = (42.0, 78.0)
IPT_COIL_T = 2.0
IPT_FERRITE_T = 2.0
IPT_GAP = 2.0
R_RECT_PCB = (26.0, 40.0)    # rotor-side rectifier board
# Fixed mount flange (the stepped block on the left of the sketch)
R_FLANGE_O = 82.0
FLANGE_T = 6.0
R_FLANGE_HUB = 26.0
FLANGE_HUB_L = 18.0
# Output flange on end cap B (drum is the mechanical output)
R_OUT_FLANGE = (30.0, 46.0)
OUT_FLANGE_T = 6.0

# --------------------------------------------------------------------------
# 5. Electrical (SI)
# --------------------------------------------------------------------------
V_DC = 48.0                  # stator inverter bus [V]
# Stator: every petal carries N_TURNS_S turns around EACH of its two loops,
# loops in series; 4 petals x 3 discs in series per phase, star connected.
N_TURNS_S = 4
COILS_PER_PHASE = (N_SLOTS // N_PHASES) * N_STATOR_DISCS
FILL_S = 0.50                # copper fill of the stator coil window
J_S_RATED = 5.0e6            # A/m^2 rms, continuous (v1, air cooled)
J_S_PEAK = 10.0e6            # A/m^2 rms, short-time
A_COIL_S = COIL_W_S * L_COIL_S * 1e-6        # coil-side window [m^2]
I_RATED_RMS = J_S_RATED * A_COIL_S * FILL_S / N_TURNS_S
I_PEAK_RMS = J_S_PEAK * A_COIL_S * FILL_S / N_TURNS_S
SPEED_RATED_RPM = 1500.0

# Rotor field: N_TURNS_F turns around each loop of each rotor petal, all
# 40 loops in series, DC from the IPT rectifier.
N_TURNS_F = 60
FILL_F = 0.55
I_FIELD_RATED = 4.0          # A dc, continuous
I_FIELD_BOOST = 8.0          # A dc, short-time torque boost
A_COIL_F = COIL_W_R * L_COIL_R * 1e-6
J_F_RATED = I_FIELD_RATED * N_TURNS_F / (A_COIL_F * FILL_F)

# IPT link
IPT_FREQ = 100e3             # Hz
IPT_TURNS_TX = 15
IPT_TURNS_RX = 15
IPT_P_RATED = 100.0          # W continuous
IPT_P_PEAK = 350.0           # W during field boost

# --------------------------------------------------------------------------
# 6. Materials
# --------------------------------------------------------------------------
# Names in the FEMM 5.0 material library
MAT_CORE = "M-19 14 mil"                # stator teeth and rotor pole cores
MAT_BACK_IRON = "1018 Steel (hot rolled)"
MAT_PM = "N42"
MAT_COIL = "Copper"
MAT_AIR = "Air"
PM_BR = 1.30                 # T (N42, 20 C)
PM_HC = 955e3                # A/m
RHO_CU_20C = 1.72e-8         # ohm*m
ALPHA_CU = 0.0039            # 1/K
T_WINDING_C = 85.0           # assumed v1 operating winding temperature
DENSITY = {                  # kg/m^3
    "steel": 7650.0, "ndfeb": 7500.0, "copper": 8960.0,
    "aluminium": 2700.0, "composite": 1900.0, "si3n4": 3200.0,
}
MATERIALS = {
    "cores": "M-19 0.35 mm lamination (or SMC in pass 2)",
    "back_iron": "1018 steel",
    "magnets": "NdFeB N42",
    "carriers": "glass-fibre epoxy (G10), potted",
    "axle": "304 stainless (non-magnetic)",
    "drum": "6061 aluminium",
    "rails": "bronze-filled PEEK",
    "balls": "Si3N4 ceramic (non-magnetic)",
    "ipt_ferrite": "MnZn ferrite",
}


# --------------------------------------------------------------------------
# 7. Derived geometry helpers
# --------------------------------------------------------------------------
def core_half_angle(r, n, slot_w):
    """Half angular width [rad] at radius r of a core with parallel-sided slots."""
    return math.pi / n - math.asin(0.5 * slot_w / r)


def core_arc_width(r, n, slot_w):
    """Arc width [mm] at radius r of one of n cores separated by parallel slots."""
    return 2.0 * r * core_half_angle(r, n, slot_w)


def section_mean_radius(i):
    a, b = CORE_SECTIONS[i]
    return 0.5 * (a + b)


def section_depth(i):
    a, b = CORE_SECTIONS[i]
    return b - a


def annulus_area(a, b):
    return math.pi * (b * b - a * a)


def rho_cu(temp_c=T_WINDING_C):
    return RHO_CU_20C * (1 + ALPHA_CU * (temp_c - 20.0))


def mean_turn_length(i, n, slot_w, coil_w):
    """Mean turn length [mm] of the loop around core section i."""
    w = core_arc_width(section_mean_radius(i), n, slot_w)
    return 2 * (w + section_depth(i)) + math.pi * coil_w


def stator_phase_resistance(temp_c=T_WINDING_C):
    mlt = sum(mean_turn_length(i, N_SLOTS, SLOT_W_S, COIL_W_S) for i in range(2))
    length = COILS_PER_PHASE * N_TURNS_S * mlt * 1e-3
    a_wire = A_COIL_S * FILL_S / N_TURNS_S
    return rho_cu(temp_c) * length / a_wire


def field_resistance(temp_c=T_WINDING_C):
    mlt = sum(mean_turn_length(i, N_POLES, SLOT_W_R, COIL_W_R) for i in range(2))
    length = N_ROTOR_EM_DISCS * N_POLES * N_TURNS_F * mlt * 1e-3
    a_wire = A_COIL_F * FILL_F / N_TURNS_F
    return rho_cu(temp_c) * length / a_wire


def pm_volume_mm3():
    """Total end-ring magnet volume (items 11, 12)."""
    area = sum(annulus_area(a, b) for a, b in CORE_SECTIONS) * PM_ARC_RATIO
    return 2 * area * PM_T


def rim_pm_volume_mm3():
    fo = RIM_PM_SEGMENTS * RIM_PM_ARC_DEG / 360.0
    fi = RIM_PM_SEGMENTS * RIM_PM_ARC_I_DEG / 360.0
    vo = annulus_area(*R_RIM_PM_O) * fo * RIM_PM_AXIAL * N_STATOR_DISCS
    vi = annulus_area(*R_RIM_PM_I) * fi * RIM_PM_AXIAL * N_ROTOR_EM_DISCS
    return vo + vi


def check():
    """Geometric sanity checks; raises AssertionError on an inconsistent set."""
    assert RAIL_AXIAL_CLEAR < AIRGAP, "railing must touch before the pole faces"
    assert R_MID_RING_S[1] > R_MID_RING_S[0], "stator loops collide at mid radius"
    assert R_MID_RING_R[1] > R_MID_RING_R[0], "rotor loops collide at mid radius"
    assert core_arc_width(R_CORE_IN_I, N_SLOTS, SLOT_W_S) > 5.0
    assert core_arc_width(R_CORE_IN_I, N_POLES, SLOT_W_R) > 5.0
    assert R_SHUB_O <= R_CORE_IN_I - COIL_W_S
    assert R_ORAIL_I > R_SRIM_O and R_IRAIL_O < R_RRIM_I
    assert R_ORAIL_LIP_I > R_SRIM_I and R_IRAIL_LIP_O < R_RRIM_O
    assert R_RIM_PM_O[1] < R_DRUM_I and R_RIM_PM_I[0] > R_AXLE_O
    assert BRG_OD / 2 < R_BACK_IRON_I


def summary():
    check()
    rf, rs = field_resistance(), stator_phase_resistance()
    lines = [
        "Axial Harman BLDC v1 -- parameter summary",
        f"  topology          : {N_SLOTS} slots / {N_POLES} poles, "
        f"{N_STATOR_DISCS} stator + {N_ROTOR_EM_DISCS} wound rotor discs, outer rotor",
        f"  envelope          : drum OD {2 * R_DRUM_O:.0f} mm x {Z_DRUM_1 - Z_DRUM_0:.1f} mm "
        f"(active stack {L_STACK:.1f} mm)",
        f"  active annulus    : R {R_CORE_IN_I:.0f}-{R_CORE_OUT_O:.0f} mm in two loops, "
        f"air gap {AIRGAP} mm x 6",
        f"  end-ring magnets  : {pm_volume_mm3() / 1e3:.1f} cm^3 "
        f"({pm_volume_mm3() * 1e-9 * DENSITY['ndfeb']:.2f} kg), "
        f"rim magnets {rim_pm_volume_mm3() / 1e3:.1f} cm^3",
        f"  stator winding    : {N_TURNS_S} turns/loop, {COILS_PER_PHASE} petals/phase in series, "
        f"R_ph = {rs * 1e3:.1f} mohm @ {T_WINDING_C:.0f} C",
        f"  stator current    : {I_RATED_RMS:.1f} A rms rated ({J_S_RATED / 1e6:.0f} A/mm^2), "
        f"{I_PEAK_RMS:.1f} A rms peak",
        f"  rotor field       : {N_TURNS_F} turns/loop, R_f = {rf:.2f} ohm, "
        f"{I_FIELD_RATED:.0f} A -> {I_FIELD_RATED ** 2 * rf:.0f} W "
        f"({J_F_RATED / 1e6:.1f} A/mm^2), boost {I_FIELD_BOOST:.0f} A -> "
        f"{I_FIELD_BOOST ** 2 * rf:.0f} W",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    print(summary())
    for name, kind, z0, z1 in stack():
        print(f"    {name:12s} {kind:9s} z = {z0:7.2f} .. {z1:7.2f}")
