"""
Axial Harman BLDC motor (sketch 2) -- p5 = winner of the multi-topology sweep
(candidate A23: 24 slots / 20 poles, 0.5 mm gaps, 1.5 mm magnets, 5 mm back
iron, active radius 44-82 mm; 02_femm/sweep_results.csv).  Pass 3 is archived in 01_specs/archive/.

SINGLE SOURCE OF TRUTH: the FEMM scripts (02_femm/) and CadQuery scripts
(03_cad_renders/) import everything from here.  The v1 baseline is archived
in 02_femm/v1_baseline/params_v1.py.

Units:  all lengths in millimetres, angles in degrees,
        electrical / magnetic / material values in SI.

Architecture (confirmed by the user after v1)
---------------------------------------------
* Fixed central hollow axle carries the STATOR comb: three yokeless discs
  (sketch items 1, 3, 5; item 10 is the lower half of stator disc 1).
* Rotating outer drum carries the ROTOR comb: two wound-field discs
  (items 2, 4) fed with DC through an inductive (wireless) coupler, plus
  thin permanent-magnet rings on the two drum end caps (items 11, 12).
* Flux runs axially straight through all five electromagnet layers and
  closes only in the two end-cap back irons (no yokes in between).
* Every disc tip runs on a ring of non-magnetic balls inside a U-channel
  protective railing (items 13-17).  Rim magnets removed in Pass 2.

Pass 2 changes vs v1 (goal: cut mass, remove back-iron saturation, keep
~14.5 N*m rated / ~33 N*m peak):
* single-loop petals (one coil over the full radial span) instead of two loops
* 18-slot / 16-pole (was 12 / 10): shorter pole pitch -> thinner back iron
* thinner coils, shorter stator and rotor discs, thinner magnets at the
  same magnet mass, trimmed drum / axle / end caps / flange
* parallel-path stator winding keeps v1 phase current and voltage

Pass 2 result (2026-11-28): assembly mass 15.67 kg (v1 24.2); full FEMM run
14.3 N*m rated, 4.4 % ripple, 31.2 N*m peak.

Pass 3 changes (2026-11-28): rotor poles waisted 30 % behind 1.5 mm shoes
(stator waisting rejected: stator faces exceed 1.65 T); laminated
(tape-wound M-19) back irons cut to 8 mm; magnets in 4 segments per pole;
FEMM model fixes (split rotor coils now keep their current density;
gap-line stress integral evaluated in 10 mm segments).
Pass 3 result: 14.72 kg; 14.2 N*m rated, 3.8 % ripple, 30.8 N*m peak; all
iron <= 1.62 T at peak; 92.4 % efficiency at 1500 rpm (copper + iron +
magnet losses) -- see 02_femm/results_p3.json.

Axial coordinate z = 0 is the outer face of back-iron A (IPT / mount side).
"""
import math

MU0 = 4e-7 * math.pi
DESIGN_TAG = "p5"            # suffix of the FEMM result / plot files

# --------------------------------------------------------------------------
# 1. Topology
# --------------------------------------------------------------------------
N_PHASES = 3
N_SLOTS = 24                 # stator petals (teeth) per stator disc
N_POLES = 20                 # rotor poles per rotor disc / PM ring
POLE_PAIRS = N_POLES // 2
N_STATOR_DISCS = 3           # sketch items 1, 3, 5
N_ROTOR_EM_DISCS = 2         # sketch items 2, 4


SIX_PHASE = False            # Pass 8 concept: dual three-phase (two winding sets)
SIX_PHASE_OFFSET = 15.0      # deg el.: belt grid offset (24/20 coil EMFs sit at 15 + 30 m)


def winding_sequence(n_slots=N_SLOTS, pole_pairs=POLE_PAIRS):
    """Phase and polarity of the coil on each stator tooth (star of slots).

    Tooth k is centred at (k + 0.5) * 360/n_slots mechanical degrees; its coil
    EMF lies at pole_pairs times that angle (electrical).  Each coil goes to
    the nearest of the six phase-belt directions A+, C-, B+, A-, C+, B-.
    """
    if SIX_PHASE:
        # dual three-phase: 12 belts every 30 deg el. starting at SIX_PHASE_OFFSET;
        # set 2 (U, V, W) is set 1 shifted +30 deg el.
        belts = ["A+", "U+", "C-", "W-", "B+", "V+", "A-", "U-", "C+", "W+", "B-", "V-"]
        return [belts[int(round(((pole_pairs * (k + 0.5) * 360.0 / n_slots) - SIX_PHASE_OFFSET)
                                % 360.0 / 30.0)) % 12] for k in range(n_slots)]
    belts = ["A+", "C-", "B+", "A-", "C+", "B-"]          # every 60 deg el.
    seq = []
    for k in range(n_slots):
        a = (pole_pairs * (k + 0.5) * 360.0 / n_slots) % 360.0
        seq.append(belts[int(round(a / 60.0)) % 6])
    return seq


WINDING_SEQ = winding_sequence()
# Rotor pole j is centred at THETA_ROTOR + (j + 0.5) * 360/N_POLES degrees and
# is magnetised along +z for even j, -z for odd j (PM rings and field coils).

# --------------------------------------------------------------------------
# 2. Active radial layout (mm) -- single-loop petals
# --------------------------------------------------------------------------
R_CORE_I = 44.0              # petal core inner radius (p3: 38; 24/20 needs room)
R_CORE_O = 82.0              # petal core outer radius
CORE_SECTIONS = [(R_CORE_I, R_CORE_O)]
R_ACTIVE_MEAN = 0.5 * (R_CORE_I + R_CORE_O)
N_FEMM_SLICES = 3            # radial strips solved in FEMM (quasi-3D)

# Stator petals
COIL_W_S = 3.5               # coil bundle width around each stator core
SLOT_WEB = 0.8               # carrier web between neighbouring coil sides
SLOT_W_S = 2 * COIL_W_S + SLOT_WEB          # parallel-sided slot width
# Rotor petals
COIL_W_R = 3.5               # field coil bundle width (p3: 4.5)
SLOT_W_R = 2 * COIL_W_R + SLOT_WEB

# --------------------------------------------------------------------------
# 3. Axial layout (mm)
# --------------------------------------------------------------------------
AIRGAP = 0.5                 # every one of the 6 running gaps (p3: 0.8)
BACK_IRON_T = 6.0            # flux-return ring in each end cap (v1: 11, p2: 9.5, p3: 8); 5 mm gave 1.78 T in the outer slice
PM_T = 1.45                  # end-ring magnet thickness (items 11, 12) (v1: 2.5, p3: 2.0)
L_STATOR = 20.0              # stator disc (core) axial length (v1: 22)
L_ROTOR = 10.0               # rotor EM disc (core) axial length (v1: 24)
# Waisted cores (Pass 3): a core keeps its full width in a T_SHOE-thick
# "shoe" at each air-gap face; in between, the body is narrower
# (circumferentially only -- radially stacked laminations) by the fraction
# WAIST_FRAC, and the coil hugs the body under the shoe overhang.
# Pass 3 finding: stator waisting pushes the stator faces to 1.9-2.1 T at
# peak current (the stator faces are at 1.62 T unwaisted), so only the
# under-used rotor poles are waisted.
COIL_AX_MARGIN_S = 1.0       # stator coil sits this far inside each disc face
COIL_AX_MARGIN_R = 1.5       # rotor field coil (room for the 1.5 mm rotor shoes)
T_SHOE_S = 1.0               # axial shoe thickness, <= the matching coil margin
T_SHOE_R = 1.5
WAIST_FRAC_S = 0.0           # stator tooth body width = (1 - frac) x face width
WAIST_FRAC_R = 0.30          # rotor pole body width
L_COIL_S = L_STATOR - 2 * COIL_AX_MARGIN_S
L_COIL_R = L_ROTOR - 2 * COIL_AX_MARGIN_R

PM_ARC_RATIO = 0.75          # magnet arc / pole pitch
R_BACK_IRON_I = 43.0
R_BACK_IRON_O = 83.0
PM_MASS_BUDGET_KG = 0.38     # v1 end-ring magnet mass, not to be exceeded


PM_HALBACH = False           # True: end rings are Halbach arrays (self-shielding,
                             # no back iron needed; set BACK_IRON_T = 0)
ROTOR_PM_T = 0.0             # Pass 8 concept: magnets on the rotor-disc faces (0 = none)
HALBACH_SEGMENTS = 4         # Halbach pieces per pole pitch (45 deg magnetisation steps)
HALBACH_SENSE = -1           # rotation sense that puts the strong side towards the stack


def stack():
    """Ordered axial stack: list of (name, kind, z0, z1).

    kind: 'back_iron' | 'pm' | 'gap' | 'stator' | 'rotor'
    N_STATOR_DISCS stator discs alternate with N_STATOR_DISCS - 1 rotor EM
    discs (the sketch has 3 + 2: items 1-5); a back iron is present only if
    BACK_IRON_T > 0.
    """
    seq = [("back_iron_A", "back_iron", BACK_IRON_T), ("pm_A", "pm", PM_T)]   # item 11
    n_layers = 2 * N_STATOR_DISCS - 1
    for i in range(n_layers):
        seq.append((f"gap{i + 1}", "gap", AIRGAP))
        if i % 2 == 0:
            seq.append((f"stator_{i + 1}", "stator", L_STATOR))   # items 1, 3, 5 (10 = lower half of 1)
        else:
            # Pass 8 concept: thin magnets on both faces of every rotor EM disc
            seq.append((f"pm_r{i + 1}a", "pm", ROTOR_PM_T))
            seq.append((f"rotor_{i + 1}", "rotor", L_ROTOR))      # items 2, 4
            seq.append((f"pm_r{i + 1}b", "pm", ROTOR_PM_T))
    seq += [(f"gap{n_layers + 1}", "gap", AIRGAP), ("pm_B", "pm", PM_T),   # item 12
            ("back_iron_B", "back_iron", BACK_IRON_T)]
    seq = [s for s in seq if s[2] > 0]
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
R_AXLE_BORE = 10.0           # v1: 6.0
Z_AXLE_0 = -34.0             # v1: -48
Z_AXLE_1 = L_STACK + 12.0    # v1: L + 45

# Stator disc carrier (glass-fibre composite, potted with the coils)
R_SHUB_O = 34.0                              # hub on the axle
# Thermal fix (02_femm/thermal_network.py, "improved"): the G10 hub / flange block
# the heat path.  "alu": aluminium hub spider under the stator coils' inner end
# turns (to the axle) and aluminium flange ring outside the field coils' outer
# end turns (to the drum), each behind a POTTING_GAP of filled epoxy.
STATOR_HUB_MAT = "g10"       # "g10" | "alu"
ROTOR_FLANGE_MAT = "g10"     # "g10" | "alu"
POTTING_GAP = 0.5            # mm filled epoxy between end turns and the aluminium
HUB_SPOKES = 8               # spider spokes
HUB_SOLID_FRAC = 0.6         # solid fraction of the spoke zone (thermal model value)
HUB_BOSS_T = 10.0            # solid boss ring on the axle (holds the coolant grooves)
HUB_RING_T = 4.0             # solid ring under the end turns
HUB_COOLANT = False          # water-glycol grooves in the hub bore (ev1)
COOLANT_GROOVES = 2          # per stator hub
COOLANT_GROOVE_W = 5.0       # axial width (6 -> 5 mm to make room for the seal glands)
COOLANT_GROOVE_D = 4.0       # radial depth
COOLANT_PORT_D = 4.0         # radial feed / return holes through the axle wall
# O-ring rod seals in the hub bore, one each side of every coolant groove (the
# middle one is shared): AS568 1.78 mm cross-section, EPDM (water-glycol),
# static radial gland per the Parker O-ring handbook: 2.4 mm wide, 1.32 mm deep
# -> 26 % squeeze, 78 % gland fill
ORING_CS = 1.78
ORING_GLAND_W = 2.4
ORING_GLAND_D = 1.32
ORING_MIN_LAND = 1.0         # aluminium land between neighbouring grooves

# Rotating drum
R_DRUM_I = 93.0
R_DRUM_O = 96.0              # 3 mm wall (v1: 5 mm, OD 210)
END_CAP_T = 3.5              # aluminium plate outside each back iron (v1: 5)
Z_DRUM_0 = -END_CAP_T
Z_DRUM_1 = L_STACK + END_CAP_T

# Main bearings (6906 / 61906 size, hybrid ceramic: non-magnetic Si3N4 balls)
BRG_ID = 30.0
BRG_OD = 47.0
BRG_W = 7.0                  # 61906 thin-section (p5: thinner back iron shortened the stack)
BRG_BALL_D = 4.5
BRG_N_BALLS = 14
BRG_RACE_T = 2.5             # race thickness drawn in the CAD
BRG_NAME = "61906"
BRG_PRELOAD_N = 0.0          # required axial preload (02_femm/structural.json: housing)
BRG_STATOR_CLEAR = 1.0       # bearing face to the first stator disc
BRG_BOSS_WALL = 2.0          # end-cap boss wall around a bearing wider than the cap
Z_BRG_A = (Z_DRUM_0 + 1.5, Z_DRUM_0 + 1.5 + BRG_W)
Z_BRG_B = (Z_DRUM_1 - 1.5 - BRG_W, Z_DRUM_1 - 1.5)

# Tip modules: balls + protective railing (sketch items 13-17)
BALL_D = 4.0                 # Si3N4 tip balls
TIP_BALLS = True             # False (A2-S HVAC / S-series): no tip balls; lips + PEEK pads stay as fault-only stops
# Finned axle heatsink on the non-drive (mount) end + Ø14 copper-water heat pipe in the axle bore
# (02_femm/axle_heatsink.py); HS_N_FINS = 0: none
HS_N_FINS = 0
HS_FIN_D = 170.0
HS_FIN_T = 1.5
HS_PITCH = 7.0
HS_BASE_T = 6.0
HS_PIPE_D = 14.0
CARRIER_WEBS = "rim_hub"     # "rim_hub": G10 webs join rim and hub | "hub_only": webs grow from the hub and stop
                             # CARRIER_WEB_GAP short of the rim (hub-anchored webs)
CARRIER_WEB_GAP = 1.0        # mm potting gap between web tip and rim (hub_only)
CARRIER_MAT = "G10 glass-cloth/epoxy laminate"   # option: non-laminated cast / moulded carrier
ROTOR_CARRIER_MAT = "G10 glass-cloth/epoxy laminate"
POTTING_CURE = "not fixed"   # option: room-temperature cure (< 50 C)
GROOVE_DEPTH = 1.2           # ball groove depth in each rail
RAIL_LIP_T = 2.6             # axial thickness of each railing lip
RAIL_AXIAL_CLEAR = 0.3       # lip-to-disc clearance; must stay < AIRGAP
RAIL_RADIAL_CLEAR = 0.6
# -- outer modules: stator disc tips against the drum (items 13, 15, 17)
R_SRIM_I = R_CORE_O + COIL_W_S               # stator rim ring starts here
R_SRIM_O = 89.0
R_BALL_O = R_SRIM_O + BALL_D / 2 - GROOVE_DEPTH      # ball pitch radius
R_ORAIL_I = R_BALL_O + BALL_D / 2 - GROOVE_DEPTH     # drum rail bore
R_ORAIL_LIP_I = 87.0
N_BALLS_O = 44
# -- inner modules: rotor disc tips against the axle (items 14, 16)
R_RRIM_O = R_CORE_I - COIL_W_R               # rotor inner rim ring ends here
R_RRIM_I = 28.0
R_BALL_I = R_RRIM_I - BALL_D / 2 + GROOVE_DEPTH
R_IRAIL_O = R_BALL_I - BALL_D / 2 + GROOVE_DEPTH     # axle rail OD
R_IRAIL_LIP_O = 31.0
N_BALLS_I = 24
# Structural fix (02_femm/structural_check.py): a disc pushed onto its end stop
# overloads the tip balls (245-512 MPa Hertz on PEEK).  Flat PEEK thrust pads in
# the railing lips are the hard axial stops; the disc-side ball track is flat
# with BALL_AX_FLOAT each way, so the balls only guide radially.
THRUST_PADS = False
N_THRUST_PADS = 6            # per lip face
THRUST_PAD_AREA = 40.0       # mm^2 each
THRUST_PAD_T = 1.0           # pad thickness (pocketed in the lip)
THRUST_PAD_CLEAR = 0.15      # pad-to-disc running clearance (< BALL_AX_FLOAT < AIRGAP)
BALL_AX_FLOAT = 0.3          # axial freedom of the balls in the disc-side track

# Inductive power transfer (IPT) coupler for the rotor field -- sits between
# the fixed mount flange and the outer face of drum end cap A
R_IPT_COIL = (45.0, 75.0)
R_IPT_FERRITE = (42.0, 78.0)
IPT_COIL_T = 2.0
IPT_FERRITE_T = 2.0
IPT_GAP = 2.0
R_RECT_PCB = (26.0, 40.0)    # rotor-side rectifier board
R_ROTOR_DRIVER_PCB = (26.0, 40.0)  # rotor-side H-bridge board (switched rotor coils)
ROTOR_PCB_T = 1.6

# Optical sync link (Pass 4): stator and rotor commutation coordinated by an
# on-axis infrared link at the free end of the hollow axle (side B).  The
# stationary transceiver sits in the axle bore, the rotating one in a cap on
# the output flange, OPT_GAP apart on the axis -- alignment is independent of
# rotation, so no rotary-joint optics are needed.
OPT_GAP = 3.0                # mm, axial free-space gap between transceivers
OPT_STATOR_TX_R = 8.0        # stationary transceiver radius (inside the axle bore)
OPT_STATOR_TX_L = 7.0
OPT_ROTOR_PCB_R = 12.0       # rotating transceiver board
OPT_CAP_R = (30.0, 32.0)     # rotating cup wall, sits on the output flange
OPT_CAP_T = 2.0              # cup end-plate thickness
OPT_LATENCY_MAX = 1e-6       # s, IR link latency budget
OPT_TIMING_MAX = 14e-6       # s, = 1 deg electrical at 200 Hz (1500 rpm)
OPT_UPDATE_RATE = 10e3       # Hz, position / command frames
# Fixed mount flange (the stepped block on the left of the sketch)
R_FLANGE_O = 82.0
FLANGE_T = 4.0               # v1: 6
R_FLANGE_HUB = 24.0
FLANGE_HUB_L = 14.0          # v1: 18
# Output flange on end cap B (drum is the mechanical output)
R_OUT_FLANGE = (30.0, 46.0)
OUT_FLANGE_T = 5.0

# --------------------------------------------------------------------------
# 5. Electrical (SI)
# --------------------------------------------------------------------------
V_DC = 48.0                  # stator inverter bus [V]
# Stator: N_TURNS_S turns per petal coil.  Per phase: 6 petals per disc x 3
# discs = 18 coils, connected as PARALLEL_PATHS parallel paths of 9 coils
# (one per machine symmetry half), star connected.
N_TURNS_S = 5
PARALLEL_PATHS = 2
COILS_PER_PHASE = (N_SLOTS // N_PHASES) * N_STATOR_DISCS
COILS_PER_PATH = COILS_PER_PHASE // PARALLEL_PATHS
FILL_S = 0.50                # copper fill of the stator coil window
J_S_RATED = 5.0e6            # A/m^2 rms, continuous (air cooled)
J_S_PEAK = 10.0e6            # A/m^2 rms, short-time
A_COIL_S = COIL_W_S * L_COIL_S * 1e-6        # coil-side window [m^2]
I_RATED_RMS = PARALLEL_PATHS * J_S_RATED * A_COIL_S * FILL_S / N_TURNS_S   # phase
I_PEAK_RMS = PARALLEL_PATHS * J_S_PEAK * A_COIL_S * FILL_S / N_TURNS_S
SPEED_RATED_RPM = 1500.0

# Rotor field: N_TURNS_F turns per rotor petal coil, all 32 coils in series,
# DC from the IPT rectifier.
ROTOR_FIELD = True           # False (A2-S): plain iron rotor poles -- no field coils, no IPT
                             # link, no rotor electronics; the stator alone is switched
N_TURNS_F = 16              # p5: 3.5 x 7 mm field coil at 4.8 A/mm^2 (Pass 3: 21)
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
IPT_P_PEAK = 250.0           # W during field boost (v1: 350)
IPT_V_ROTOR_BUS = (24.0, 24.0)   # V, rotor DC bus (min, max) -- scheduled with field current
# Stator inverter (02_femm/inverter_design.py)
INVERTER_DEVICE = "Si 100 V"
INVERTER_F_SW = 20e3         # Hz
SP_CHANGEOVER = "contactor, switched at zero current"   # series / parallel coil changeover

# --------------------------------------------------------------------------
# 6. Materials
# --------------------------------------------------------------------------
# Names in the FEMM 5.0 material library
MAT_CORE = "M-19 14 mil"                # stator teeth and rotor pole cores
MAT_BACK_IRON = "1018 Steel (hot rolled)"
MAT_PM = "N42"               # FEMM library material (20 C); N42SH has the same Br / Hc at 20 C
PM_GRADE = "N42"             # ordered grade: "N42" (80 C max) | "N42SH" (150 C max)
PM_T_MAX_C = {"N42": 80.0, "N42SH": 150.0, "N42UH": 180.0, "N40EH": 200.0, "N35AH": 220.0}
# custom FEMM magnet materials (typical datasheet Br [T], Hcj [kA/m] at 20 C, recoil mu_r)
PM_CUSTOM = {"N40EH": dict(br=1.25, hcj=2388.0, mu=1.05), "N42UH": dict(br=1.29, hcj=1990.0, mu=1.05)}
MAT_COIL = "Copper"
MAT_AIR = "Air"
PM_BR = 1.30                 # T (N42, 20 C)
PM_HC = 955e3                # A/m
RHO_CU_20C = 1.72e-8         # ohm*m
ALPHA_CU = 0.0039            # 1/K
T_WINDING_C = 85.0           # assumed operating winding temperature
B_IRON_LIMIT = 1.65          # T, Pass 2 ceiling for every iron part at peak
# Loss model inputs (02_femm/iron_loss.py has the M-19 loss data and source)
# Pass 3 finding: the 18-slot / 16-pole winding's asynchronous harmonics put
# ~85 W (flux-driven estimate) into solid 1018 back irons vs 0.5 W laminated,
# and ~180 W into one-piece magnets vs 11 W in 4 pieces, at 1500 rpm.
BACK_IRON_LAMINATED = True   # False: solid 1018 rings; True: tape-wound M-19 strip
BACK_IRON_SIGMA = 1.0 / 1.59e-7   # S/m, 1018 steel
BACK_IRON_MU_R_AC = 200.0    # incremental relative permeability for ripple fields
PM_SEGMENTS = 4              # circumferential pieces per magnet pole (eddy loss ~ 1/N^2)
PM_SEGMENT_GAP = 0.1         # mm glue line between magnet segments
DENSITY = {                  # kg/m^3
    "steel": 7650.0, "ndfeb": 7500.0, "copper": 8960.0,
    "aluminium": 2700.0, "composite": 1900.0, "si3n4": 3200.0, "epdm": 1150.0,
}
MATERIALS = {
    "cores": "M-19 0.35 mm lamination",
    "back_iron": "tape-wound M-19 strip, 0.36 mm (spiral-wound ring)",
    "magnets": "NdFeB N42, 4 bonded segments per pole",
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


def femm_slices():
    """[(mean radius, radial depth)] of the radial strips solved in FEMM."""
    out = []
    for a, b in CORE_SECTIONS:
        d = (b - a) / N_FEMM_SLICES
        out += [(a + (k + 0.5) * d, d) for k in range(N_FEMM_SLICES)]
    return out


def annulus_area(a, b):
    return math.pi * (b * b - a * a)


def rho_cu(temp_c=T_WINDING_C):
    return RHO_CU_20C * (1 + ALPHA_CU * (temp_c - 20.0))


def mean_turn_length(n, slot_w, coil_w, waist_frac=0.0):
    """Mean turn length [mm] of a petal coil wound on the core body."""
    mlt = 0.0
    for a, b in CORE_SECTIONS:
        w = core_arc_width(0.5 * (a + b), n, slot_w) * (1 - waist_frac)
        mlt += 2 * (w + (b - a)) + math.pi * coil_w
    return mlt


def core_volume_mm3(n, slot_w, waist_frac, length, shoe, r_range=None):
    """Iron volume of one disc's n cores (shoes + waisted body), optionally
    only between radii r_range = (r0, r1)."""
    vol = 0.0
    for a, b in CORE_SECTIONS:
        lo, hi = (a, b) if r_range is None else (max(a, r_range[0]), min(b, r_range[1]))
        steps = max(1, int(10 * (hi - lo)))
        dr = (hi - lo) / steps
        area = sum(core_arc_width(lo + (k + 0.5) * dr, n, slot_w) * dr for k in range(steps))
        vol += n * area * (2 * shoe + (length - 2 * shoe) * (1 - waist_frac))
    return vol


def stator_phase_resistance(temp_c=T_WINDING_C):
    mlt = mean_turn_length(N_SLOTS, SLOT_W_S, COIL_W_S, WAIST_FRAC_S)
    length = COILS_PER_PATH * N_TURNS_S * mlt * 1e-3
    a_wire = A_COIL_S * FILL_S / N_TURNS_S
    return rho_cu(temp_c) * length / a_wire / PARALLEL_PATHS


def field_resistance(temp_c=T_WINDING_C):
    mlt = mean_turn_length(N_POLES, SLOT_W_R, COIL_W_R, WAIST_FRAC_R)
    length = N_ROTOR_EM_DISCS * N_POLES * N_TURNS_F * mlt * 1e-3
    a_wire = A_COIL_F * FILL_F / N_TURNS_F
    return rho_cu(temp_c) * length / a_wire


def pm_volume_mm3():
    """Total end-ring magnet volume (items 11, 12)."""
    cover = 1.0 if PM_HALBACH else PM_ARC_RATIO
    area = sum(annulus_area(a, b) for a, b in CORE_SECTIONS) * cover
    return area * sum(z1 - z0 for _, z0, z1 in layers("pm"))


def pm_mass_kg():
    return pm_volume_mm3() * 1e-9 * DENSITY["ndfeb"]


def check():
    """Geometric sanity checks; raises AssertionError on an inconsistent set."""
    assert RAIL_AXIAL_CLEAR < AIRGAP, "railing must touch before the pole faces"
    assert pm_mass_kg() <= PM_MASS_BUDGET_KG + 1e-9, "magnet budget exceeded"
    # 24 slots with parallel-sided slots: narrowest tooth 3.7 mm at R_CORE_I = 44
    assert core_arc_width(R_CORE_I, N_SLOTS, SLOT_W_S) > 3.5
    assert core_arc_width(R_CORE_I, N_POLES, SLOT_W_R) > 5.0
    assert R_SHUB_O <= R_CORE_I - COIL_W_S
    assert R_ORAIL_I > R_SRIM_O and R_IRAIL_O < R_RRIM_I
    assert R_ORAIL_LIP_I > R_SRIM_I and R_IRAIL_LIP_O < R_RRIM_O
    assert R_ORAIL_I < R_DRUM_I and R_IRAIL_O > R_AXLE_O
    assert BRG_OD / 2 < R_BACK_IRON_I and BRG_ID / 2 >= R_AXLE_O
    assert R_AXLE_BORE < R_AXLE_O
    if THRUST_PADS:
        assert 0 < THRUST_PAD_CLEAR < BALL_AX_FLOAT <= RAIL_AXIAL_CLEAR < AIRGAP
        assert THRUST_PAD_T < RAIL_LIP_T
    if STATOR_HUB_MAT == "alu":
        assert R_AXLE_O + HUB_BOSS_T < R_CORE_I - COIL_W_S - POTTING_GAP - HUB_RING_T
    if HUB_COOLANT:
        assert STATOR_HUB_MAT == "alu" and COOLANT_GROOVE_D < HUB_BOSS_T - 3.0
        assert coolant_land() >= ORING_MIN_LAND, "seal glands + coolant grooves do not fit the hub"
        squeeze = 1 - ORING_GLAND_D / ORING_CS
        fill = math.pi / 4 * ORING_CS ** 2 / (ORING_GLAND_W * ORING_GLAND_D)
        assert 0.15 <= squeeze <= 0.30 and fill <= 0.85, "O-ring gland outside static-seal practice"
    assert R_BACK_IRON_I <= R_CORE_I and R_BACK_IRON_O >= R_CORE_O
    assert R_BACK_IRON_O < R_DRUM_I
    assert 0 < T_SHOE_S <= COIL_AX_MARGIN_S and 0 < T_SHOE_R <= COIL_AX_MARGIN_R
    for frac, n, sw, cw in ((WAIST_FRAC_S, N_SLOTS, SLOT_W_S, COIL_W_S),
                            (WAIST_FRAC_R, N_POLES, SLOT_W_R, COIL_W_R)):
        w_max = core_arc_width(CORE_SECTIONS[-1][1], n, sw)
        assert 0 <= frac < 0.6 and frac * w_max / 2 < cw, "shoe overhang wider than the coil"
        assert core_arc_width(CORE_SECTIONS[0][0], n, sw) * (1 - frac) > 3.5, "core body too thin"
    assert Z_BRG_A[1] < layers("stator")[0][1], "bearing A runs into stator 1"
    assert N_SLOTS % N_PHASES == 0 and COILS_PER_PHASE % PARALLEL_PATHS == 0
    assert math.gcd(N_SLOTS, POLE_PAIRS) % PARALLEL_PATHS == 0 or PARALLEL_PATHS == 1
    for ph in ("ABCUVW" if SIX_PHASE else "ABC"):      # balanced winding
        assert sum(s[0] == ph for s in WINDING_SEQ) == N_SLOTS // (6 if SIX_PHASE else N_PHASES)


def _coolant_items():
    items = []
    for _ in range(COOLANT_GROOVES):
        items += [("seal", ORING_GLAND_W), ("coolant", COOLANT_GROOVE_W)]
    return items + [("seal", ORING_GLAND_W)]


def coolant_land():
    """Equal aluminium land between the hub ends and every groove [mm]."""
    items = _coolant_items()
    return (L_STATOR - sum(w for _, w in items)) / (len(items) + 1)


def coolant_layout(z0, z1):
    """[(kind, z_centre, width)] of the seal glands and coolant grooves in one
    stator hub bore (z0..z1), seal / groove / seal / groove / seal."""
    land, z, out = (z1 - z0 - sum(w for _, w in _coolant_items())) / (len(_coolant_items()) + 1), z0, []
    for kind, w in _coolant_items():
        z += land
        out.append((kind, z + 0.5 * w, w))
        z += w
    return out


def summary():
    check()
    rf, rs = field_resistance(), stator_phase_resistance()
    lines = [
        f"Axial Harman BLDC ({DESIGN_TAG}) -- parameter summary",
        f"  topology          : {N_SLOTS} slots / {N_POLES} poles, single-loop petals, "
        f"{N_STATOR_DISCS} stator + {N_ROTOR_EM_DISCS} wound rotor discs, outer rotor",
        f"  winding           : {' '.join(WINDING_SEQ)}",
        f"  envelope          : drum OD {2 * R_DRUM_O:.0f} mm x {Z_DRUM_1 - Z_DRUM_0:.1f} mm "
        f"(active stack {L_STACK:.1f} mm)",
        f"  active annulus    : R {R_CORE_I:.0f}-{R_CORE_O:.0f} mm, air gap {AIRGAP} mm x 6",
        f"  end-ring magnets  : {pm_volume_mm3() / 1e3:.1f} cm^3 ({pm_mass_kg():.3f} kg, "
        f"budget {PM_MASS_BUDGET_KG} kg)",
        f"  stator winding    : {N_TURNS_S} turns/coil, {COILS_PER_PHASE} coils/phase as "
        f"{PARALLEL_PATHS} x {COILS_PER_PATH} in series, R_ph = {rs * 1e3:.1f} mohm @ {T_WINDING_C:.0f} C",
        f"  stator current    : {I_RATED_RMS:.1f} A rms rated ({J_S_RATED / 1e6:.0f} A/mm^2), "
        f"{I_PEAK_RMS:.1f} A rms peak",
        f"  rotor field       : none (plain iron rotor poles)" if not ROTOR_FIELD else
        f"  rotor field       : {N_TURNS_F} turns/coil, R_f = {rf:.2f} ohm, "
        f"{I_FIELD_RATED:.0f} A -> {I_FIELD_RATED ** 2 * rf:.0f} W "
        f"({J_F_RATED / 1e6:.1f} A/mm^2), boost {I_FIELD_BOOST:.0f} A -> "
        f"{I_FIELD_BOOST ** 2 * rf:.0f} W",
    ]
    lines[1] = lines[1].replace(f"{N_ROTOR_EM_DISCS} wound rotor", f"{N_ROTOR_EM_DISCS} "
                                + ("wound" if ROTOR_FIELD else "iron-pole") + " rotor")
    return "\n".join(lines).replace("x 6", f"x {len(layers('gap'))}")


# --------------------------------------------------------------------------
# 8. Design registry (Pass 6): MOTOR_DESIGN=<tag> applies 01_specs/designs.py
# overrides on top of the p5 values above and re-derives every dependent value.
# --------------------------------------------------------------------------
_BASE_R_CORE_O = R_CORE_O
_OUTER = {k: globals()[k] for k in ("R_DRUM_I", "R_DRUM_O", "R_BACK_IRON_O", "R_SRIM_O",
                                     "R_ORAIL_LIP_I", "R_FLANGE_O")}


def rederive():
    """Recompute every derived value after inputs were overridden."""
    g = globals()
    g["POLE_PAIRS"] = N_POLES // 2
    g["N_ROTOR_EM_DISCS"] = N_STATOR_DISCS - 1
    g["WINDING_SEQ"] = winding_sequence(N_SLOTS, N_POLES // 2)
    d_r = R_CORE_O - _BASE_R_CORE_O                    # outer structure follows the core
    for k, v in _OUTER.items():
        g[k] = v + d_r
    g["CORE_SECTIONS"] = [(R_CORE_I, R_CORE_O)]
    g["R_ACTIVE_MEAN"] = 0.5 * (R_CORE_I + R_CORE_O)
    g["SLOT_W_S"] = 2 * COIL_W_S + SLOT_WEB
    g["SLOT_W_R"] = 2 * COIL_W_R + SLOT_WEB
    g["L_COIL_S"] = L_STATOR - 2 * COIL_AX_MARGIN_S
    g["L_COIL_R"] = L_ROTOR - 2 * COIL_AX_MARGIN_R
    g["L_STACK"] = stack()[-1][3]
    g["Z_DRUM_0"] = -END_CAP_T
    g["Z_DRUM_1"] = L_STACK + END_CAP_T
    # a bearing wider than the cap + back iron stops BRG_STATOR_CLEAR short of the
    # first stator disc and sticks out of the cap in a boss (housing.end_cap)
    st = layers("stator")
    a1 = min(Z_DRUM_0 + 1.5 + BRG_W, st[0][1] - BRG_STATOR_CLEAR)
    g["Z_BRG_A"] = (a1 - BRG_W, a1)
    g["Z_BRG_B"] = (L_STACK - a1, L_STACK - a1 + BRG_W)
    g["Z_AXLE_1"] = max(L_STACK + 12.0, Z_BRG_B[1] + 8.0)
    g["MATERIALS"] = dict(
        MATERIALS, magnets=f"NdFeB {PM_GRADE} ({PM_T_MAX_C[PM_GRADE]:.0f} C max), 4 bonded segments per pole",
        carriers="glass-fibre epoxy (G10), potted"
                 + ("; aluminium stator hub spider" if STATOR_HUB_MAT == "alu" else "")
                 + ("; aluminium rotor flange ring" if ROTOR_FLANGE_MAT == "alu" else "")
                 + ("; water-glycol grooves in the stator hubs" if HUB_COOLANT else ""),
        thrust_pads=(f"{N_THRUST_PADS} x {THRUST_PAD_AREA:.0f} mm^2 PEEK per lip face, "
                     f"{THRUST_PAD_CLEAR} mm clearance" if THRUST_PADS else "none"),
        bearings=f"{BRG_NAME} hybrid ceramic, preload >= {BRG_PRELOAD_N:.0f} N",
        rotor_discs=("wound-field poles (DC via IPT)" if ROTOR_FIELD
                     else "plain M-19 iron poles in a G10 carrier (no coils)"),
        position_sensor=("on-axis IR sync link" if ROTOR_FIELD
                         else "on-axis magnetic absolute encoder (magnet in the output cap)"))
    g["R_SRIM_I"] = R_CORE_O + COIL_W_S
    # railing lip must clear the rim's inner edge (thick coils push R_SRIM_I out)
    g["R_ORAIL_LIP_I"] = max(R_ORAIL_LIP_I, R_SRIM_I + 1.0)
    g["R_SRIM_O"] = max(R_SRIM_O, R_ORAIL_LIP_I + 2.0)
    g["R_BALL_O"] = R_SRIM_O + BALL_D / 2 - GROOVE_DEPTH
    g["R_ORAIL_I"] = R_BALL_O + BALL_D / 2 - GROOVE_DEPTH
    g["R_RRIM_O"] = R_CORE_I - COIL_W_R
    g["R_BALL_I"] = R_RRIM_I - BALL_D / 2 + GROOVE_DEPTH
    g["R_IRAIL_O"] = R_BALL_I - BALL_D / 2 + GROOVE_DEPTH
    g["PARALLEL_PATHS"] = 2 if math.gcd(N_SLOTS, N_POLES // 2) % 2 == 0 else 1
    g["COILS_PER_PHASE"] = (N_SLOTS // N_PHASES) * N_STATOR_DISCS
    g["COILS_PER_PATH"] = COILS_PER_PHASE // PARALLEL_PATHS
    g["A_COIL_S"] = COIL_W_S * L_COIL_S * 1e-6
    g["I_RATED_RMS"] = PARALLEL_PATHS * J_S_RATED * A_COIL_S * FILL_S / N_TURNS_S
    g["I_PEAK_RMS"] = PARALLEL_PATHS * J_S_PEAK * A_COIL_S * FILL_S / N_TURNS_S
    g["A_COIL_F"] = COIL_W_R * L_COIL_R * 1e-6
    g["J_F_RATED"] = I_FIELD_RATED * N_TURNS_F / (A_COIL_F * FILL_F)


def apply_design(tag):
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "designs", __import__("os").path.join(__import__("os").path.dirname(__file__), "designs.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    d = mod.DESIGNS[tag]
    g = globals()
    for k, v in d["params"].items():
        g[k] = v
    g["DESIGN_TAG"] = tag
    g["DESIGN_NAME"] = d["name"]
    rederive()


DESIGN_NAME = "p5"
if __import__("os").environ.get("MOTOR_DESIGN", "r")[0] != "r":       # axial designs (r* = radial)
    apply_design(__import__("os").environ["MOTOR_DESIGN"])


if __name__ == "__main__":
    print(summary())
    for name, kind, z0, z1 in stack():
        print(f"    {name:12s} {kind:9s} z = {z0:7.2f} .. {z1:7.2f}")
