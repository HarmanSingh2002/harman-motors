"""
Radial Harman motor (sketch 1) -- v1 parameters.

Single source of truth for the sketch-1 FEMM model (02_femm/radial_*.py) and
CAD (03_cad_renders/sketch1/).  Sketch 2 lives in params.py.
Units: mm, degrees; electrical / magnetic / material values SI.

Reading of sketch 1 (radial layers, shaft outward)
---------------------------------------------------
  item 4    Halbach magnet ring on the rotor hub ("magnets in multiple
            directions") -- self-shielding, needs no back iron
  gap 1
  items 3/5 STATOR electromagnets: yokeless radial teeth, one coil per tooth,
            cantilevered from end plate A
  gap 2
  items 2/6 ROTOR electromagnets: wound radial poles, DC field via the
            wireless (inductive) link
  items 1/7 outer magnet ring (radially magnetised, segmented)
            + laminated outer back iron, on the rotor cage
  items 8/9 small end magnets -- omitted, as the analogous sketch-2 rim
            magnets were (user decision); ball-rail protection kept.
The shaft turns in bearings in both end plates; the rotor = shaft + hub +
Halbach ring + end disc (side B) + outer cage.

Flux path: Halbach ring -> gap 1 -> stator tooth -> gap 2 -> rotor pole ->
outer magnet -> outer back iron (circumferential return) -> back.
"""
import math

DESIGN_TAG = "r1"
# Selected from 02_femm/radial_sweep.py stage 2 (best N*m/kg of 28 sized designs):
# hub R25, stator 28 mm, Halbach 5 mm + outer magnets 3 mm, straight teeth.

# --------------------------------------------------------------------------
# Topology
# --------------------------------------------------------------------------
N_PHASES = 3
N_SLOTS = 18
N_POLES = 16
POLE_PAIRS = N_POLES // 2
HALBACH_SEGMENTS = 4          # per pole (0, 90, 180, 270 deg pattern)
PM_SEGMENTS = 4               # outer magnet pieces per pole (eddy loss)


def winding_sequence(n_slots=N_SLOTS, pole_pairs=POLE_PAIRS):
    """Phase/polarity of the coil on each stator tooth (nearest phase belt)."""
    belts = ["A+", "C-", "B+", "A-", "C+", "B-"]
    return [belts[int(round((pole_pairs * (k + 0.5) * 360.0 / n_slots % 360.0) / 60.0)) % 6]
            for k in range(n_slots)]


WINDING_SEQ = winding_sequence()

# --------------------------------------------------------------------------
# Radial build (mm), shaft outward
# --------------------------------------------------------------------------
L_ACTIVE = 63.8               # axial active length (FEMM depth), sized for 14.2 N*m
R_SHAFT = 10.0
R_HUB_O = 25.0                # aluminium hub carrying the Halbach ring
T_HALBACH = 5.0               # item 4
AIRGAP = 0.8                  # both running gaps
T_STATOR = 28.0               # items 3/5 radial tooth length
T_ROTOR_EM = 8.0              # items 2/6 radial pole length
T_PM_OUT = 3.0                # items 1/7
T_BACK_IRON = 7.0             # outer back iron (laminated, tape-wound M-19)
T_CAN = 1.5                   # aluminium rotor cage shell


# Stator teeth / coils (angular, per slot pitch of 360/N_SLOTS)
TOOTH_FRAC = 0.62             # tooth body angular fraction of the slot pitch
SHOE_FRAC_S = 0.62            # face width = body width: straight teeth (overhanging
                              # shoes saturated at their roots -- sweep stage 1)
T_SHOE_S = 1.0                # radial "shoe" zone kept only as the coil end margin
WEB_DEG_S = 1.0               # carrier web between neighbouring coil sides
# (the coil sits between the shoes: coil margin = shoe thickness)
# Rotor poles / field coils
POLE_FRAC = 0.62
SHOE_FRAC_R = 0.62
T_SHOE_R = 1.0
WEB_DEG_R = 1.0
PM_ARC_RATIO = 0.85           # outer magnet arc / pole pitch
OUTER_HALBACH = False         # True: outer ring is an internal-field Halbach array
                              # (no outer back iron: set T_BACK_IRON = 0)

# --------------------------------------------------------------------------
# Electrical
# --------------------------------------------------------------------------
V_DC = 48.0
SPEED_RATED_RPM = 1500.0
N_TURNS_S = 6                 # per stator coil
PARALLEL_PATHS = 2
FILL_S = 0.50
J_S_RATED = 5.0e6             # A/m^2 rms
J_S_PEAK = 10.0e6
N_TURNS_F = 20                # per rotor field coil
FILL_F = 0.55
J_F_RATED = 4.8e6             # A/m^2 (same as sketch 2)
J_F_BOOST = 9.6e6

# --------------------------------------------------------------------------
# Structure (mm)
# --------------------------------------------------------------------------
END_TURN = 6.0                # coil overhang beyond the active length, each end
GAP_END = 2.0                 # axial clearance between rotor and stator ends
T_END_DISC = 4.0              # rotor end disc (side B), aluminium
T_END_PLATE = 4.0             # frame end plates (A, B), aluminium
T_STATOR_FLANGE = 4.0         # stator ring mounting flange (side A)
HOUSING_CLEAR, T_HOUSING = 2.0, 1.5         # stationary outer shell
BRG_ID, BRG_OD, BRG_W = 20.0, 37.0, 9.0      # 6904 hybrid ceramic
BALL_D = 3.0                  # protective ball rails at the stator-ring ends
RAIL_RADIAL_CLEAR = 0.4       # rail clearance < AIRGAP: rails touch first
R_IPT_COIL = (24.0, 46.0)     # wireless field supply, side A
IPT_COIL_T, IPT_FERRITE_T, IPT_GAP = 2.0, 2.0, 2.0

# --------------------------------------------------------------------------
# Materials
# --------------------------------------------------------------------------
MAT_CORE = "M-19 14 mil"
MAT_PM = "N42"
MAT_COIL = "Copper"
MAT_AIR = "Air"
RHO_CU_20C, ALPHA_CU, T_WINDING_C = 1.72e-8, 0.0039, 85.0
B_IRON_LIMIT = 1.65
DENSITY = {"steel": 7650.0, "ndfeb": 7500.0, "copper": 8960.0, "aluminium": 2700.0,
           "composite": 1900.0, "stainless": 7900.0, "si3n4": 3200.0}
PM_MASS_BUDGET_KG = 1.05      # sketch-1 choice: torque per kg over magnet use (sketch 2: 0.37)


# --------------------------------------------------------------------------
# Derived
# --------------------------------------------------------------------------
def rho_cu(t=T_WINDING_C):
    return RHO_CU_20C * (1 + ALPHA_CU * (t - 20.0))


def slot_angles_s():
    """Stator: (tooth body, shoe, coil side) angular widths [deg]."""
    pitch = 360.0 / N_SLOTS
    tooth = TOOTH_FRAC * pitch
    coil = 0.5 * (pitch - tooth - WEB_DEG_S)
    return tooth, SHOE_FRAC_S * pitch, coil


def slot_angles_r():
    pitch = 360.0 / N_POLES
    pole = POLE_FRAC * pitch
    coil = 0.5 * (pitch - pole - WEB_DEG_R)
    return pole, SHOE_FRAC_R * pitch, coil


def coil_side_area(r0, r1, coil_deg, margin):
    """mm^2 of one coil side (polar sector between the shoes)."""
    a, b = r0 + margin, r1 - margin
    return math.radians(coil_deg) / 2 * (b * b - a * a)


def update():
    """Recompute every derived value (call after overriding inputs)."""
    g = globals()
    g["POLE_PAIRS"] = N_POLES // 2
    g["WINDING_SEQ"] = winding_sequence(N_SLOTS, N_POLES // 2)
    g["R_HAL_I"] = R_HUB_O
    g["R_HAL_O"] = round(R_HUB_O + T_HALBACH, 6)
    g["R_ST_I"] = round(R_HAL_O + AIRGAP, 6)
    g["R_ST_O"] = round(R_ST_I + T_STATOR, 6)
    g["R_RE_I"] = round(R_ST_O + AIRGAP, 6)
    g["R_RE_O"] = round(R_RE_I + T_ROTOR_EM, 6)
    g["R_PM_I"] = R_RE_O
    g["R_PM_O"] = round(R_PM_I + T_PM_OUT, 6)
    g["R_BI_I"] = R_PM_O
    g["R_BI_O"] = round(R_BI_I + T_BACK_IRON, 6)
    g["R_CAN_O"] = round(R_BI_O + T_CAN, 6)
    g["R_HOUSING"] = (R_CAN_O + HOUSING_CLEAR, R_CAN_O + HOUSING_CLEAR + T_HOUSING)
    g["COIL_MARGIN_S"], g["COIL_MARGIN_R"] = T_SHOE_S, T_SHOE_R
    g["A_COIL_S"] = coil_side_area(R_ST_I, R_ST_O, slot_angles_s()[2], COIL_MARGIN_S)
    g["A_COIL_F"] = coil_side_area(R_RE_I, R_RE_O, slot_angles_r()[2], COIL_MARGIN_R)
    g["I_RATED_RMS"] = PARALLEL_PATHS * J_S_RATED * A_COIL_S * 1e-6 * FILL_S / N_TURNS_S
    g["I_PEAK_RMS"] = 2 * I_RATED_RMS
    g["I_FIELD_RATED"] = J_F_RATED * A_COIL_F * 1e-6 * FILL_F / N_TURNS_F
    g["I_FIELD_BOOST"] = 2 * I_FIELD_RATED
    g["COILS_PER_PHASE"] = N_SLOTS // N_PHASES
    g["COILS_PER_PATH"] = COILS_PER_PHASE // PARALLEL_PATHS


def mlt_stator():
    """Mean turn length [mm]: two axial sides + two end arcs around the tooth."""
    tooth, _, coil = slot_angles_s()
    r_m = 0.5 * (R_ST_I + R_ST_O)
    w = math.radians(tooth + coil) * r_m           # tooth + half-coil both sides
    return 2 * L_ACTIVE + 2 * w + math.pi * 0.5 * math.radians(coil) * r_m


def mlt_field():
    pole, _, coil = slot_angles_r()
    r_m = 0.5 * (R_RE_I + R_RE_O)
    w = math.radians(pole + coil) * r_m
    return 2 * L_ACTIVE + 2 * w + math.pi * 0.5 * math.radians(coil) * r_m


def stator_phase_resistance():
    n_wire = A_COIL_S * FILL_S / N_TURNS_S * 1e-6
    return rho_cu() * COILS_PER_PATH * N_TURNS_S * mlt_stator() * 1e-3 / n_wire / PARALLEL_PATHS


def field_resistance():
    n_wire = A_COIL_F * FILL_F / N_TURNS_F * 1e-6
    return rho_cu() * N_POLES * N_TURNS_F * mlt_field() * 1e-3 / n_wire


def pm_mass_kg():
    hal = math.pi * (R_HAL_O ** 2 - R_HAL_I ** 2) * L_ACTIVE
    out = math.pi * (R_PM_O ** 2 - R_PM_I ** 2) * (1.0 if OUTER_HALBACH else PM_ARC_RATIO) * L_ACTIVE
    return (hal + out) * 1e-9 * DENSITY["ndfeb"]


def sector_area(r0, r1, deg):
    return math.radians(deg) / 2 * (r1 * r1 - r0 * r0)


def mass_estimate():
    """Analytic mass [kg] by part group (CAD gives the definitive number)."""
    d = DENSITY
    L = L_ACTIVE
    tooth, shoe, coil = slot_angles_s()
    pole, shoe_r, coil_r = slot_angles_r()
    v = {}
    v["halbach"] = math.pi * (R_HAL_O ** 2 - R_HAL_I ** 2) * L * d["ndfeb"]
    v["outer_pm"] = (math.pi * (R_PM_O ** 2 - R_PM_I ** 2) * (1.0 if OUTER_HALBACH else PM_ARC_RATIO)
                     * L * d["ndfeb"])
    st = N_SLOTS * (2 * sector_area(R_ST_I, R_ST_I + T_SHOE_S, shoe)
                    + sector_area(R_ST_I + T_SHOE_S, R_ST_O - T_SHOE_S, tooth))
    v["stator_teeth"] = st * L * d["steel"]
    v["stator_copper"] = 2 * N_SLOTS * A_COIL_S * FILL_S * mlt_stator() / 2 * d["copper"]
    rp = N_POLES * (2 * sector_area(R_RE_I, R_RE_I + T_SHOE_R, shoe_r)
                    + sector_area(R_RE_I + T_SHOE_R, R_RE_O - T_SHOE_R, pole))
    v["rotor_poles"] = rp * L * d["steel"]
    v["field_copper"] = 2 * N_POLES * A_COIL_F * FILL_F * mlt_field() / 2 * d["copper"]
    v["back_iron"] = math.pi * (R_BI_O ** 2 - R_BI_I ** 2) * L * d["steel"]
    # carriers: potting / glass-fibre fill of the stator and rotor-EM rings
    v["carriers"] = 0.3 * math.pi * ((R_ST_O ** 2 - R_ST_I ** 2) + (R_RE_O ** 2 - R_RE_I ** 2)) \
        * L * d["composite"]
    # structure: shaft, hub, rotor cage + end disc, frame (end plates + shell), flange
    l_tot = L + 2 * (END_TURN + GAP_END) + T_END_DISC + T_STATOR_FLANGE
    v["shaft"] = math.pi * R_SHAFT ** 2 * (l_tot + 30) * d["stainless"]
    v["hub"] = math.pi * (R_HUB_O ** 2 - R_SHAFT ** 2) * L * 0.6 * d["aluminium"]
    v["rotor_cage"] = (math.pi * (R_CAN_O ** 2 - R_BI_O ** 2) * l_tot
                       + math.pi * R_CAN_O ** 2 * T_END_DISC * 0.6) * d["aluminium"]
    v["frame"] = (2 * math.pi * R_HOUSING[1] ** 2 * T_END_PLATE * 0.7
                  + math.pi * (R_HOUSING[1] ** 2 - R_HOUSING[0] ** 2) * (l_tot + 4)) * d["aluminium"]
    v["stator_flange"] = math.pi * (R_ST_O ** 2 - R_SHAFT ** 2) * T_STATOR_FLANGE * 0.5 * d["aluminium"]
    out = {k: x * 1e-9 for k, x in v.items()}
    out["bearings_ipt_misc"] = 0.35
    out["total"] = sum(out.values())
    return out


def check():
    assert RAIL_RADIAL_CLEAR < AIRGAP
    assert pm_mass_kg() <= PM_MASS_BUDGET_KG + 1e-9, f"magnets {pm_mass_kg():.3f} kg"
    assert slot_angles_s()[2] > 0 and slot_angles_r()[2] > 0
    assert SHOE_FRAC_S * 360 / N_SLOTS < 360 / N_SLOTS - 0.5
    assert BRG_OD / 2 < R_HUB_O
    for ph in "ABC":
        assert sum(s[0] == ph for s in WINDING_SEQ) == N_SLOTS // N_PHASES


def summary():
    check()
    tooth, shoe, coil = slot_angles_s()
    return "\n".join([
        f"Radial Harman motor ({DESIGN_TAG}) -- sketch 1",
        f"  {N_SLOTS} slots / {N_POLES} poles, Halbach inner ring + outer magnets, 2 gaps of {AIRGAP} mm",
        f"  radii: Halbach {R_HAL_I}-{R_HAL_O}, stator {R_ST_I}-{R_ST_O}, rotor EM {R_RE_I}-{R_RE_O}, "
        f"magnets {R_PM_I}-{R_PM_O}, back iron {R_BI_I}-{R_BI_O}, cage OD {2 * R_CAN_O:.1f} mm",
        f"  active length {L_ACTIVE} mm; magnets {pm_mass_kg():.3f} kg (budget {PM_MASS_BUDGET_KG})",
        f"  stator: tooth {tooth:.1f} deg, coil side {coil:.2f} deg ({A_COIL_S:.0f} mm^2), "
        f"{N_TURNS_S} turns, {PARALLEL_PATHS} paths, I_rated {I_RATED_RMS:.1f} A rms, "
        f"R_ph {stator_phase_resistance() * 1e3:.1f} mohm",
        f"  field: {N_TURNS_F} turns/coil, I_f {I_FIELD_RATED:.2f} A, R_f {field_resistance():.2f} ohm, "
        f"{I_FIELD_RATED ** 2 * field_resistance():.0f} W rated",
        f"  mass estimate {mass_estimate()['total']:.2f} kg",
    ])


update()

# Pass 6 design registry: MOTOR_DESIGN=<tag> applies designs.RADIAL[tag]
DESIGN_NAME = "r1"


def apply_design(tag):
    import importlib.util
    import os
    spec = importlib.util.spec_from_file_location("designs", os.path.join(os.path.dirname(__file__), "designs.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    d = mod.RADIAL[tag]
    g = globals()
    g.update(d["params"])
    g["DESIGN_TAG"], g["DESIGN_NAME"] = tag, d["name"]
    update()


if __import__("os").environ.get("MOTOR_DESIGN", "").startswith("r"):
    apply_design(__import__("os").environ["MOTOR_DESIGN"])


if __name__ == "__main__":
    print(summary())
    print("  winding:", " ".join(WINDING_SEQ))
