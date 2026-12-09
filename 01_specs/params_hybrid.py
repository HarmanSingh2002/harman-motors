"""
Hybrid radial-axial motor (sketch 3, "Banow design") -- parameters.

Reading confirmed with the user ("U-core hybrid flux"):
  items 1, 2  STATOR: ring coils around the fixed shaft, each sitting in a
              C-section (U) stator core that opens OUTWARD; the U-cores are
              segmented around the circumference (one per pole pair).
  items 3, 4  ROTOR: a C-section steel shell wrapped around each stator core
              (top arm, outer cylinder, bottom arm -- open toward the shaft,
              as drawn), magnets on both arm faces (AXIAL gaps) and on the
              cylinder (RADIAL gaps, split in two halves of opposite
              polarity).  The shell spins on bearings on the fixed shaft.
  Each coil's flux crosses axial and radial gaps in parallel; magnets
  alternate N/S every pole pitch around the circumference.  It is a
  transverse-flux machine: one ring = one phase, three rings stacked for
  three phases.  Units mm / SI.

Modelling note: 2D axisymmetric FEMM gives the r-z flux loop of one ring
(magnets uniform = aligned position).  Torque per phase ring with p pole
pairs and U-cores covering a fraction K_W of the circumference:
    T_avg = 1/2 * p * N * I_pk * K_W * K_LEAK * phi_axisym      (per ring)
K_LEAK covers 3D pole-to-pole leakage that 2D cannot see (literature values
for TFMs 0.5-0.7); results are therefore indicative (~ +/-30 %).
"""
import math

DESIGN_TAG = "h1"
# Selected by 02_femm/hybrid_sweep.py: the only family meeting torque >= 14.2,
# iron < 1.65 T at peak and efficiency >= 90 % (lighter designs saturate).
N_RINGS = 3                    # phases
POLE_PAIRS = 18
K_W = 0.45                     # U-cores cover 0.9 of every other pole pitch
K_LEAK = 0.60                  # 3D leakage factor (assumed)

# ring cross-section (r-z), one ring
R_COIL_I = 60.0                # coil inner radius (stator spine inside it)
W_COIL = 8.0                   # radial coil width
H_COIL = 12.0                  # axial coil height
T_STATOR = 14.0                # stator C-core top/bottom leg thickness
T_INNER = 24.0                 # stator C-core inner leg (spine) radial thickness: it
                               # carries the flux of the axial AND radial faces
TIP_EXT = 0.0                  # stator legs extend this far past the coil OD
AIRGAP = 0.8
T_PM_AX = 1.0                  # magnets on the rotor arms (axial gaps)
T_PM_RAD = 1.0                 # magnets on the rotor cylinder (radial gaps)
T_ROTOR = 14.0                 # rotor C-shell thickness
RING_SPACING = 2.0             # axial clearance between neighbouring rings

# electrical
V_DC = 48.0
SPEED_RATED_RPM = 1500.0
N_TURNS = 40                   # per ring coil
FILL = 0.55
J_RATED = 5.0e6                # A/m^2 rms
J_PEAK = 10.0e6

MAT_CORE = "M-19 14 mil"
MAT_PM = "N42"
MAT_COIL = "Copper"
MAT_AIR = "Air"
RHO_CU_20C, ALPHA_CU, T_WINDING_C = 1.72e-8, 0.0039, 85.0
B_IRON_LIMIT = 1.65
DENSITY = {"steel": 7650.0, "ndfeb": 7500.0, "copper": 8960.0, "aluminium": 2700.0,
           "stainless": 7900.0, "composite": 1900.0}
R_SHAFT = 15.0                 # fixed hollow shaft
PM_ARC_RATIO = 0.85
STRUCT_K = 3.04e-5             # kg/mm^2, see mass_estimate()


def update():
    g = globals()
    g["R_COIL_O"] = R_COIL_I + W_COIL
    g["R_ST_I"] = R_COIL_I - T_INNER                      # stator inner leg
    g["R_TIP"] = R_COIL_O + TIP_EXT                       # stator leg tips (outer)
    g["Z_ST"] = H_COIL / 2 + T_STATOR                     # stator half height
    g["Z_PM_AX"] = (Z_ST + AIRGAP, Z_ST + AIRGAP + T_PM_AX)
    g["R_PM_RAD"] = (R_TIP + AIRGAP, R_TIP + AIRGAP + T_PM_RAD)
    g["Z_ROT_IN"] = Z_PM_AX[1]                            # rotor arm inner face
    g["Z_ROT_OUT"] = Z_ROT_IN + T_ROTOR
    g["R_ROT_CYL"] = (R_PM_RAD[1], R_PM_RAD[1] + T_ROTOR)
    # rotor arms (and their axial magnets) cover only the coil band and the
    # outer legs; over the spine they would short-circuit magnet flux past the
    # coil and feed the spine extra flux (sweep finding)
    g["R_ARM_I"] = R_COIL_I
    g["RING_HEIGHT"] = 2 * Z_ROT_OUT
    g["A_COIL"] = W_COIL * H_COIL
    g["I_RATED_RMS"] = J_RATED * A_COIL * 1e-6 * FILL / N_TURNS
    g["I_PEAK_RMS"] = J_PEAK * A_COIL * 1e-6 * FILL / N_TURNS
    g["POLE_PITCH_MM"] = math.pi * R_TIP / POLE_PAIRS
    g["STACK_LENGTH"] = N_RINGS * RING_HEIGHT + (N_RINGS - 1) * RING_SPACING


def rho_cu():
    return RHO_CU_20C * (1 + ALPHA_CU * (T_WINDING_C - 20.0))


def coil_resistance():
    mlt = 2 * math.pi * (R_COIL_I + W_COIL / 2) * 1e-3
    a_wire = A_COIL * 1e-6 * FILL / N_TURNS
    return rho_cu() * N_TURNS * mlt / a_wire


def mass_estimate(struct_k=None):
    """Analytic mass [kg] of N_RINGS rings + structure."""
    d = DENSITY
    two_pi = 2 * math.pi

    def ann(r0, r1, h):
        return math.pi * (r1 ** 2 - r0 ** 2) * h

    st_full = (ann(R_ST_I, R_COIL_I, 2 * Z_ST) + 2 * ann(R_COIL_I, R_TIP, T_STATOR))
    v = {}
    v["stator_cores"] = K_W * st_full * d["steel"]                    # U-cores: K_W of the ring
    v["coils"] = ann(R_COIL_I, R_COIL_O, H_COIL) * FILL * d["copper"]
    v["magnets"] = (2 * ann(R_ARM_I, R_TIP, T_PM_AX) + ann(*R_PM_RAD, 2 * Z_ST)) * PM_ARC_RATIO * d["ndfeb"]
    v["rotor_shell"] = (2 * ann(R_ARM_I, R_ROT_CYL[0], T_ROTOR) + ann(*R_ROT_CYL, 2 * Z_ROT_OUT)) * d["steel"]
    out = {k: x * N_RINGS * 1e-9 for k, x in v.items()}
    # structure: shaft, stator hubs, end bells, bearings, carriers -- kg per mm^2
    # of outer shell area, calibrated on the sketch-2 Pass 3 CAD (3.81 kg structure
    # on 125,342 mm^2)
    k = STRUCT_K if struct_k is None else struct_k
    r_o = R_ROT_CYL[1]
    shell_area = 2 * math.pi * r_o ** 2 + 2 * math.pi * r_o * STACK_LENGTH
    out["structure"] = k * shell_area
    out["total"] = sum(out.values())
    return out


def summary():
    m = mass_estimate()
    return "\n".join([
        f"Hybrid U-core motor ({DESIGN_TAG}) -- sketch 3",
        f"  {N_RINGS} rings x {POLE_PAIRS} pole pairs, pole pitch {POLE_PITCH_MM:.1f} mm at the tips",
        f"  coil r {R_COIL_I}-{R_COIL_O} x h {H_COIL} mm, {N_TURNS} turns, I_rated {I_RATED_RMS:.1f} A rms",
        f"  rotor OD {2 * R_ROT_CYL[1]:.0f} mm, stack {STACK_LENGTH:.0f} mm, mass est. {m['total']:.2f} kg "
        f"(magnets {m['magnets']:.2f} kg)",
    ])


update()

if __name__ == "__main__":
    print(summary())
