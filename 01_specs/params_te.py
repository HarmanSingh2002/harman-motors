"""
Sketch 3E -- ONE LAYER of separate electromagnets, magnet-free (user
clarification 2026-12-01 of the sketch-3R idea): a single axial layer in which
NS stator electromagnets sit side by side around the circumference, each a
C-core with its OWN concentrated coil, phases A, B, C alternating around the
circle; the rotor is NR separate iron flaps that wrap each electromagnet
(top, outside, bottom and inner lips).  Physically a single-layer, segmented
transverse-flux switched-reluctance motor (independent C-core magnetic
circuits, so no flux is shared between electromagnets).

r-z section through one electromagnet (axis at r = 0, mirror plane z = 0):
  SPINE   wound part of the core, r R_ST_I..R_COIL_I, |z| < H/2, arc KS_SP*tau_s
  PLATES  top / bottom pole plates |z| H/2..Z_ST, r R_IN..R_TIP, arc KS_LEG*tau_s
          (wider than the spine = pole shoes over the coil sides)
  COIL    own coil around the spine, bundle W x H: window side r R_COIL_I..R_COIL_O,
          return side r R_ST_I-W..R_ST_I, sides beside the spine.
  LIP=1   4-sided wrap: plates also run inward over the return side (R_IN =
          R_ST_I - W) and the flaps have inner lips facing the plate ends; the
          non-magnetic JOINT (web J_W) to the shaft then passes through the coil
          at z = 0, so the coil is split in two halves (|z| > Z_CS).
  LIP=0   3-sided flap (arms + outer cylinder); joint on the spine ends, coil whole.
  ROTOR   NR flaps, arc KR*tau_r: arms |z| Z_ARM, outer cylinder R_CYL, lips R_LIP.
Phasing: NR = 2/3 NS or 4/3 NS (3 phases): electromagnet k sits k/3 of a flap
pitch out of step with k-1, so A, B, C fire in turn; a 3*tau_s sector holds
one electromagnet of each phase and is periodic (NS/3 sectors).
Units mm / SI.
"""
import math

DESIGN_TAG = "te"

# ---- topology
NS = 12                        # stator electromagnets (multiple of 3)
NR = 8                         # rotor flaps (2/3 or 4/3 of NS)
M_PH = 3
KS_LEG = 0.60                  # pole-plate arc / stator pitch
KS_SP = 0.40                   # spine (wound) arc / stator pitch
KR = 0.40                      # flap arc / flap pitch
LIP = 1                        # 1 = 4-sided wrap with inner lips, 0 = 3-sided

# ---- r-z section (mm)
R_SHAFT = 15.0
R_COIL_I = 70.0
W_COIL = 10.0                  # coil bundle thickness (radial on the window side)
H_COIL = 20.0                  # coil bundle height (axial)
T_SPINE = 12.0
T_LEG = 6.0                    # pole plate thickness (axial)
TIP_EXT = 0.0
AIRGAP = 0.5
T_ARM = 6.0
T_CYL = 6.0
T_LIP = 6.0
J_W = 6.0                      # joint web axial width
CLEAR = 1.0                    # clearances: joint to coil, coil to coil
R_DRUM_WALL = 3.0
OD_MAX = 210.0
STACK_MAX = 100.0              # active length cap (H3 envelope, as sketch 3R)

# ---- electrical
V_DC = 48.0
SPEED_RATED_RPM = 1500.0
N_TURNS = 20                   # per electromagnet coil (maps scale to any N)
FILL = 0.55
J_RATED = 5.0e6                # A/m^2 rms (A2 / H3 / 3R family)
RHO_CU_20C, ALPHA_CU, T_WINDING_C = 1.72e-8, 0.0039, 85.0
B_LIMIT = 1.65
DENSITY = {"steel": 7650.0, "copper": 8960.0, "aluminium": 2700.0, "stainless": 7900.0}
STRUCT_K = 3.04e-5             # kg per mm^2 of outer shell (params_hybrid.py calibration)
ROTOR_MAT = "m19"              # trf_drive / trf3d material key


def update():
    g = globals()
    g["R_COIL_O"] = R_COIL_I + W_COIL
    g["R_ST_I"] = R_COIL_I - T_SPINE
    g["R_RET0"] = R_ST_I - W_COIL                              # coil return side inner face
    g["R_IN"] = R_RET0 if LIP else R_ST_I                      # innermost stator iron (plates)
    g["R_TIP"] = R_COIL_O + TIP_EXT
    g["Z_ST"] = H_COIL / 2 + T_LEG
    g["Z_ARM"] = (Z_ST + AIRGAP, Z_ST + AIRGAP + T_ARM)
    g["R_CYL"] = (R_TIP + AIRGAP, R_TIP + AIRGAP + T_CYL)
    g["R_LIP"] = (R_IN - AIRGAP - T_LIP, R_IN - AIRGAP)
    g["Z_LIP_LO"] = H_COIL / 2                                 # lips face the plate ends
    g["R_ARM_I"] = R_LIP[0] if LIP else R_ST_I
    g["Z_CS"] = (J_W / 2 + CLEAR) if LIP else 0.0              # coil split half-gap for the joint
    g["H_EFF"] = H_COIL - 2 * Z_CS                             # copper height actually wound
    g["RING_HEIGHT"] = 2 * Z_ARM[1]
    g["STACK_LENGTH"] = RING_HEIGHT
    g["OD"] = 2 * (R_CYL[1] + R_DRUM_WALL)
    g["TAU_S"] = 2 * math.pi / NS
    g["TAU_R"] = 2 * math.pi / NR
    g["N_SECT"] = NS // 3                                      # periodic sectors (one core per phase each)
    g["A_COIL"] = W_COIL * H_EFF
    g["PITCH_DEG"] = 360.0 / NR
    g["N_RINGS"] = M_PH                                        # trf_drive: a "ring" = one phase


def rho_cu():
    return RHO_CU_20C * (1 + ALPHA_CU * (T_WINDING_C - 20.0))


def mlt():
    """Mean turn length [mm] of one coil around the spine (rectangle T_SPINE x spine width)."""
    w_sp = KS_SP * TAU_S * 0.5 * (R_ST_I + R_COIL_I)
    return 2 * (T_SPINE + W_COIL) + 2 * (w_sp + W_COIL)


def coil_resistance(segments=None):
    """One phase: NS/3 coils in series, N_TURNS each (trf_drive scales with N^2)."""
    a_wire = A_COIL * 1e-6 * FILL / N_TURNS
    return (NS // 3) * rho_cu() * N_TURNS * mlt() * 1e-3 / a_wire


def fits():
    """Geometric feasibility; returns '' or the reason."""
    if NS % 3 or NR * 3 not in (2 * NS, 4 * NS):
        return "NS / NR not a 3-phase combination"
    if OD > OD_MAX + 1e-6:
        return f"OD {OD:.1f} > {OD_MAX}"
    if STACK_LENGTH > STACK_MAX + 1e-6:
        return f"stack {STACK_LENGTH:.1f} > {STACK_MAX}"
    if H_EFF < 4.0:
        return "coil too short"
    if not (0 < KS_SP <= KS_LEG < 1 and 0 < KR < 1):
        return "arc fractions"
    r_j = R_LIP[0] if LIP else R_RET0
    if r_j < R_SHAFT + 6.0:
        return "no room for the joint hub"
    # coil sides of neighbouring electromagnets must fit between the spines (tightest at R_RET0)
    if (1 - KS_SP) * TAU_S * R_RET0 < 2 * W_COIL + CLEAR:
        return "coil sides do not fit between spines"
    if (1 - KS_LEG) * TAU_S * R_IN < 1.5:
        return "pole plates touch"
    if T_SPINE < 3.0:
        return "spine"
    return ""


def check():
    r = fits()
    assert not r, r


def mass_estimate():
    """Analytic mass [kg] (volumes x density)."""
    d = DENSITY

    def ann(r0, r1, h):
        return math.pi * (r1 ** 2 - r0 ** 2) * h

    st = KS_LEG * 2 * ann(R_IN, R_TIP, T_LEG) + KS_SP * ann(R_ST_I, R_COIL_I, H_COIL)
    rot = 2 * ann(R_ARM_I, R_CYL[1], T_ARM) + ann(R_CYL[0], R_CYL[1], 2 * Z_ARM[0])
    if LIP:
        rot += 2 * ann(R_LIP[0], R_LIP[1], Z_ARM[0] - Z_LIP_LO)
    r_j = R_RET0 if LIP else R_ST_I
    joint = ann(R_SHAFT, r_j, J_W) * 0.35                     # spoked web, 35 % solid
    out = dict(stator_cores=st * d["steel"], rotor_flaps=KR * rot * d["steel"],
               coils=NS * mlt() * A_COIL * FILL * d["copper"], joints=joint * d["stainless"])
    out = {k: v * 1e-9 for k, v in out.items()}
    r_o = OD / 2
    out["structure"] = STRUCT_K * (2 * math.pi * r_o ** 2 + 2 * math.pi * r_o * STACK_LENGTH)
    out["total"] = sum(out.values())
    return out


update()

if __name__ == "__main__":
    print(fits() or "fits")
    m = mass_estimate()
    print(f"3E {NS}/{NR}: OD {OD:.0f} mm, stack {STACK_LENGTH:.0f} mm, mass {m['total']:.2f} kg  "
          + ", ".join(f"{k} {v:.2f}" for k, v in m.items() if k != "total"))
