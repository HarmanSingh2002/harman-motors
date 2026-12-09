"""
Sketch 3R -- magnet-free transverse-flux switched-reluctance motor (user idea,
2026-11-30): sketch 3 (hybrid U-core, params_hybrid.py) with the permanent
magnets removed and the rotor made of many separate IRON FLAPS that wrap each
stator electromagnet on four sides.

Geometry (r-z section of one ring = one phase; the axis is r = 0):
  STATOR  ring coil (N turns) in Ns segmented U-cores that open outward:
          spine (inner leg, r R_ST_I..R_COIL_I, |z| <= Z_ST), top and bottom
          legs (r R_COIL_I..R_TIP, |z| H/2..Z_ST).  Each U-core is held to the
          hollow shaft by a non-magnetic JOINT (web, axial width J_W) at z ~ 0.
  ROTOR   Nr iron flaps per ring (arc fraction KR of the flap pitch), each one
          piece around the core: top arm, outer cylinder, bottom arm and two
          INNER LIPS that come back over the spine's inner face, leaving a slit
          |z| < J_W / 2 + CLEAR for the joint.  LIP_FRAC = 0 -> the 3-sided
          sketch-3 shell; 1 -> lips down to the slit.  Flaps hang in the drum.
  MACHINE M_PH rings per set (phases, shifted 1/M_PH of a flap pitch),
          N_SETS sets stacked; each ring coil may be split into SEGMENTS
          circumferential coils with their own drive (switch-off granularity).
Materials: stator U-cores laminated M-19 (sheets in the r-z plane, stacked
around the circumference); rotor flaps M-19 laminated or SMC (isotropic
soft magnetic composite).  Units mm / SI.
"""
import math

DESIGN_TAG = "trf"

# ---- topology
NR = 24                        # rotor flaps per ring = stator U-cores per ring (TF-SRM)
KS = 0.45                      # stator U-core arc / flap pitch
KR = 0.50                      # rotor flap arc / flap pitch
M_PH = 3                       # phase rings per set
N_SETS = 1                     # sets stacked axially (switch-off by whole set)
SEGMENTS = 1                   # circumferential coil segments per ring (switch-off by segment)

# ---- one ring, r-z section (mm)
R_SHAFT = 15.0                 # fixed hollow shaft
R_COIL_I = 70.0
W_COIL = 10.0                  # radial coil width
H_COIL = 14.0                  # axial coil height
T_SPINE = 16.0                 # stator inner leg (radial)
T_LEG = 8.0                    # stator top / bottom leg (axial)
TIP_EXT = 0.0                  # stator legs past the coil OD
AIRGAP = 0.5
T_ARM = 8.0                    # rotor flap top / bottom arm (axial)
T_CYL = 8.0                    # rotor flap outer cylinder (radial)
T_LIP = 6.0                    # rotor inner lip (radial)
LIP_FRAC = 0.0                 # inner lip axial coverage, 0..1 of (Z_ST - slit half width)
J_W = 6.0                      # joint (web) axial width
CLEAR = 1.0                    # joint to lip clearance (each side)
RING_SPACING = 2.0
ROTOR_MAT = "m19"              # "m19" | "smc"
R_DRUM_WALL = 3.0              # aluminium drum outside the flaps
OD_MAX = 210.0

# ---- electrical
V_DC = 48.0
SPEED_RATED_RPM = 1500.0
N_TURNS = 20                   # per ring coil (any value: torque per ampere-turn is what counts)
FILL = 0.55
J_RATED = 5.0e6                # A/m^2 rms (thermal, as the A2 / H3 family)
J_PEAK = 10.0e6
RHO_CU_20C, ALPHA_CU, T_WINDING_C = 1.72e-8, 0.0039, 85.0
B_LIMIT = {"m19": 1.65, "smc": 1.5}
DENSITY = {"steel": 7650.0, "smc": 7450.0, "copper": 8960.0, "aluminium": 2700.0, "stainless": 7900.0,
           "composite": 1900.0}
STRUCT_K = 3.04e-5             # kg per mm^2 of outer shell (params_hybrid.py calibration)


def update():
    g = globals()
    g["R_COIL_O"] = R_COIL_I + W_COIL
    g["R_ST_I"] = R_COIL_I - T_SPINE
    g["R_TIP"] = R_COIL_O + TIP_EXT
    g["Z_ST"] = H_COIL / 2 + T_LEG
    g["Z_ARM"] = (Z_ST + AIRGAP, Z_ST + AIRGAP + T_ARM)
    g["R_CYL"] = (R_TIP + AIRGAP, R_TIP + AIRGAP + T_CYL)
    g["R_LIP"] = (R_ST_I - AIRGAP - T_LIP, R_ST_I - AIRGAP)
    g["Z_SLIT"] = J_W / 2 + CLEAR
    g["Z_LIP_LO"] = Z_ST - LIP_FRAC * (Z_ST - Z_SLIT)          # lip runs from Z_ARM[0] down to here
    g["R_ARM_I"] = R_LIP[0] if LIP_FRAC > 0 else R_COIL_I       # arms reach over the lips if any
    g["RING_HEIGHT"] = 2 * Z_ARM[1]
    g["N_RINGS"] = M_PH * N_SETS
    g["STACK_LENGTH"] = N_RINGS * RING_HEIGHT + (N_RINGS - 1) * RING_SPACING
    g["A_COIL"] = W_COIL * H_COIL
    g["OD"] = 2 * (R_CYL[1] + R_DRUM_WALL)
    g["PITCH_DEG"] = 360.0 / NR


def rho_cu():
    return RHO_CU_20C * (1 + ALPHA_CU * (T_WINDING_C - 20.0))


def coil_resistance(segments=None):
    """One ring coil; split into segments the coil grows radial end-turns."""
    s = SEGMENTS if segments is None else segments
    mlt = 2 * math.pi * (R_COIL_I + W_COIL / 2)
    if s > 1:                                              # each segment: arc + 2 radial returns
        mlt = mlt + s * 2 * (W_COIL + 2.0)
    a_wire = A_COIL * 1e-6 * FILL / N_TURNS
    return rho_cu() * N_TURNS * mlt * 1e-3 / a_wire


def check():
    assert R_LIP[0] > R_SHAFT + 6.0, "no room for the joint hub between lips and shaft"
    assert OD <= OD_MAX + 1e-6, f"OD {OD:.1f} > {OD_MAX}"
    assert Z_LIP_LO >= Z_SLIT - 1e-9
    assert 0 < KS < 1 and 0 < KR < 1


def mass_estimate():
    """Analytic mass [kg] (volumes x density), every ring + structure."""
    d = DENSITY

    def ann(r0, r1, h):
        return math.pi * (r1 ** 2 - r0 ** 2) * h

    rho_r = d["smc"] if ROTOR_MAT == "smc" else d["steel"]
    st = ann(R_ST_I, R_COIL_I, 2 * Z_ST) + 2 * ann(R_COIL_I, R_TIP, T_LEG)
    rot = 2 * ann(R_ARM_I, R_CYL[1], T_ARM) + ann(R_CYL[0], R_CYL[1], 2 * Z_ARM[0])
    if LIP_FRAC > 0:
        rot += 2 * ann(R_LIP[0], R_LIP[1], Z_ARM[0] - Z_LIP_LO)
    joint = ann(R_SHAFT, R_ST_I, J_W) * 0.35                  # spoked web, 35 % solid
    v = dict(stator_cores=KS * st * d["steel"], rotor_flaps=KR * rot * rho_r,
             coils=ann(R_COIL_I, R_COIL_O, H_COIL) * FILL * d["copper"], joints=joint * d["stainless"])
    out = {k: x * N_RINGS * 1e-9 for k, x in v.items()}
    r_o = OD / 2
    out["structure"] = STRUCT_K * (2 * math.pi * r_o ** 2 + 2 * math.pi * r_o * STACK_LENGTH)
    out["total"] = sum(out.values())
    return out


update()

if __name__ == "__main__":
    check()
    m = mass_estimate()
    print(f"TF-SRM {DESIGN_TAG}: {NR} flaps x {N_RINGS} rings, OD {OD:.0f} mm, stack {STACK_LENGTH:.0f} mm, "
          f"mass {m['total']:.2f} kg  " + ", ".join(f"{k} {v:.2f}" for k, v in m.items() if k != "total"))
