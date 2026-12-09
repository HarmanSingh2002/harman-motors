"""
Sketch 2 (axial) generator for the multi-topology sweep.

Wraps 02_femm/femm_model.py (via axial_v1_check.Machine) with params.py
overrides.  "parallel" rotor-EM path = an iron yoke in the middle of each
rotor disc (params.ROTOR_YOKE_T), so each half-coil drives flux across its
own neighbouring gap only; "series" = the Pass 3 stack.  Torque is reported
as solved (an axial stack does not rescale linearly), so the 14.2 N*m check
applies to the actual design.  2 radial slices (speed), 3 rotor positions
across one slot pitch, gap-line stress tensor in 10 mm contour segments.
"""
import cmath
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import femm_model as M  # noqa: E402
import axial_v1_check as AC  # noqa: E402
import common as C  # noqa: E402

P = M.P
BASE = {k: getattr(P, k) for k in dir(P) if k.isupper()}
M.GAP_CONTOUR_STEP = 10.0


def derive():
    """Recompute params.py values that depend on the overridden inputs."""
    P.POLE_PAIRS = P.N_POLES // 2
    P.N_ROTOR_EM_DISCS = P.N_STATOR_DISCS - 1
    P.R_DRUM_O = P.R_CORE_O + (BASE["R_DRUM_O"] - BASE["R_CORE_O"])   # envelope follows the core
    P.R_BACK_IRON_O = P.R_CORE_O + 1.0
    P.CORE_SECTIONS = [(P.R_CORE_I, P.R_CORE_O)]
    P.WINDING_SEQ = P.winding_sequence(P.N_SLOTS, P.POLE_PAIRS)
    P.PARALLEL_PATHS = 2 if math.gcd(P.N_SLOTS, P.POLE_PAIRS) % 2 == 0 else 1
    P.COILS_PER_PHASE = (P.N_SLOTS // P.N_PHASES) * P.N_STATOR_DISCS
    P.COILS_PER_PATH = P.COILS_PER_PHASE // P.PARALLEL_PATHS
    P.SLOT_W_S = 2 * P.COIL_W_S + P.SLOT_WEB
    P.SLOT_W_R = 2 * P.COIL_W_R + P.SLOT_WEB
    P.L_COIL_S = P.L_STATOR - 2 * P.COIL_AX_MARGIN_S
    ty = getattr(P, "ROTOR_YOKE_T", 0.0)
    halves = 2 if ty > 0 else 1
    h_r = (P.L_ROTOR - ty) / halves - 2 * P.COIL_AX_MARGIN_R      # coil height per half
    P.L_COIL_R = h_r
    P.A_COIL_S = P.COIL_W_S * P.L_COIL_S * 1e-6
    P.A_COIL_F = P.COIL_W_R * h_r * 1e-6
    P.I_RATED_RMS = P.PARALLEL_PATHS * P.J_S_RATED * P.A_COIL_S * P.FILL_S / P.N_TURNS_S
    P.I_PEAK_RMS = 2 * P.I_RATED_RMS
    P.I_FIELD_RATED = P.J_F_RATED * P.A_COIL_F * P.FILL_F / P.N_TURNS_F
    P.I_FIELD_BOOST = 2 * P.I_FIELD_RATED
    P.L_STACK = P.stack()[-1][3]
    return halves


def field_power(halves):
    mlt = P.mean_turn_length(P.N_POLES, P.SLOT_W_R, P.COIL_W_R, P.WAIST_FRAC_R) * 1e-3
    v_cu = P.N_ROTOR_EM_DISCS * halves * P.N_POLES * mlt * P.A_COIL_F * P.FILL_F
    return P.rho_cu() * P.J_F_RATED ** 2 * v_cu


def mass_estimate(halves):
    d = P.DENSITY
    cores = (P.N_STATOR_DISCS * P.core_volume_mm3(P.N_SLOTS, P.SLOT_W_S, P.WAIST_FRAC_S, P.L_STATOR, P.T_SHOE_S)
             + P.N_ROTOR_EM_DISCS * P.core_volume_mm3(P.N_POLES, P.SLOT_W_R, P.WAIST_FRAC_R,
                                                      P.L_ROTOR - getattr(P, "ROTOR_YOKE_T", 0.0), P.T_SHOE_R))
    yoke = P.N_ROTOR_EM_DISCS * P.annulus_area(P.R_CORE_I, P.R_CORE_O) * getattr(P, "ROTOR_YOKE_T", 0.0)
    cu_s = (P.N_SLOTS * P.N_STATOR_DISCS * P.mean_turn_length(P.N_SLOTS, P.SLOT_W_S, P.COIL_W_S, P.WAIST_FRAC_S)
            * P.A_COIL_S * 1e6 * P.FILL_S)
    cu_r = (P.N_POLES * P.N_ROTOR_EM_DISCS * halves
            * P.mean_turn_length(P.N_POLES, P.SLOT_W_R, P.COIL_W_R, P.WAIST_FRAC_R) * P.A_COIL_F * 1e6 * P.FILL_F)
    bi = 2 * P.annulus_area(P.R_BACK_IRON_I, P.R_BACK_IRON_O) * P.BACK_IRON_T
    stator_iron = P.N_STATOR_DISCS * P.core_volume_mm3(P.N_SLOTS, P.SLOT_W_S, P.WAIST_FRAC_S, P.L_STATOR,
                                                       P.T_SHOE_S) * d["steel"] * 1e-9
    active = ((cores + yoke + bi) * d["steel"] + (cu_s + cu_r) * d["copper"]) * 1e-9 + P.pm_mass_kg()
    return active + C.shell_mass(P.R_DRUM_O, P.L_STACK + 2 * P.END_CAP_T), stator_iron


def evaluate(cid, over, variant, notes=""):
    for k, v in BASE.items():
        setattr(P, k, v)
    P.ROTOR_YOKE_T = 0.0
    P.N_FEMM_SLICES = 2
    for k, v in over.items():
        setattr(P, k, v)
    halves = derive()
    mach = AC.Machine()
    pp = P.POLE_PAIRS
    i_pk = P.I_RATED_RMS * math.sqrt(2)
    i_f = P.I_FIELD_RATED
    mid = [len(mach.slices) // 2]
    r0 = mach.run(0.0, (0, 0, 0), i_f, only=mid)
    d0 = cmath.phase(AC.space_vector(r0["psi"]))
    r1 = mach.run(2.0, (0, 0, 0), i_f, only=mid)
    sgn = 1.0 if cmath.phase(AC.space_vector(r1["psi"]) / cmath.exp(1j * d0)) > 0 else -1.0

    def cur(th, amp):
        ang = d0 + sgn * pp * math.radians(th) + sgn * math.pi / 2
        if getattr(P, "SIX_PHASE", False):          # set 2 (U, V, W) = set 1 shifted +30 deg el.
            return AC.abc(amp, ang) + AC.abc(amp, ang - math.pi / 6)
        return AC.abc(amp, ang)

    slot = 360.0 / P.N_SLOTS
    pos = [slot * k / 3 for k in range(3)]
    t_on, t_off, t_line = [], [], []
    b_rated = None
    for i, th in enumerate(pos):
        r = mach.run(th, cur(th, i_pk), i_f, want_b=(i == 0))
        t_on.append(r["torque"])
        t_line.append(r["torque_lines"])
        if i == 0:
            b_rated = max(x["stator_tooth_body"] for x in r["b"])
        t_off.append(mach.run(th, cur(th, i_pk), 0.0)["torque"])
    t_r, t_0, t_chk = sum(t_on) / 3, sum(t_off) / 3, sum(t_line) / 3
    pk = mach.run(pos[1], cur(pos[1], 2 * i_pk), P.I_FIELD_BOOST, want_b=True)
    parts = {k: max(x[k] for x in pk["b"]) for k in ("stator_tooth_face", "stator_tooth_body",
                                                     "rotor_pole_face", "rotor_pole_body", "back_iron")}
    b_pk = max(parts.values())
    notes = (notes + "; B " + " ".join(f"{k.replace('_tooth', '').replace('_pole', '')}={v:.2f}"
                                       for k, v in parts.items())).strip("; ")
    psi = {}
    for lab, f in (("+", P.I_FIELD_BOOST), ("0", 0.0), ("-", -P.I_FIELD_BOOST)):
        psi[lab] = abs(AC.space_vector(mach.run(0.0, (0, 0, 0), f, only=mid)["psi"]))
    mach.cleanup()
    mass, stator_iron = mass_estimate(halves)
    w = P.SPEED_RATED_RPM * 2 * math.pi / 60
    p_cu = 3 * P.I_RATED_RMS ** 2 * P.stator_phase_resistance()
    p_f = field_power(halves)
    p_fe = C.iron_loss_W(pp * P.SPEED_RATED_RPM / 60, b_rated, stator_iron)
    p_out = t_r * w
    row = dict(id=cid, sketch="2 axial", variant=variant, slots=P.N_SLOTS, poles=P.N_POLES,
               gap_mm=P.AIRGAP, magnet_mm=f"{P.PM_T:g}", rotor_em_path="parallel" if halves == 2 else "series",
               iron_layer=f"yoke {P.ROTOR_YOKE_T:g} mm" if halves == 2 else "-",
               torque_Nm=t_r, torque_check_Nm=t_chk, torque_check_dev=t_chk / t_r - 1 if t_r else 0.0,
               em_share=(t_r - t_0) / t_r if t_r else 0.0,
               field_boost_pct=100 * (psi["+"] / psi["0"] - 1) if psi["0"] else 0.0,
               field_weaken_pct=100 * (1 - psi["-"] / psi["0"]) if psi["0"] else 0.0,
               field_W=p_f, b_peak_T=b_pk, mass_kg=mass, Nm_per_kg=t_r / mass, P_cu_W=p_cu, P_fe_W=p_fe,
               efficiency=p_out / (p_out + p_cu + p_f + p_fe) if p_out > 0 else 0.0,
               notes=f"stack {P.L_STACK:.0f}mm; {notes}")
    row["psi0_Wb"] = psi["0"]                       # no-load flux linkage, one path, field off
    row["emf_pk"] = psi["0"] * pp * P.SPEED_RATED_RPM * 2 * math.pi / 60
    return C.judge(row)
