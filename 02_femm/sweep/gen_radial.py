"""
Sketch 1 (radial) generator for the multi-topology sweep.

Wraps 02_femm/radial_model.py with params_radial overrides.  For a candidate:
  * no-load at two positions -> rotor-flux angle and direction
  * rated q-axis current at 3 rotor positions across one slot pitch, with the
    field on and off (WST torque) -> torque, electromagnet share; the gap
    stress tensor on circles through both gaps (contour points <= 10 mm apart)
    gives the torque cross-check
  * peak current + boost field at one position -> peak |B|
  * no-load flux at +/- boost field -> field-control range
  * active length re-sized so rated torque = 14.2 N*m (2D torque ~ length)
"""
import cmath
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import radial_model as RM  # noqa: E402
import common as C  # noqa: E402
import femm  # noqa: E402

R = RM.R
BASE = {k: getattr(R, k) for k in dir(R) if k.isupper()}
WORK = os.path.join(os.path.dirname(HERE), "_work_sweep_r.fem")
A120 = cmath.exp(2j * math.pi / 3)


def sv(v):
    return (2 / 3) * (v[0] + A120 * v[1] + A120 ** 2 * v[2])


def gap_line_torque():
    """Rotor torque from the stress tensor on circles in the middle of both gaps."""
    total = 0.0
    for sign, rg in ((+1, 0.5 * (R.R_HAL_O + R.R_ST_I)), (-1, 0.5 * (R.R_ST_O + R.R_RE_I))):
        n = max(36, int(math.ceil(2 * math.pi * rg / 5.0)))      # <= 5 mm chords
        for i in range(n + 1):
            a = 2 * math.pi * i / n
            femm.mo_addcontour(rg * math.cos(a), rg * math.sin(a))
        total += sign * femm.mo_lineintegral(4)[0]                # torque on the enclosed region
        femm.mo_clearcontour()
    return total


def evaluate(cid, over, variant, notes=""):
    for k, v in BASE.items():
        setattr(R, k, v)
    for k, v in over.items():
        setattr(R, k, v)
    R.update()
    m = RM.Model()
    pp = R.POLE_PAIRS
    i_pk = R.I_RATED_RMS * math.sqrt(2)
    i_f = R.I_FIELD_RATED
    # rotor flux angle / direction
    m.build_and_solve(0.0, (0, 0, 0), i_f, True, WORK)
    d0 = cmath.phase(sv(m.flux_linkages()))
    m.build_and_solve(2.0, (0, 0, 0), i_f, True, WORK)
    sgn = 1.0 if cmath.phase(sv(m.flux_linkages()) / cmath.exp(1j * d0)) > 0 else -1.0

    def cur(th, amp):
        a = d0 + sgn * pp * math.radians(th) + sgn * math.pi / 2
        return [amp * math.cos(a - k * 2 * math.pi / 3) for k in range(3)]

    slot = 360.0 / R.N_SLOTS
    pos = [slot * k / 3 for k in range(3)]
    t_on, t_off, t_line = [], [], []
    for th in pos:
        m.build_and_solve(th, cur(th, i_pk), i_f, True, WORK)
        t_on.append(m.torque())
        t_line.append(gap_line_torque())
        m.build_and_solve(th, cur(th, i_pk), 0.0, True, WORK)
        t_off.append(m.torque())
    t_r, t_0 = sum(t_on) / 3, sum(t_off) / 3
    t_chk = sum(t_line) / 3
    used = m.build_and_solve(pos[1], cur(pos[1], 2 * i_pk), R.I_FIELD_BOOST, True, WORK)
    b = m.b_report(used)
    b_rated_teeth = None
    psi = {}
    for lab, f in (("+", R.I_FIELD_BOOST), ("0", 0.0), ("-", -R.I_FIELD_BOOST)):
        m.build_and_solve(0.0, (0, 0, 0), f, True, WORK)
        psi[lab] = abs(sv(m.flux_linkages()))
    m.build_and_solve(pos[0], cur(pos[0], i_pk), i_f, True, WORK)
    b_rated_teeth = m.b_report(pos[0])["stator_body"]
    # size the active length for 14.2 N*m
    scale = C.T_TARGET / t_r if t_r > 0 else 1.0
    R.L_ACTIVE *= scale
    R.update()
    me = R.mass_estimate()
    active = sum(v for k, v in me.items() if k in ("halbach", "outer_pm", "stator_teeth", "stator_copper",
                                                   "rotor_poles", "field_copper", "back_iron", "carriers"))
    l_total = R.L_ACTIVE + 2 * (R.END_TURN + 5.0 + R.T_END_PLATE) + R.T_END_DISC + 12.0
    mass = active + C.shell_mass(R.R_HOUSING[1], l_total)
    w = R.SPEED_RATED_RPM * 2 * math.pi / 60
    p_cu = 3 * R.I_RATED_RMS ** 2 * R.stator_phase_resistance()
    p_f = R.I_FIELD_RATED ** 2 * R.field_resistance()
    p_fe = C.iron_loss_W(pp * R.SPEED_RATED_RPM / 60, b_rated_teeth, me["stator_teeth"])
    p_out = C.T_TARGET * w
    row = dict(id=cid, sketch="1 radial", variant=variant, slots=R.N_SLOTS, poles=R.N_POLES,
               gap_mm=R.AIRGAP, magnet_mm=f"{R.T_HALBACH:g}/{R.T_PM_OUT:g}",
               rotor_em_path=over.get("_path", "series"), iron_layer="-",
               torque_Nm=C.T_TARGET, torque_check_Nm=t_chk * scale,
               torque_check_dev=t_chk / t_r - 1 if t_r else 0.0,
               em_share=(t_r - t_0) / t_r if t_r else 0.0,
               field_boost_pct=100 * (psi["+"] / psi["0"] - 1), field_weaken_pct=100 * (1 - psi["-"] / psi["0"]),
               field_W=p_f, b_peak_T=max(b[k] for k in ("stator_face", "stator_body", "rotor_face",
                                                        "rotor_body", "back_iron")),
               mass_kg=mass, Nm_per_kg=C.T_TARGET / mass, P_cu_W=p_cu, P_fe_W=p_fe,
               efficiency=p_out / (p_out + p_cu + p_f + p_fe),
               notes=f"L={R.L_ACTIVE:.0f}mm; face/body B {b['stator_face']:.2f}/{b['stator_body']:.2f}; {notes}")
    return C.judge(row)
