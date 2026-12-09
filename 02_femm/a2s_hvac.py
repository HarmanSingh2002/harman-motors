"""
A2-S for HVAC fans: 230 / 400 V rewind, efficiency maps over the fan speed range,
comparison with IE5 / EC reference values, and a 50 000 h life analysis.

Electromagnetics are reused from the validated 48 V FEMM results
(results_a2s.json); a rewind keeps the ampere-turns and the copper window, so
psi ~ N, L ~ N^2, R ~ N^2 / fill, I ~ 1/N.  Iron + magnet losses vs current
come from 02_femm/a2s_partload_loss.py (FEMM at 0 / 50 / 100 % current), scaled
to the full-resolution rated values.  The machine stays dual three-phase
(6-phase, FEMM-validated); each 3-phase set has its own inverter bridge.

Fan load: torque ~ speed^2, 22.35 N*m at 1500 rpm (3.51 kW shaft).

Drive model (assumptions, stated in ASSUME): 2-level SiC inverters at 16 kHz,
6-pulse diode rectifier (3~ 400 V) or bridge + boost PFC to 400 V DC (1~ 230 V),
EMI filter, 4 W control / auxiliary supply.

Life: bearing fatigue (ISO 281 basic L10) and grease life (NSK formula for
sealed ball bearings), insulation thermal life (Arrhenius 10 K rule, class H),
magnets, structure, tip-ball guides, DC-link capacitors.  Temperatures from the
thermal network (thermal.json, a2s "improved", 40 C ambient, NO airflow credit)
scaled with the loss at each duty point.

Run:  python 02_femm/a2s_hvac.py
Writes 02_femm/results_a2s_hvac.json, a2s_hvac.png
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import structural_check as SC  # noqa: E402  (l10_hours, deep_groove_P, hertz_ball_groove, BRG)
import thermal_network as _TNM  # noqa: E402

P_A2S = _TNM.load_params("a2s")

RES = json.load(open(os.path.join(HERE, "results_a2s.json")))
PL = json.load(open(os.path.join(HERE, "a2s_partload_loss.json")))
TH = json.load(open(os.path.join(HERE, "thermal.json")))["a2s"]["improved"]
STR = json.load(open(os.path.join(HERE, "structural.json")))["a2s"]
OUT = os.path.join(HERE, "results_a2s_hvac.json")

# ---------------------------------------------------------------- base machine (48 V FEMM)
E = RES["electrical"]
T_R = RES["rotation"]["mean"]                     # 22.35 N*m
I_R = RES["params"]["I_rated_rms"]                # 36.48 A rms per phase (6 phases)
KT = T_R / I_R                                    # N*m per phase-A rms (linear: peak case 0.613 too)
N_R = 1500.0
P = 10                                            # pole pairs
N_PH = 6
R85 = E["R_phase_ohm"]                            # ohm at 85 C, 11 turns x 4 coils/path, 2 paths
LQ = E["L_q_H"]
PSI_M = E["psi_m_Wb"]                             # phase flux-linkage amplitude (EMF = w psi)
N_SER0 = 44                                       # series turns per phase (11 x 8 coils / 2 paths)
FILL0 = 0.50
A_COIL = 72e-6                                    # coil window (one side) [m^2]
COILS_PH = 8
IRON_FULL = dict(stator=RES["iron_loss"]["stator_teeth_W"]["total"], pole=RES["iron_loss"]["rotor_W"]["pole"],
                 back_iron=RES["iron_loss"]["rotor_W"]["back_iron"], magnets=RES["iron_loss"]["rotor_W"]["magnets"])

ASSUME = dict(
    fan="backward-curved plug fan, T ~ n^2, 22.35 N*m at 1500 rpm (3.51 kW shaft); impeller 7 kg on the drum, "
        "centre of mass 40 mm outboard of bearing B, balance G6.3, axial thrust 100 N at 1500 rpm (~ n^2)",
    duty="HVAC VAV profile: 100 % speed 10 % of hours, 80 % 30 %, 60 % 40 %, 40 % 20 %; 6000 h/year",
    bearing_friction_Nm=0.012,
    f_sw_Hz=16e3,
    inverter_400="1200 V SiC MOSFET ~75 mOhm (0.11 Ohm hot), Eoss 16 uJ at 540 V, 10 uJ/A at 540 V",
    inverter_230="650 V SiC MOSFET ~60 mOhm (0.085 Ohm hot), Eoss 9 uJ at 400 V, 6 uJ/A at 400 V",
    rectifier_3ph="6-pulse diode bridge 2 x 0.85 V, DC choke 0.3 Ohm, EMI filter 0.3 %",
    pfc_1ph="bridge 2 x 0.9 V + boost PFC (1.0 % + 1.5 W + 0.05 Ohm x I^2), EMI filter 0.3 %",
    aux_W=4.0,
    fill_note="round enamelled wire, grade 2 + phase separators: copper fill 0.47 (400 V) / 0.48 (230 V) vs 0.50",
    thermal="thermal.json a2s improved (40 C ambient, natural convection on the rotating drum, no airflow credit); "
            "temperature rises scale with motor loss",
)

VARIANTS = {
    "400V": dict(label="3~ 400 V", vdc_nom=540.0, vdc_min=460.0, fill=0.47, front="3ph",
                 r_on=0.11, eoss=16e-6, ek=10e-6, v_ref=540.0),
    "230V": dict(label="1~ 230 V (PFC 400 V DC)", vdc_nom=400.0, vdc_min=385.0, fill=0.48, front="pfc",
                 r_on=0.085, eoss=9e-6, ek=6e-6, v_ref=400.0),
}


def rewind(v):
    """Turns per coil (all 8 coils of a phase in series) so that the rated point at 1500 rpm
    needs <= 92 % of the linear SVPWM voltage (0.95 Vdc_min / sqrt 3)."""
    v_lim = 0.95 * v["vdc_min"] / math.sqrt(3)
    v_req0 = E["phase_voltage_pk_V"]                     # 48 V winding, rated point
    n_ser = N_SER0 * 0.92 * v_lim / v_req0
    t = int(math.floor(n_ser / COILS_PH))
    k = t * COILS_PH / N_SER0
    a_wire = A_COIL * v["fill"] / t
    v.update(turns_per_coil=t, k=k, series_turns=t * COILS_PH, paths=1, v_lim=v_lim,
             I_rated=I_R / k, R85=R85 * k * k * FILL0 / v["fill"], Lq=LQ * k * k, psi=PSI_M * k,
             wire_mm=math.sqrt(4 * a_wire / math.pi) * 1e3, a_wire_mm2=a_wire * 1e6)
    return v


def v_phase(v, n, T):
    """Phase voltage amplitude needed (Id = 0) at speed n [rpm], torque T."""
    w = P * n * 2 * math.pi / 60
    iq = math.sqrt(2) * T / KT / v["k"]
    vq = w * v["psi"] + v["R85"] * iq
    vd = w * v["Lq"] * iq
    return math.hypot(vd, vq)


# ---------------------------------------------------------------- iron / magnet losses
SPEEDS_PL = np.array(PL["speeds"], float)


def _component(comp, s, n):
    pts = []
    for key in ("0.0", "0.5", "1.0"):
        row = PL["losses"][key]
        pts.append(np.interp(n, SPEEDS_PL, [row[str(int(x))][comp] for x in SPEEDS_PL]))
    a = pts[0]
    c = 2 * (pts[2] - 2 * pts[1] + pts[0])            # quadratic through s = 0, 0.5, 1
    b = pts[2] - a - c
    quick_rated = PL["losses"]["1.0"]["1500"][comp]
    scale = IRON_FULL[comp] / quick_rated if quick_rated > 1e-9 else 1.0
    return max(0.0, (a + b * s + c * s * s)) * scale


def core_loss(s, n):
    """Iron + magnet loss [W] at current fraction s of rated, speed n (extrapolated below 150 rpm)."""
    if n < SPEEDS_PL[0]:
        return core_loss(s, SPEEDS_PL[0]) * (n / SPEEDS_PL[0]) ** 1.5
    return sum(_component(c, s, n) for c in IRON_FULL)


def motor(v, n, T, t_coil=None):
    w = n * 2 * math.pi / 60
    i = T / KT / v["k"]
    s = T / T_R
    tc = 85.0 if t_coil is None else t_coil
    p_cu = N_PH * v["R85"] * (1 + 0.0039 * (tc - 85)) * i * i
    p_fe = core_loss(s, n)
    p_mech = ASSUME["bearing_friction_Nm"] * w
    p_out = T * w
    return dict(P_out=p_out, P_cu=p_cu, P_fe=p_fe, P_mech=p_mech, I=i,
                P_loss=p_cu + p_fe + p_mech, eta=p_out / (p_out + p_cu + p_fe + p_mech) if p_out > 0 else 0.0)


def drive(v, m):
    """Inverter + front end + aux [W] for the motor operating point m."""
    i = m["I"]
    vdc = v["vdc_nom"]
    i_avg = 2 * math.sqrt(2) / math.pi * i
    p_cond = N_PH * v["r_on"] * i * i
    eoss = v["eoss"] * (vdc / v["v_ref"]) ** 1.5
    p_sw = N_PH * ASSUME["f_sw_Hz"] * (eoss + v["ek"] * (vdc / v["v_ref"]) * i_avg)
    p_dc = m["P_out"] + m["P_loss"] + p_cond + p_sw
    if v["front"] == "3ph":
        idc = p_dc / vdc
        p_front = 2 * 0.85 * idc + 0.3 * idc * idc + 0.003 * p_dc
    else:
        i_in = p_dc / (230.0 * 0.99)
        p_front = 2 * 0.9 * 0.9 * i_in + 1.5 + 0.010 * p_dc + 0.05 * i_in * i_in + 0.003 * p_dc
    p_drive = p_cond + p_sw + p_front + ASSUME["aux_W"]
    p_in = m["P_out"] + m["P_loss"] + p_drive
    return dict(P_inv=p_cond + p_sw, P_front=p_front, P_drive=p_drive, P_in=p_in,
                eta_sys=m["P_out"] / p_in if m["P_out"] > 0 else 0.0)


def coil_temp(m, t_amb=40.0):
    """Winding average temperature from the thermal network, rise scaled with motor loss."""
    return t_amb + (TH["stator_coil_max_C"] - 40.0) * m["P_loss"] / TH["rated_loss_W"]


def point(v, n, T, t_amb=40.0):
    m = motor(v, n, T)
    for _ in range(3):                                   # copper resistance at its own temperature
        m = motor(v, n, T, coil_temp(m, t_amb))
    d = drive(v, m)
    m.update(d)
    m["V_need"] = v_phase(v, n, T)
    m["feasible"] = m["V_need"] <= v["v_lim"] * 1.0001
    m["T_coil"] = coil_temp(m, t_amb)
    return m


# ---------------------------------------------------------------- references
def ie_ref(p_kw):
    """IEC 60034-30-1 nominal efficiencies, 4-pole 50 Hz, log-interpolated 3 .. 4 kW.
    IE5: losses 20 % below IE4 (definition of the IE5 class)."""
    x = math.log10(p_kw / 3.0) / math.log10(4.0 / 3.0)
    ie3 = 87.7 + (88.6 - 87.7) * x
    ie4 = 90.4 + (91.1 - 90.4) * x
    ie5 = 100 - 0.8 * (100 - ie4)
    return dict(IE3=ie3, IE4=ie4, IE5=ie5)


def ref_partload(eta_rated, n_frac, ec_drive=None):
    """Generic part-load model of a reference motor (assumption: rated losses 50 % copper ~ T^2,
    40 % iron ~ n^1.5, 10 % friction/windage ~ n^2) on the fan curve; optional EC electronics
    (rated efficiency ec_drive, losses 15 % fixed / 85 % ~ P)."""
    p_r = 3.511e3
    l_r = p_r * (1 / eta_rated - 1)
    p = p_r * n_frac ** 3
    t = n_frac ** 2
    loss = l_r * (0.5 * t * t + 0.4 * n_frac ** 1.5 + 0.1 * n_frac ** 2)
    out = p / (p + loss)
    if ec_drive:
        ld_r = (p_r + l_r) * (1 / ec_drive - 1)
        ld = ld_r * (0.15 + 0.85 * (p + loss) / (p_r + l_r))
        out = p / (p + loss + ld)
    return out


# ---------------------------------------------------------------- life
DUTY_VAV = [(1.0, 0.10), (0.8, 0.30), (0.6, 0.40), (0.4, 0.20)]
DUTY_FULL = [(1.0, 1.0)]                         # constant full speed (CAV fan, 24/7)
DUTY = DUTY_VAV
HOURS = 50000.0
M_ROT, M_IMP = 4.5, 7.0                          # rotating motor mass (CAD, refined A2-S), impeller
SPAN, OVERHANG = 0.062, 0.040                    # bearing span (params Z_BRG, 6006), impeller CG beyond bearing B
PRELOAD = STR["housing"]["required_preload_N"]
BEARING = dict(name="6006-2Z", C=13.8e3, C0=8.3e3, n_lim=14000.0,
               grease="long-life polyurea; life from the NSK wide-range-grease formula (proxy)")
BEARING_V1 = dict(name="61906", C=7.28e3, C0=4.55e3, n_lim=11000.0, grease="general purpose")
# fan airflow credit (assumptions): air over drum / end caps at 6 m/s x (n / 1500); finned aluminium
# heatsink on the axle at the mount (in the fan inlet stream) G_HS x (n / 1500)^0.8 + 1 W/K mount conduction
V_AIR = 6.0
G_HS = 3.0                                      # W/K at 1500 rpm (sized below for bearings <= 60 C)


def grease_life(n, t_brg, n_lim, wide=False):
    """NSK formula for sealed deep-groove ball bearings [h] (general-purpose / wide-range grease)."""
    r = n / n_lim
    if wide:
        return 10 ** (6.12 - 1.4 * r - (0.018 - 0.006 * r) * t_brg)
    return 10 ** (6.54 - 2.6 * r - (0.025 - 0.012 * r) * t_brg)


_TN = {}


def thermal(m, nf, t_amb=40.0, airflow=True, g_hs=None):
    """Node temperatures [C] from thermal_network.py ("improved" = alu hub spider), losses of the
    operating point m distributed like the rated loss vector; optional fan airflow credit."""
    import thermal_network as TN
    if not _TN:
        Pa = TN.load_params("a2s")
        nodes, cap, idx, G, amb, cool, info = TN.build("a2s", "improved", Pa, RES)
        q0 = TN.losses("a2s", Pa, RES, np.full(len(nodes), 85.0), idx)
        coil = np.array([n.endswith("_coil") for n in nodes])
        _TN.update(nodes=nodes, idx=idx, G=G, amb=amb, cool=cool, info=info, q0=q0, coil=coil, TN=TN)
    t = _TN
    q = t["q0"].copy()
    q[t["coil"]] *= m["P_cu"] / max(t["q0"][t["coil"]].sum(), 1e-9)
    q[~t["coil"]] *= (m["P_fe"] + m["P_mech"]) / max(t["q0"][~t["coil"]].sum(), 1e-9)
    amb = dict(t["amb"])
    if airflow:
        v = V_AIR * nf
        nu_air, k_air, L = 1.6e-5, 0.027, 0.07
        h_f = 0.037 * (v * L / nu_air) ** 0.8 * 0.89 * k_air / L if v > 0 else 0.0
        for k, h_rot in (("drum", t["info"]["h_drum"]), ("end_A", t["info"]["h_cap"]), ("end_B", t["info"]["h_cap"])):
            amb[k] *= math.hypot(h_rot, h_f) / h_rot
        amb["axle"] = amb["axle"] + (G_HS if g_hs is None else g_hs) * nf ** 0.8
    T = t["TN"].steady(t["nodes"], t["idx"], t["G"], amb, t["cool"], lambda T: q)
    T = T - t["TN"].T_AMB + t_amb
    out = {n: float(T[i]) for i, n in enumerate(t["nodes"])}
    out["bearing"] = 0.5 * (out["axle"] + 0.5 * (out["end_A"] + out["end_B"]))   # inner ring on axle, outer in cap
    return out


def bearing_loads(nf):
    g = 9.81
    w = N_R * nf * 2 * math.pi / 60
    f_imp = M_IMP * g + M_IMP * 6.3e-3 * w                  # weight + G6.3 unbalance (in phase: worst case)
    r_b = M_ROT * g / 2 + f_imp * (SPAN + OVERHANG) / SPAN
    r_a = abs(M_ROT * g / 2 - f_imp * OVERHANG / SPAN)
    return r_a, r_b, PRELOAD + 100.0 * nf * nf             # bearing B: preload + fan thrust


def life(v, duty=DUTY_VAV, t_amb=40.0, brg=BEARING, airflow=True, g_hs=None):
    out = dict(points=[], bearing=brg["name"], airflow=airflow, t_amb=t_amb)
    inv = dict(l10=0.0, grease=0.0, grease_wide=0.0, insul=0.0)
    for nf, frac in duty:
        n, T = N_R * nf, T_R * nf * nf
        m = point(v, n, T, t_amb)
        th = thermal(m, nf, t_amb, airflow, g_hs)
        r_a, r_b, fa = bearing_loads(nf)
        p_b = SC.deep_groove_P(r_b, fa, brg["C0"])
        p_a = SC.deep_groove_P(r_a, PRELOAD, brg["C0"])
        l10 = (SC.l10_hours(brg["C"], p_b, n) ** -1.1 + SC.l10_hours(brg["C"], p_a, n) ** -1.1) ** (-1 / 1.1)
        t_coil = max(th[k] for k in th if k.endswith("_coil"))
        t_hs = t_coil + 0.15 * (t_coil - t_amb)
        l_ins = 20000.0 * 2 ** ((180.0 - t_hs) / 10.0)       # class H: TI 180 C at 20 000 h
        t_pm = max(th["rotor_2_iron"], th["end_A"])
        gl = grease_life(n, th["bearing"], brg["n_lim"])
        glw = grease_life(n, th["bearing"], brg["n_lim"], wide=True)
        out["points"].append(dict(speed_frac=nf, rpm=n, torque=T, hours_frac=frac, P_loss=m["P_loss"],
                                  T_coil=t_coil, T_hotspot=t_hs, T_axle=th["axle"], T_bearing=th["bearing"],
                                  T_magnet=t_pm, F_r_B=r_b, F_a_B=fa, P_eq_B=p_b, L10_h=l10, grease_h=gl,
                                  grease_wide_h=glw, insulation_h=l_ins))
        inv["l10"] += frac / l10
        inv["grease"] += frac / gl
        inv["grease_wide"] += frac / glw
        inv["insul"] += frac / l_ins
    out.update(L10_h=1 / inv["l10"], grease_general_h=1 / inv["grease"], grease_longlife_h=1 / inv["grease_wide"],
               insulation_h=1 / inv["insul"], magnet_max_C=max(p["T_magnet"] for p in out["points"]),
               bearing_max_C=max(p["T_bearing"] for p in out["points"]),
               coil_max_C=max(p["T_coil"] for p in out["points"]))
    out["pass_50kh"] = min(out["L10_h"], out["grease_longlife_h"], out["insulation_h"]) >= HOURS
    return out


def g_hs_for(t_target=60.0, t_amb=40.0):
    """Axle heatsink conductance [W/K at 1500 rpm] that holds the bearings at t_target at
    constant full speed (bisection)."""
    v = VARIANTS["400V"]
    m = point(v, N_R, T_R, t_amb)
    lo, hi = 0.0, 40.0
    if thermal(m, 1.0, t_amb, True, hi)["bearing"] > t_target:
        return None
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if thermal(m, 1.0, t_amb, True, mid)["bearing"] > t_target else (lo, mid)
    return hi


def axle_check():
    """Stationary axle, cantilevered from the mount flange (side A): bearing loads at A and B,
    stator weight at mid-stack, 3 g shock; 17-4PH H1150 vs the old 304 tube."""
    r_a, r_b, _ = bearing_loads(1.0)
    za = 0.5 * sum(P_A2S.Z_BRG_A) * 1e-3
    zb = 0.5 * sum(P_A2S.Z_BRG_B) * 1e-3
    z0 = za - 0.012                                          # mount clamp ~12 mm outboard of bearing A
    m_st = 6.1 * 9.81
    M = 3.0 * (r_a * (za - z0) + r_b * (zb - z0) + m_st * (0.5 * (za + zb) - z0))
    out = {}
    for lab, d_o, d_i, sy in (("304 tube 30/20 (v1)", 30.0, 20.0, 215e6), ("17-4PH H1150 30/16 (refined)", 30.0, 16.0, 725e6)):
        Z = math.pi * ((d_o * 1e-3) ** 4 - (d_i * 1e-3) ** 4) / (32 * d_o * 1e-3)
        s = M / Z
        out[lab] = dict(moment_Nm=M, stress_MPa=s / 1e6, yield_MPa=sy / 1e6, SF=sy / s)
    return out


def sku_230_cap(i_cap=15.0):
    """1~ 230 V SKU: firmware input-current cap -> highest fan speed / shaft power on the fan curve."""
    v = VARIANTS["230V"]
    p_cap = i_cap * 230.0 * 0.99
    lo, hi = 300.0, 1500.0
    for _ in range(40):
        n = 0.5 * (lo + hi)
        lo, hi = (n, hi) if point(v, n, T_R * (n / N_R) ** 2)["P_in"] < p_cap else (lo, n)
    r = point(v, lo, T_R * (lo / N_R) ** 2)
    return dict(I_in_cap_A=i_cap, P_in_W=r["P_in"], rpm=lo, P_shaft_W=r["P_out"], eta_sys=r["eta_sys"])


# ---------------------------------------------------------------- plots
def plot(maps, fan, refs, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink2, grid = "#666666", "#e6e6e6"
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": ink2, "axes.labelcolor": ink2, "xtick.color": ink2,
                         "ytick.color": ink2, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
                         "legend.frameon": False})
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.4))
    n, t = maps["speed"], maps["torque"]
    levels = [70, 80, 85, 88, 90, 92, 93, 94, 95, 96]
    for a, key, title in ((ax[0], "eta_motor", "Motor efficiency (%)"),
                          (ax[1], "eta_sys_400V", "System efficiency, 3~ 400 V incl. drive (%)")):
        z = np.array(maps[key]) * 100
        z = np.where(np.array(maps["feasible_400V"]), z, np.nan)
        cf = a.contourf(n, t, z, levels=[60] + levels + [100], cmap="Blues", extend="neither")
        cs = a.contour(n, t, z, levels=levels, colors="#1d3557", linewidths=0.6)
        a.clabel(cs, fmt="%d", fontsize=8)
        a.plot(fan["rpm"], fan["torque"], color="#d9581b", lw=2.2, label="fan curve (T ~ n²)")
        a.set_xlabel("speed (rpm)")
        a.set_ylabel("torque (N·m)")
        a.set_title(title)
        a.legend(loc="upper left")
    a = ax[2]
    x = fan["rpm"]
    a.plot(x, np.array(fan["eta_motor"]) * 100, color="#2370cd", lw=2, label="A2-S motor")
    a.plot(x, np.array(fan["eta_sys_400V"]) * 100, color="#2370cd", lw=2, ls="--", label="A2-S + drive, 3~ 400 V")
    a.plot(x, np.array(fan["eta_sys_230V"]) * 100, color="#2370cd", lw=1.5, ls=":", label="A2-S + drive, 1~ 230 V")
    a.plot(x, np.array(fan["ref_IE5"]) * 100, color="#9aa0a8", lw=2, label="IE5 motor reference*")
    a.plot(x, np.array(fan["ref_EC"]) * 100, color="#9aa0a8", lw=2, ls="--", label="EC system reference* (IE5 + 96 % drive)")
    a.set_ylim(60, 100)
    a.set_xlabel("fan speed (rpm)")
    a.set_ylabel("efficiency (%)")
    a.set_title("Along the fan curve")
    a.legend(loc="lower right", fontsize=8.5)
    a.grid(color=grid)
    fig.text(0.68, 0.005, "* reference part-load from a generic loss split (assumption); rated values from IEC 60034-30-1",
             fontsize=8, color=ink2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, dpi=140)


def main():
    out = dict(assumptions=ASSUME, variants={})
    for key, v in VARIANTS.items():
        v = rewind(dict(v))
        r = point(v, N_R, T_R)
        n_max = max(n for n in np.arange(1500, 3001, 10) if v_phase(v, n, T_R * (n / N_R) ** 2) <= v["v_lim"])
        out["variants"][key] = dict(winding={k: v[k] for k in ("label", "turns_per_coil", "series_turns", "paths", "k",
                                                               "I_rated", "R85", "Lq", "psi", "wire_mm", "a_wire_mm2",
                                                               "fill", "vdc_nom", "vdc_min", "v_lim")},
                                    rated={k: r[k] for k in ("P_out", "P_cu", "P_fe", "P_mech", "P_loss", "eta", "P_inv",
                                                             "P_front", "P_drive", "P_in", "eta_sys", "V_need", "T_coil")},
                                    fan_speed_limit_rpm=float(n_max))
        VARIANTS[key] = v
    p_kw = out["variants"]["400V"]["rated"]["P_out"] / 1e3
    refs = ie_ref(p_kw)
    refs.update(EC_motor_claim="> 90 % motor efficiency, external-rotor EC (ebm-papst RadiPac brochure); "
                               "GreenTech EC 'IE5-equivalent' (ebm-papst AHU brochure)",
                EC_system_ref_rated=refs["IE5"] * 0.96)
    out["references"] = refs
    # maps
    speeds = np.arange(100, 1501, 25)
    torques = np.arange(0.5, 28.01, 0.5)
    em = np.zeros((len(torques), len(speeds)))
    es = {k: np.zeros_like(em) for k in VARIANTS}
    fe = {k: np.zeros_like(em, dtype=bool) for k in VARIANTS}
    for a, T in enumerate(torques):
        for b, n in enumerate(speeds):
            for k, v in VARIANTS.items():
                r = point(v, n, T)
                es[k][a, b] = r["eta_sys"]
                fe[k][a, b] = r["feasible"]
                if k == "400V":
                    em[a, b] = r["eta"]
    maps = dict(speed=speeds.tolist(), torque=torques.tolist(), eta_motor=em.tolist(),
                **{f"eta_sys_{k}": es[k].tolist() for k in VARIANTS}, **{f"feasible_{k}": fe[k].tolist() for k in VARIANTS})
    # fan curve
    fs = np.arange(150, 1501, 50)
    fan = dict(rpm=fs.tolist(), torque=(T_R * (fs / N_R) ** 2).tolist())
    fan["eta_motor"] = [point(VARIANTS["400V"], n, T_R * (n / N_R) ** 2)["eta"] for n in fs]
    for k, v in VARIANTS.items():
        fan[f"eta_sys_{k}"] = [point(v, n, T_R * (n / N_R) ** 2)["eta_sys"] for n in fs]
        fan[f"P_in_{k}"] = [point(v, n, T_R * (n / N_R) ** 2)["P_in"] for n in fs]
    fan["ref_IE5"] = [ref_partload(refs["IE5"] / 100, n / N_R) for n in fs]
    fan["ref_EC"] = [ref_partload(refs["IE5"] / 100, n / N_R, ec_drive=0.96) for n in fs]
    out["fan_curve"] = fan
    # duty-weighted energy (6000 h / year)
    yr = {}
    for k, v in VARIANTS.items():
        e_in = sum(fr * point(v, N_R * nf, T_R * nf * nf)["P_in"] for nf, fr in DUTY) * 6000 / 1e3
        e_out = sum(fr * T_R * nf * nf * N_R * nf * 2 * math.pi / 60 for nf, fr in DUTY) * 6000 / 1e3
        yr[k] = dict(kWh_in=e_in, kWh_shaft=e_out, eta_weighted=e_out / e_in)
    e_out = yr["400V"]["kWh_shaft"]
    e_ref = sum(fr * (T_R * nf * nf * N_R * nf * 2 * math.pi / 60) / ref_partload(refs["IE5"] / 100, nf, 0.96)
                for nf, fr in DUTY) * 6000 / 1e3
    yr["EC_ref"] = dict(kWh_in=e_ref, kWh_shaft=e_out, eta_weighted=e_out / e_ref)
    out["annual_energy"] = yr
    # duty points table
    out["duty_points"] = {k: [dict(speed_frac=nf, **{kk: point(v, N_R * nf, T_R * nf * nf)[kk]
                                                     for kk in ("P_out", "P_loss", "eta", "P_drive", "eta_sys")})
                              for nf, _ in DUTY] for k, v in VARIANTS.items()}
    # life: refined A2-S (6006 + long-life grease, airflow credit) and v1 (61906, no airflow) for reference
    cases = {}
    for k, v in VARIANTS.items():
        cases[f"{k} VAV"] = life(v, DUTY_VAV)
        cases[f"{k} full speed"] = life(v, DUTY_FULL)
    cases["400V full speed, 25 C"] = life(VARIANTS["400V"], DUTY_FULL, t_amb=25.0)
    cases["v1 (61906, no airflow) VAV"] = life(VARIANTS["400V"], DUTY_VAV, brg=BEARING_V1, airflow=False)
    cases["v1 (61906, no airflow) full speed"] = life(VARIANTS["400V"], DUTY_FULL, brg=BEARING_V1, airflow=False)
    out["life"] = cases
    out["life_assumptions"] = dict(bearing=BEARING, v_air_m_s=V_AIR, axle_heatsink_W_per_K=G_HS,
                                   axle_heatsink_for_60C_W_per_K=g_hs_for(60.0), impeller_kg=M_IMP,
                                   preload_N=PRELOAD, fan_thrust_N=100.0, ambient_C=40.0)
    out["axle"] = axle_check()
    st = STR
    out["structure"] = dict(discs=st.get("discs"), tip_balls="removed (TIP_BALLS=False)",
                            end_stop=st.get("tip_balls"), bearings=st.get("bearings"), housing=st.get("housing"))
    # commercial SKUs
    r4, r2 = out["variants"]["400V"], out["variants"]["230V"]
    cap = sku_230_cap(15.0)
    out["SKUs"] = {
        "A2-S-400V": dict(supply="3~ 400 V +/-10 %, 50/60 Hz", winding=f"{r4['winding']['turns_per_coil']} turns/coil, "
                          f"Ø{r4['winding']['wire_mm']:.2f} mm, 8 coils in series per phase, dual 3-phase",
                          rated_kW=r4["rated"]["P_out"] / 1e3, rated_rpm=1500, torque_Nm=T_R,
                          eta_motor=r4["rated"]["eta"], eta_system=r4["rated"]["eta_sys"],
                          I_phase_A=r4["winding"]["I_rated"], fan_speed_limit_rpm=r4["fan_speed_limit_rpm"],
                          life_VAV=cases["400V VAV"]["pass_50kh"], life_full_speed=cases["400V full speed"]["pass_50kh"]),
        "A2-S-230V": dict(supply="1~ 230 V +/-10 %, active PFC to 400 V DC", winding=f"{r2['winding']['turns_per_coil']} turns/coil, "
                          f"Ø{r2['winding']['wire_mm']:.2f} mm, 8 coils in series per phase, dual 3-phase",
                          firmware_input_cap_A=15.0, capped_kW=cap["P_shaft_W"] / 1e3, capped_rpm=cap["rpm"],
                          eta_system_at_cap=cap["eta_sys"], eta_system_1500rpm=r2["rated"]["eta_sys"],
                          note="at 15.0 A input the fan curve stops at the capped speed; the 3.36 kW / ~1480 rpm "
                               "point corresponds to a 16.0 A cap",
                          cap_16A=sku_230_cap(16.0),
                          life_VAV=cases["230V VAV"]["pass_50kh"], life_full_speed=cases["230V full speed"]["pass_50kh"]),
    }
    json.dump(out, open(OUT, "w"), indent=1, default=float)
    plot(maps, fan, refs, os.path.join(HERE, "a2s_hvac.png"))

    # ---- summary
    print(f"references at {p_kw:.2f} kW (4-pole 50 Hz): IE3 {refs['IE3']:.1f} %, IE4 {refs['IE4']:.1f} %, "
          f"IE5 {refs['IE5']:.1f} %, EC system ref {refs['EC_system_ref_rated']:.1f} %")
    for k, r in out["variants"].items():
        w, rt = r["winding"], r["rated"]
        print(f"\n{w['label']}: {w['turns_per_coil']} turns/coil, 8 coils in series per phase ({w['series_turns']} turns), "
              f"wire {w['wire_mm']:.2f} mm, I rated {w['I_rated']:.2f} A rms x 6 phases, R {w['R85']:.3f} Ohm (85 C), "
              f"V need {rt['V_need']:.0f} / limit {w['v_lim']:.0f} V pk, fan speed limit {r['fan_speed_limit_rpm']:.0f} rpm")
        print(f"  rated 1500 rpm 22.35 N*m: motor {100 * rt['eta']:.2f} % (Cu {rt['P_cu']:.0f}, iron/PM {rt['P_fe']:.0f}, "
              f"mech {rt['P_mech']:.1f} W), drive {rt['P_drive']:.0f} W -> system {100 * rt['eta_sys']:.2f} %, "
              f"coil {rt['T_coil']:.0f} C")
        print("  fan curve: " + "  ".join(f"{int(n)}:{100 * e:.1f}/{100 * s:.1f}"
                                          for n, e, s in zip(fan["rpm"][::3], fan["eta_motor"][::3],
                                                             fan[f"eta_sys_{k}"][::3])) + "  (motor/system %)")
    print("\nlife (40 C ambient unless noted; L10 system of both bearings, grease = long-life formula):")
    for k, L in out["life"].items():
        print(f"  {k:34s}: L10 {L['L10_h']:9.0f} h | grease long-life {L['grease_longlife_h']:9.0f} h "
              f"(general {L['grease_general_h']:8.0f}) | insulation {L['insulation_h']:.1e} h | bearing max "
              f"{L['bearing_max_C']:4.1f} C, coil max {L['coil_max_C']:4.0f} C, magnets {L['magnet_max_C']:3.0f} C "
              f"-> {'PASS' if L['pass_50kh'] else 'FAIL'} 50 kh")
    print("axle heatsink for bearings <= 60 C at full speed:", out["life_assumptions"]["axle_heatsink_for_60C_W_per_K"])
    print("axle:", {k: {kk: round(vv, 1) for kk, vv in v.items()} for k, v in out["axle"].items()})
    print("SKUs:", json.dumps(out["SKUs"], indent=1, default=lambda x: round(x, 3)))
    r230 = out["variants"]["230V"]["rated"]
    print(f"1~ 230 V input current at rated: {r230['P_in'] / (230 * 0.99):.1f} A rms "
          f"(16 A circuit -> max shaft {16 * 230 * 0.99 * r230['eta_sys'] / 1e3:.2f} kW)")
    print("annual energy (6000 h): " + ", ".join(f"{k} {v['kWh_in']:.0f} kWh in, weighted eta {100 * v['eta_weighted']:.1f} %"
                                                 for k, v in yr.items()))


if __name__ == "__main__":
    main()
