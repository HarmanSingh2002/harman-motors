"""
Wireless power link (IPT) + rotor field driver design for the axial Harman
motors a2t / h3 / ev1 -- one common module.

Chain:  48 V bus -> full-bridge 100 kHz (phase-shift control) -> series C1 ->
        TX pancake coil | 2 mm air gap | RX coil -> series C2 -> full-bridge
        synchronous rectifier -> 36 V rotor DC bus -> 4-switch H-bridge
        (PWM current control, bidirectional: -4 A weakening ... +8 A boost)
        -> rotor field coils.  Rotor bus voltage is regulated by the stator-side
        phase shift, using the existing optical data link for feedback.

The coupler (L1, L2, M, aluminium shield eddy-current ESR, ferrite flux
density) is solved with FEMM (axisymmetric, 100 kHz) for the chosen turns;
everything else is circuit design.

Run:  python 02_femm/ipt_link_design.py      -> ipt_link.json
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params as P  # noqa: E402
from femm import FemmSession  # noqa: E402

PORT = 48016
F_SW = P.IPT_FREQ
V_BUS = P.V_DC
V_ROTOR_MAX = 40.0              # rotor DC bus ceiling (60 V parts); scheduled with the field voltage
N_TX, N_RX = 4, 5
LITZ_MM2 = 4.0                  # litz cross-section (e.g. 800 x 0.08 mm)
RAC_FACTOR = 1.4                # litz ac/dc at 100 kHz incl. proximity
RHO_CU_100C = 1.72e-8 * (1 + 0.0039 * 80)
# ferrite (MnZn, N87-class) Steinmetz at 100 C: Pv [W/m^3] = k f^a B^b
STEIN = (1.5, 1.35, 2.6)        # gives ~90 kW/m^3 at 100 kHz, 100 mT
# semiconductors
RDS_TX = 4.0e-3                 # 100 V MOSFET (TOLL / PQFN class), hot
RDS_SR = 2.5e-3                 # 60 V MOSFET, synchronous rectifier, hot
RDS_HB = 2.5e-3                 # 60 V MOSFET, rotor H-bridge, hot
QG_LOSS_W = 0.25                # gate drive per bridge
F_HB = 20e3                     # rotor H-bridge PWM frequency
T_SW_HB = 30e-9                 # rise+fall per edge (hard switched)
DESIGNS = ("a2t", "h3", "ev1")


def coupler():
    f = FemmSession(port=PORT, headless=True)
    f.newdocument(0)
    f.mi_probdef(F_SW, "millimeters", "axi", 1e-8, 0, 30)
    f.mi_getmaterial("Air")
    f.mi_getmaterial("Aluminum, 6061-T6")
    f.mi_addmaterial("Ferrite", 2000, 2000, 0, 0, 0)
    f.mi_addmaterial("Litz", 1, 1, 0, 0, 0)
    f.mi_addcircprop("TX", 0, 1)
    f.mi_addcircprop("RX", 0, 1)
    z_cap = (P.Z_DRUM_0, 0.0)
    z_rx_fe = (P.Z_DRUM_0 - P.IPT_FERRITE_T, P.Z_DRUM_0)
    z_rx = (z_rx_fe[0] - P.IPT_COIL_T, z_rx_fe[0])
    z_tx = (z_rx[0] - P.IPT_GAP - P.IPT_COIL_T, z_rx[0] - P.IPT_GAP)
    z_tx_fe = (z_tx[0] - P.IPT_FERRITE_T, z_tx[0])
    z_fl = (z_tx_fe[0] - P.FLANGE_T, z_tx_fe[0])

    def block(r0, r1, z, mat, mesh, circ="<None>", turns=0):
        f.mi_drawrectangle(r0, z[0], r1, z[1])
        rc, zc = 0.5 * (r0 + r1), 0.5 * (z[0] + z[1])
        f.mi_addblocklabel(rc, zc)
        f.mi_selectlabel(rc, zc)
        f.mi_setblockprop(mat, 0, mesh, circ, 0, 0, turns)
        f.mi_clearselected()

    block(P.BRG_OD / 2, P.R_DRUM_O, z_cap, "Aluminum, 6061-T6", 0.25)
    block(P.R_AXLE_O, P.R_FLANGE_O, z_fl, "Aluminum, 6061-T6", 0.25)
    block(*P.R_IPT_FERRITE, z_rx_fe, "Ferrite", 0.4)
    block(*P.R_IPT_FERRITE, z_tx_fe, "Ferrite", 0.4)
    block(*P.R_IPT_COIL, z_rx, "Litz", 0.4, "RX", N_RX)
    block(*P.R_IPT_COIL, z_tx, "Litz", 0.4, "TX", N_TX)
    f.mi_addblocklabel(150.0, 60.0)
    f.mi_selectlabel(150.0, 60.0)
    f.mi_setblockprop("Air", 1, 0, "<None>", 0, 0, 0)
    f.mi_clearselected()
    f.mi_makeABC(7, 260.0, 0.0, -12.0, 0)
    path = os.path.join(HERE, "ipt_link.fem").replace("\\", "/")

    def solve(i_tx, i_rx):
        f.mi_modifycircprop("TX", 1, i_tx)
        f.mi_modifycircprop("RX", 1, i_rx)
        f.mi_saveas(path)
        f.mi_analyze(1)
        f.mi_loadsolution()
        tx = f.mo_getcircuitproperties("TX")
        rx = f.mo_getcircuitproperties("RX")
        f.mo_groupselectblock(0)
        loss = f.mo_blockintegral(6)
        f.mo_clearblock()
        # peak |B| along the ferrite mid-planes (per ampere peak)
        bmax = 0.0
        for z in (z_rx_fe, z_tx_fe):
            for i in range(25):
                r = P.R_IPT_FERRITE[0] + (i + 0.5) * (P.R_IPT_FERRITE[1] - P.R_IPT_FERRITE[0]) / 25
                b = f.mo_getb(r, 0.5 * (z[0] + z[1]))
                bmax = max(bmax, math.hypot(abs(complex(b[0])), abs(complex(b[1]))))
        return complex(tx[2]), complex(rx[2]), complex(loss).real, bmax

    a = solve(0.0, 1.0)
    b = solve(1.0, 0.0)
    c = solve(1.0, 1.0)            # both coils in phase (for the combined ferrite flux)
    f.close()
    l1, l2 = b[0].real, a[1].real
    m = 0.5 * (abs(b[1].real) + abs(a[0].real))
    return dict(L1=l1, L2=l2, M=m, k=m / math.sqrt(l1 * l2), esr_tx=2 * b[2], esr_rx=2 * a[2],
                b_ferrite_per_A_both=c[3], b_ferrite_per_A_tx=b[3])


def field_coil(tag):
    r = json.load(open(os.path.join(HERE, f"results_{tag}.json")))
    fr = json.load(open(os.path.join(HERE, f"field_range_{tag}.json"))) if tag == "a2t" else None
    p_f = r["electrical"]["P_field_W"]
    i_f = r["params"]["I_field"]
    return dict(R_field_ohm=p_f / i_f ** 2, I_rated=i_f, P_rated=p_f, field_range=bool(fr))


def operating_point(cp, p_load, i_field, r_field):
    """One steady state of the chain for a field current i_field (A, sign free).
    Rotor bus set-point: 30 % PWM headroom over the field voltage (fast current
    steps), at least 16 V, at most V_ROTOR_MAX -- keeps the SS primary current
    (I1 = V2 / wM) low at rated field."""
    w = 2 * math.pi * F_SW
    V_ROTOR = min(V_ROTOR_MAX, max(16.0, 1.3 * abs(i_field) * r_field + 2.0))
    # rotor H-bridge: average output voltage, conduction (2 devices on), switching
    v_f = abs(i_field) * r_field
    p_hb = 2 * i_field ** 2 * RDS_HB + V_ROTOR * abs(i_field) * T_SW_HB * F_HB * 2 + QG_LOSS_W
    p_dc = v_f * abs(i_field) + p_hb                       # from the rotor bus
    i_dc = p_dc / V_ROTOR
    # synchronous rectifier: secondary is ~sinusoidal current, square voltage
    v2 = 2 * math.sqrt(2) / math.pi * V_ROTOR              # fundamental rms
    i2 = math.pi / (2 * math.sqrt(2)) * i_dc               # rms of the rectified sine
    p_sr = 2 * i2 ** 2 * RDS_SR + QG_LOSS_W
    r_litz = RHO_CU_100C * N_RX * 2 * math.pi * 0.5e-3 * sum(P.R_IPT_COIL) / (LITZ_MM2 * 1e-6) * RAC_FACTOR
    p2_needed = p_dc + p_sr + i2 ** 2 * (r_litz + cp["esr_rx"])
    i2 = p2_needed / v2                                    # refine with losses
    # series-series at resonance: I2 = V1 / (w M), I1 = V2 / (w M)
    v1 = i2 * w * cp["M"]
    i1 = (v2 + i2 * (r_litz + cp["esr_rx"])) / (w * cp["M"])
    v1_max = 2 * math.sqrt(2) / math.pi * V_BUS
    phase_shift_duty = min(1.0, v1 / v1_max)              # d: V1 = d * V1_max (approx.)
    p_tx_cond = 2 * i1 ** 2 * RDS_TX
    p_litz_tx = i1 ** 2 * (r_litz + cp["esr_tx"])
    # ferrite: flux ~ (N1 I1 + N2 I2) per-ampere-turn result of the FEMM solve
    b_fe = cp["b_ferrite_per_A_both"] * math.sqrt(2) * 0.5 * (i1 + i2)
    vol_fe = 2 * math.pi * (P.R_IPT_FERRITE[1] ** 2 - P.R_IPT_FERRITE[0] ** 2) * P.IPT_FERRITE_T * 1e-9
    p_fe = STEIN[0] * F_SW ** STEIN[1] * b_fe ** STEIN[2] * vol_fe
    p_in = p_dc + p_sr + i2 ** 2 * (r_litz + cp["esr_rx"]) + p_litz_tx + p_tx_cond + QG_LOSS_W + p_fe
    return dict(V_rotor_bus=V_ROTOR, I_field=i_field, V_field=v_f, P_field=v_f * abs(i_field), P_rotor_bus=p_dc,
                I_dc=i_dc, I2_rms=i2, I1_rms=i1, V1_rms=v1, duty=phase_shift_duty,
                feasible=v1 <= v1_max, B_ferrite_pk_T=b_fe,
                losses=dict(h_bridge=p_hb, rectifier=p_sr, litz=i1 ** 2 * r_litz + i2 ** 2 * r_litz,
                            shields=i1 ** 2 * cp["esr_tx"] + i2 ** 2 * cp["esr_rx"],
                            tx_bridge=p_tx_cond + QG_LOSS_W, ferrite=p_fe),
                P_in_48V=p_in, eff_link=v_f * abs(i_field) / p_in if i_field else 0.0,
                V_C1_rms=i1 / (w * (1 / (w * w * cp["L1"]))), V_C2_rms=i2 * w * cp["L2"])


def main():
    cp = coupler()
    w = 2 * math.pi * F_SW
    out = dict(chain="48 V full bridge 100 kHz -> SS-compensated coupler -> sync. rectifier -> "
                     f"16-{V_ROTOR_MAX:.0f} V scheduled rotor bus -> H-bridge -> field coils",
               turns=[N_TX, N_RX], litz_mm2=LITZ_MM2, coupler=cp,
               C1_nF=1e9 / (w * w * cp["L1"]), C2_nF=1e9 / (w * w * cp["L2"]), designs={})
    print(f"coupler {N_TX}:{N_RX} turns: L1 {cp['L1'] * 1e6:.2f} uH, L2 {cp['L2'] * 1e6:.2f} uH, "
          f"M {cp['M'] * 1e6:.2f} uH, k {cp['k']:.3f}, shield ESR {cp['esr_tx'] * 1e3:.0f} / "
          f"{cp['esr_rx'] * 1e3:.0f} mohm, C1 {out['C1_nF']:.0f} nF, C2 {out['C2_nF']:.0f} nF")
    for tag in DESIGNS:
        fc = field_coil(tag)
        r_hot = fc["R_field_ohm"] * (1 + 0.0039 * (150 - 85)) / 1.0    # worst case: 150 C rotor coils
        d = dict(field_coil=fc, R_field_hot_150C_ohm=r_hot, points={})
        for name, i_f, rf in (("rated", fc["I_rated"], fc["R_field_ohm"]),
                              ("boost +8 A (hot 150 C)", 2 * fc["I_rated"], r_hot),
                              ("weakening -4 A", -4.0, fc["R_field_ohm"])):
            op = operating_point(cp, None, i_f, rf)
            d["points"][name] = op
            print(f"  {tag:4s} {name:24s}: field {op['V_field']:5.1f} V x {abs(i_f):4.2f} A = "
                  f"{op['P_field']:6.1f} W | bus {op['V_rotor_bus']:4.1f} V {op['P_rotor_bus']:6.1f} W | I1 {op['I1_rms']:4.1f} A "
                  f"I2 {op['I2_rms']:4.1f} A rms | duty {op['duty']:.2f} {'OK' if op['feasible'] else 'OVER'} | "
                  f"ferrite {op['B_ferrite_pk_T'] * 1e3:4.0f} mT | link eff {100 * op['eff_link']:4.1f} % "
                  f"| loss {op['P_in_48V'] - op['P_field']:4.1f} W")
        out["designs"][tag] = d
    json.dump(out, open(os.path.join(HERE, "ipt_link.json"), "w"), indent=1)
    print("wrote ipt_link.json")


if __name__ == "__main__":
    main()
