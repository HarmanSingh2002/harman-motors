"""
v1 check of the inductive power transfer (IPT) coupler that feeds the rotor
field winding: axisymmetric FEMM model at the IPT frequency.

Run:  python 02_femm/ipt_coupler_check.py

Model: transmitter pancake coil + ferrite on the fixed mount flange, receiver
pancake coil + ferrite on drum end cap A, with the aluminium flange and end
cap behind them (eddy-current shields).  Reports L1, L2, M, coupling k and the
coil currents needed for the rated / boost field power with series-series
resonant compensation.  Writes ipt_coupler_<tag>.fem/.ans and results_ipt_<tag>.json (tag = params.DESIGN_TAG).
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params as P  # noqa: E402
from femm import FemmSession  # noqa: E402

PORT = 48016          # run it on its own: a second FEMM instance stalled axial_v1_check.py


def main():
    f = FemmSession(port=PORT, headless=True)
    f.newdocument(0)
    f.mi_probdef(P.IPT_FREQ, "millimeters", "axi", 1e-8, 0, 30)
    f.mi_getmaterial("Air")
    f.mi_getmaterial("Aluminum, 6061-T6")
    f.mi_addmaterial("Ferrite", 2000, 2000, 0, 0, 0)       # MnZn, linear, lossless here
    f.mi_addmaterial("Litz", 1, 1, 0, 0, 0)                # stranded, no eddy currents
    f.mi_addcircprop("TX", 0, 1)
    f.mi_addcircprop("RX", 0, 1)

    # axial stations (z), outward from end cap A at z = Z_DRUM_0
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
    block(*P.R_IPT_COIL, z_rx, "Litz", 0.4, "RX", P.IPT_TURNS_RX)
    block(*P.R_IPT_COIL, z_tx, "Litz", 0.4, "TX", P.IPT_TURNS_TX)
    f.mi_addblocklabel(150.0, 60.0)
    f.mi_selectlabel(150.0, 60.0)
    f.mi_setblockprop("Air", 1, 0, "<None>", 0, 0, 0)
    f.mi_clearselected()
    f.mi_makeABC(7, 260.0, 0.0, -12.0, 0)

    path = os.path.join(HERE, f"ipt_coupler_{P.DESIGN_TAG}.fem").replace("\\", "/")

    def solve(i_tx, i_rx):
        f.mi_modifycircprop("TX", 1, i_tx)
        f.mi_modifycircprop("RX", 1, i_rx)
        f.mi_saveas(path)
        f.mi_analyze(1)
        f.mi_loadsolution()
        tx = f.mo_getcircuitproperties("TX")
        rx = f.mo_getcircuitproperties("RX")
        f.mo_groupselectblock(0)
        loss = f.mo_blockintegral(6)           # total (eddy) loss, W
        f.mo_clearblock()
        return complex(tx[2]), complex(rx[2]), complex(loss).real

    psi_rx_tx, psi_rx_rx, loss_rx = solve(0.0, 1.0)     # receiver energised
    psi_tx_tx, psi_tx_rx, loss_tx = solve(1.0, 0.0)     # transmitter energised (saved)
    f.close()

    l1, l2 = psi_tx_tx.real, psi_rx_rx.real
    m = 0.5 * (abs(psi_tx_rx.real) + abs(psi_rx_tx.real))
    k = m / math.sqrt(l1 * l2)
    w = 2 * math.pi * P.IPT_FREQ
    # shield loss measured with 1 A peak -> equivalent series resistance
    esr_tx, esr_rx = 2 * loss_tx, 2 * loss_rx

    def currents(p_load):
        """Series-series resonance, equal coil currents: P = w*M*I1*I2 (rms)."""
        i = math.sqrt(p_load / (w * m))
        return i, i * i * (esr_tx + esr_rx)

    i_rated, loss_rated = currents(P.IPT_P_RATED)
    i_peak, loss_peak = currents(P.IPT_P_PEAK)
    c1 = 1 / (w * w * l1)
    res = dict(freq_Hz=P.IPT_FREQ, L_tx_H=l1, L_rx_H=l2, M_H=m, k=k,
               shield_esr_tx_ohm=esr_tx, shield_esr_rx_ohm=esr_rx,
               resonant_cap_tx_F=c1, resonant_cap_rx_F=1 / (w * w * l2),
               rated=dict(P_W=P.IPT_P_RATED, I_coil_rms_A=i_rated, shield_loss_W=loss_rated),
               boost=dict(P_W=P.IPT_P_PEAK, I_coil_rms_A=i_peak, shield_loss_W=loss_peak))
    with open(os.path.join(HERE, f"results_ipt_{P.DESIGN_TAG}.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print(f"==== IPT coupler ({P.DESIGN_TAG}) ====")
    print(f"  L_tx {l1 * 1e6:.1f} uH, L_rx {l2 * 1e6:.1f} uH, M {m * 1e6:.1f} uH, k = {k:.2f} "
          f"at {P.IPT_GAP} mm gap, {P.IPT_FREQ / 1e3:.0f} kHz")
    print(f"  resonant capacitors: {c1 * 1e9:.0f} nF (tx), {res['resonant_cap_rx_F'] * 1e9:.0f} nF (rx)")
    print(f"  rated field {P.IPT_P_RATED:.0f} W : {i_rated:.1f} A rms in each coil, "
          f"{loss_rated:.1f} W eddy loss in the aluminium")
    print(f"  boost field {P.IPT_P_PEAK:.0f} W : {i_peak:.1f} A rms in each coil, "
          f"{loss_peak:.1f} W eddy loss in the aluminium")


if __name__ == "__main__":
    main()
