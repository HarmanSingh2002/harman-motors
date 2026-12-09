"""
48 V stator inverter sizing for the axial Harman motors a2t / h3 / ev1.

Per design: phase currents (rated / peak), electrical frequency at top speed,
PWM current ripple against the (low) phase inductance, device count and
losses for a Si-MOSFET (20 kHz) and a GaN (80 kHz) version, DC-link ripple
current and capacitance, plus the "two coils per wing" series / parallel
changeover switches and the dual-inverter (6-phase, fault-tolerant) option.

Run:  python 02_femm/inverter_design.py [tags...]   -> inverter.json (default a2t h3 ev1; other entries kept)
"""
import importlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
V_DC_MAX = 54.6                 # 13s Li-ion full (48 V nominal) -> 100 V class devices
T_J_MAX = 125.0
DEVICES = {
    # generic 100 V parts (datasheet-class values, hot R_ds(on) at ~100 C)
    "Si 100 V TOLL": dict(rds_hot=2.4e-3, t_sw=40e-9, qrr=150e-9, f_sw=20e3, rth_jc=0.4, i_max=300.0),
    "GaN 100 V":     dict(rds_hot=2.6e-3, t_sw=6e-9, qrr=0.0, f_sw=80e3, rth_jc=0.6, i_max=90.0),
}
P_DEV_MAX = 4.0                  # W per device, continuous (cold-plate mounted)
TOP_RPM = {"a2t": 4800.0, "a2s": 4800.0, "h3": 4800.0, "ev1": 1600.0}


def load_params(tag):
    os.environ["MOTOR_DESIGN"] = tag
    import params as P
    importlib.reload(P)
    return P


def cap_ripple(i_rms, m, cos_phi):
    """DC-link capacitor rms current of a 2-level SVPWM inverter (Kolar)."""
    return i_rms * math.sqrt(max(0.0, 2 * m * (math.sqrt(3) / (4 * math.pi) +
                                               cos_phi ** 2 * (math.sqrt(3) / math.pi - 9 * m / 16))))


def leg(dev, i_rms, n_par, v_dc):
    """Loss of one phase leg (2 switch positions, n_par devices each)."""
    r = dev["rds_hot"] / n_par
    p_cond = i_rms ** 2 * r                                     # one position conducts at a time
    i_avg = 2 * math.sqrt(2) / math.pi * i_rms
    p_sw = dev["f_sw"] * (v_dc * i_avg * dev["t_sw"] + dev["qrr"] * v_dc * n_par)
    return p_cond, p_sw


def main():
    path = os.path.join(HERE, "inverter.json")
    out = json.load(open(path)) if os.path.exists(path) else {}
    for tag in sys.argv[1:] or ["a2t", "h3", "ev1"]:
        P = load_params(tag)
        n_ph = P.N_PHASES                      # 6: dual three-phase = two bridges
        res = json.load(open(os.path.join(HERE, f"results_{tag}.json")))
        e = res["electrical"]
        Ld, Lq, R = e["L_d_H"], e["L_q_H"], e["R_phase_ohm"]
        Ls = min(Ld, Lq)
        i_r, i_p = P.I_RATED_RMS, P.I_PEAK_RMS
        f_e = P.POLE_PAIRS * TOP_RPM[tag] / 60
        d = dict(I_rated_rms=i_r, I_peak_rms=i_p, L_min_uH=Ls * 1e6, R_phase_mohm=R * 1e3,
                 f_elec_top_Hz=f_e, P_rated_W=e["P_out_W"], I_dc_rated_A=e["P_out_W"] / 0.93 / P.V_DC,
                 options={})
        for name, dev in DEVICES.items():
            # worst-case SVPWM ripple (peak-peak) and its copper loss
            di = P.V_DC / (4 * Ls * dev["f_sw"]) * 0.6        # 0.6: SVPWM worst-case factor vs. 2-level square
            i_rip_rms = di / math.sqrt(12)
            p_rip_cu = n_ph * R * i_rip_rms ** 2
            # devices in parallel: peak current inside the device rating, rated loss <= P_DEV_MAX
            n = max(1, math.ceil(i_p * math.sqrt(2) / dev["i_max"]))
            while True:
                pc, ps = leg(dev, i_r, n, P.V_DC)
                if (pc + ps) / (2 * n) <= P_DEV_MAX or n > 16:
                    break
                n += 1
            pc, ps = leg(dev, i_r, n, P.V_DC)
            pcp, psp = leg(dev, i_p, n, P.V_DC)
            p_inv = n_ph * (pc + ps)
            p_inv_pk = n_ph * (pcp + psp)
            m = min(1.15, e["phase_voltage_pk_V"] / (P.V_DC / 2))
            ic = cap_ripple(i_r, m, 0.9)
            ic_pk = cap_ripple(i_p, m, 0.9)
            c_uF = 1e6 * i_p * math.sqrt(2) / (8 * dev["f_sw"] * 1.0)     # <= 1 V pk-pk bus ripple
            d["options"][name] = dict(
                f_sw_kHz=dev["f_sw"] / 1e3, pulses_per_elec_cycle=dev["f_sw"] / f_e,
                ripple_pp_A=di, ripple_pct_of_rated_pk=100 * di / (i_r * math.sqrt(2)),
                ripple_cu_loss_W=p_rip_cu, devices_per_switch=n, devices_total=2 * n_ph * n,
                loss_rated_W=p_inv, loss_peak_W=p_inv_pk, eff_rated=e["P_out_W"] / (e["P_out_W"] + p_inv),
                cap_ripple_rms_A=ic, cap_ripple_rms_peak_A=ic_pk, C_bus_uF=c_uF)
        # two coils per wing: series / parallel changeover, 3 phases x 3 change-over contacts.
        # solid state (back-to-back 80 V MOSFET pairs, ~2.4 mOhm per switch) vs a 3-pole
        # mechanical contactor set (~0.15 mOhm per closed contact, switched at zero current)
        out_sp = {}
        for kind, rsw in (("solid-state", 2.4e-3), ("contactor", 0.15e-3)):
            out_sp[kind] = dict(loss_series_W=n_ph * i_r ** 2 * rsw, loss_parallel_W=n_ph * 2 * (i_r / 2) ** 2 * rsw)
        d["series_parallel"] = dict(switches=3 * n_ph, **out_sp,
                                    changeover="at zero current, ~5-20 ms torque gap (contactor)")
        # dual 3-phase: the two existing parallel paths on two bridges (no changeover)
        d["dual_inverter"] = dict(I_rated_rms_each=i_r / P.PARALLEL_PATHS, I_peak_rms_each=i_p / P.PARALLEL_PATHS,
                                  note="same total silicon as one bridge; one bridge alone gives ~50 % torque "
                                       "(fault tolerance); with the 15 deg six-phase winding +3.6 % torque")
        out[tag] = d
        print(f"{tag}: I rated {i_r:5.1f} A rms, peak {i_p:5.1f} A rms | L {Ls * 1e6:4.1f} uH, R {R * 1e3:4.1f} mOhm | "
              f"f_e top {f_e:4.0f} Hz | DC {d['I_dc_rated_A']:4.0f} A rated")
        for name, o in d["options"].items():
            print(f"    {name:14s} {o['f_sw_kHz']:3.0f} kHz: ripple {o['ripple_pp_A']:5.1f} A pp ({o['ripple_pct_of_rated_pk']:4.0f} % of rated pk, "
                  f"{o['ripple_cu_loss_W']:4.1f} W Cu) | {o['devices_per_switch']} dev/switch ({o['devices_total']} total) | "
                  f"loss {o['loss_rated_W']:5.1f} W rated ({100 * o['eff_rated']:.1f} %), {o['loss_peak_W']:5.0f} W peak | "
                  f"C_bus ripple {o['cap_ripple_rms_A']:4.0f} A rms, C >= {o['C_bus_uF']:5.0f} uF")
        sp = d["series_parallel"]
        print(f"    series/parallel changeover loss (series mode): solid-state {sp['solid-state']['loss_series_W']:.1f} W, "
              f"contactor {sp['contactor']['loss_series_W']:.1f} W")
    json.dump(out, open(path, "w"), indent=1)
    print("wrote inverter.json")


if __name__ == "__main__":
    main()
