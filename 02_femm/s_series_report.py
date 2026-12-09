"""
S-series report (after 02_femm/s_series.py sweep + final for s1 / s2 / s3):
continuous-duty thermal check (aluminium hub spider + fan airflow), winding specs
(48 V parallel / 400 V series), axial imbalance pull vs the 6006 bearings, role
assignment, comparison with A2-S.  Writes 02_femm/results_s_series.json.

Thermal: 02_femm/thermal_network.py "improved" network of each design (CAD volumes),
losses from results_<tag>.json, plus the same airflow credit as the A2-S HVAC study
(6 m/s over drum / caps, 3 W/K finned axle heatsink).  Limits for continuous duty:
average winding <= 155 C (class H), magnets <= 120 C (demag rating point), bearings
<= 60 C (grease life).

Axial pull: 3D magnetic stiffness of the housing / discs from fv3d (a2s = 2+1 iron-pole
rotor, h3 = 3+2 with face magnets) scaled by the number of running gaps -- a scaled
estimate, not a new 3D solve.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import structural_check as SC  # noqa: E402
import thermal_network as TN  # noqa: E402

TAGS = ("s1", "s2", "s3")
V_AIR, G_HS = 6.0, 3.0
LIM = dict(coil=155.0, magnet=120.0, bearing=60.0)
ROOT = os.path.dirname(HERE)


def airflow(amb, info, nf=1.0, g_hs=G_HS):
    a = dict(amb)
    v = V_AIR * nf
    nu, k, L = 1.6e-5, 0.027, 0.07
    h_f = 0.037 * (v * L / nu) ** 0.8 * 0.89 * k / L
    for key, h_rot in (("drum", info["h_drum"]), ("end_A", info["h_cap"]), ("end_B", info["h_cap"])):
        a[key] *= math.hypot(h_rot, h_f) / h_rot
    a["axle"] += g_hs * nf ** 0.8
    return a


def thermal(tag, P, res):
    nodes, cap, idx, G, amb, cool, info = TN.build(tag, "improved", P, res)
    a = airflow(amb, info)
    coil = [i for i, n in enumerate(nodes) if n.endswith("_coil") and n.startswith("stator")]
    pm = [idx[f"{n}_iron"] for n, *_ in P.layers("rotor")] + [idx["end_A"], idx["end_B"]]

    def temps(s):
        T = TN.steady(nodes, idx, G, a, cool, lambda T: TN.losses(tag, P, res, T, idx, s, 1.0))
        brg = 0.5 * (T[idx["axle"]] + 0.5 * (T[idx["end_A"]] + T[idx["end_B"]]))
        return T, dict(coil=float(max(T[coil])), magnet=float(max(T[pm])), bearing=float(brg),
                       coil_by_disc={nodes[i]: float(T[i]) for i in coil})
    T1, rated = temps(1.0)
    lo, hi = 0.3, 3.0
    for _ in range(30):
        s = 0.5 * (lo + hi)
        _, t = temps(s)
        ok = t["coil"] <= LIM["coil"] and t["magnet"] <= LIM["magnet"] and t["bearing"] <= LIM["bearing"]
        lo, hi = (s, hi) if ok else (lo, s)
    _, at = temps(lo)
    limiter = min(LIM, key=lambda k: LIM[k] - at[k])
    # peak 2x current from the rated steady state: seconds until a limit
    hist = TN.transient(nodes, cap, idx, G, a, cool, lambda T: TN.losses(tag, P, res, T, idx, 2.0, 1.0), T1, t_end=900.0)
    t_pk = None
    for t, Tt in hist:
        if max(Tt[coil]) >= LIM["coil"] or max(Tt[pm]) >= LIM["magnet"]:
            t_pk = t
            break
    return dict(rated=rated, continuous_scale=lo, continuous_limiter=limiter, at_continuous=at,
                peak_2x_seconds=t_pk, info={k: info[k] for k in ("h_drum", "h_cap")})


def windings(res, P):
    """48 V parallel and 400 V series specs from the FEMM flux linkage."""
    e = res["electrical"]
    w_e = P.POLE_PAIRS * P.SPEED_RATED_RPM * 2 * math.pi / 60
    n_ser0 = P.N_TURNS_S * P.COILS_PER_PHASE / P.PARALLEL_PATHS
    v_per_turn = 1.06 * w_e * e["psi_m_Wb"] / n_ser0             # x1.06: R and L drops at rated (A2-S check)
    out = {}
    for lab, vdc, paths, fill in (("48 V parallel", 48.0, 2 * P.N_STATOR_DISCS, P.FILL_S),
                                  ("400 V series", 460.0, 1, 0.47)):
        v_lim = 0.92 * 0.95 * vdc / math.sqrt(3)
        n_ser = v_lim / v_per_turn
        t = max(1, int(math.floor(n_ser * paths / P.COILS_PER_PHASE)))
        a_wire = P.A_COIL_S * fill / t
        i_ph = paths * P.J_S_RATED * P.A_COIL_S * fill / t
        out[lab] = dict(turns_per_coil=t, parallel_paths=paths, coils_per_phase=P.COILS_PER_PHASE,
                        series_turns=t * P.COILS_PER_PHASE // paths, I_phase_rated_A=i_ph,
                        conductor_area_mm2=a_wire * 1e6, round_wire_mm=math.sqrt(4 * a_wire / math.pi) * 1e3,
                        V_need_pk=v_per_turn * t * P.COILS_PER_PHASE / paths, V_limit_pk=0.95 * vdc / math.sqrt(3),
                        phases="dual 3-phase (6)")
    return out


def axial_pull(P):
    st = json.load(open(os.path.join(HERE, "structural.json")))
    k_a2s = st["a2s"]["housing"]["k_magnetic_N_per_mm"]          # 2+1, 4 gaps, no face magnets
    k_h3 = st["h3"]["housing"]["k_magnetic_N_per_mm"]            # 3+2, 8 gaps, face magnets
    gaps = 2 * (P.N_STATOR_DISCS + (P.N_STATOR_DISCS - 1)) - 2   # running gaps = 2 per stator disc
    gaps = 2 * P.N_STATOR_DISCS
    k = k_h3 * gaps / 6.0 if P.N_STATOR_DISCS > 2 else max(k_a2s, k_h3 * 4 / 6.0)
    f01 = k * 0.1
    brg = SC.BRG["6006"]
    preload = 1.5 * k * 0.02
    fa = preload + 100.0                                       # + fan thrust
    p_eq = SC.deep_groove_P(150.0, fa, brg["C0"])
    return dict(k_housing_N_per_mm=k, F_at_0p1mm_kN=f01 / 1e3, required_preload_N=preload,
                thrust_static_limit_kN=0.5 * brg["C0"] / 1e3, ok_static=f01 < 0.5 * brg["C0"],
                L10_h_1500rpm=SC.l10_hours(brg["C"], p_eq, 1500.0),
                note="k scaled from the 3D fv3d housing stiffness of h3 (3+2, face magnets) by running-gap count")


def main():
    out = {}
    sw = json.load(open(os.path.join(HERE, "s_series.json")))
    a2s_mass = json.load(open(os.path.join(ROOT, "03_cad_renders/designs/a2s/export/assembly_report.json")))["mass_total_kg"]
    for tag in TAGS:
        P = TN.load_params(tag)
        res = json.load(open(os.path.join(HERE, f"results_{tag}.json")))
        cad = json.load(open(os.path.join(ROOT, f"03_cad_renders/designs/{tag}/export/assembly_report.json")))
        e = res["electrical"]
        th = thermal(tag, P, res)
        cont_T = res["rotation"]["mean"] * th["continuous_scale"]
        role = ("24/7 air-cooled HVAC / industrial" if th["continuous_scale"] >= 1.0 and th["rated"]["bearing"] <= 60
                else "intermittent duty, or liquid-cooled hub (marine / EV / traction)")
        out[tag] = dict(
            ROTOR_PM_T=res["params"]["ROTOR_PM_T"], sweep_choice=sw[tag]["sweep"].get("choice"),
            T_rated=res["rotation"]["mean"], T_peak=res["peak"]["torque"], P_rated_kW=e["P_out_W"] / 1e3,
            mass_cad_kg=cad["mass_total_kg"], Nm_per_kg=res["rotation"]["mean"] / cad["mass_total_kg"],
            eff_motor=e["efficiency_total"], P_cu=e["P_cu_stator_W"], P_iron_pm=e["P_iron_and_magnet_W"],
            magnet_loss_4_vs_8_W=res["iron_loss"]["magnets_4_vs_8_segments_W"],
            tooth_face_peak_T=res["b_peak"]["stator_tooth_face"], demag=res["demag"],
            pm_mass_kg=res["design"]["pm_mass_kg"], stack_mm=res["design"]["L_STACK"],
            thermal=th, continuous_torque_air=cont_T, role=role, windings=windings(res, P), axial=axial_pull(P),
            clashes=cad.get("clashes"))
        r = out[tag]
        print(f"{tag}: PM_T {r['ROTOR_PM_T']} mm, T {r['T_rated']:.1f} N*m ({r['P_rated_kW']:.2f} kW), peak {r['T_peak']:.0f}, "
              f"{r['mass_cad_kg']:.1f} kg -> {r['Nm_per_kg']:.2f} N*m/kg, eff {100 * r['eff_motor']:.1f} %, "
              f"magnets 4/8 seg {r['magnet_loss_4_vs_8_W']}, tooth {r['tooth_face_peak_T']:.2f} T", flush=True)
        print(f"    thermal (airflow): coil {th['rated']['coil']:.0f} C, magnets {th['rated']['magnet']:.0f} C, bearing "
              f"{th['rated']['bearing']:.0f} C; continuous x{th['continuous_scale']:.2f} ({th['continuous_limiter']}) -> "
              f"{cont_T:.1f} N*m; 2x peak {th['peak_2x_seconds']} s -> {role}", flush=True)
        print(f"    axial: k {r['axial']['k_housing_N_per_mm']:.0f} N/mm -> {r['axial']['F_at_0p1mm_kN']:.2f} kN at 0.1 mm "
              f"(6006 static axial limit {r['axial']['thrust_static_limit_kN']:.1f} kN), preload {r['axial']['required_preload_N']:.0f} N, "
              f"L10 {r['axial']['L10_h_1500rpm']:.0f} h", flush=True)
        for k, w in r["windings"].items():
            print(f"    {k}: {w['turns_per_coil']} turns/coil x {w['coils_per_phase']} coils, {w['parallel_paths']} paths, "
                  f"I {w['I_phase_rated_A']:.1f} A/phase, wire Ø{w['round_wire_mm']:.2f} mm, V {w['V_need_pk']:.0f}/"
                  f"{w['V_limit_pk']:.0f} V pk", flush=True)
    out["a2s_reference"] = dict(T_rated=22.35, mass_cad_kg=a2s_mass, Nm_per_kg=22.35 / a2s_mass)
    json.dump(out, open(os.path.join(HERE, "results_s_series.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
