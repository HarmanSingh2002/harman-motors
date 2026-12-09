"""
Sketch 3 (hybrid U-core) check of the design in 01_specs/params_hybrid.py:
torque (with the documented K_W / K_LEAK factors), flux densities (magnets,
peak current, 45-deg mix), power factor, losses, efficiency, mass (CAD if
available).  Turns are set from the 48 V back-EMF budget.

Run:  python 02_femm/hybrid_check.py
Writes 02_femm/results_<tag>.json.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hybrid_model as HM  # noqa: E402

H = HM.H


def main():
    HM.open_femm()
    r = HM.evaluate()
    HM.close_femm()
    e_limit = 0.85 * H.V_DC / math.sqrt(3)
    n_turns = max(1, int(H.N_TURNS * e_limit / r["back_emf_pk"]))
    cad = os.path.join(HERE, "..", "03_cad_renders", "sketch3", "export", "assembly_report.json")
    mass = r["mass"]["total"]
    if os.path.exists(cad):
        with open(cad) as f:
            mass = json.load(f)["mass_total_kg"]
    b_pk = max(r["b_peak"].values())
    res = dict(r, mass_kg=mass, Nm_per_kg=r["torque_rated"] / mass, b_iron_peak=b_pk,
               iron_ok=b_pk < H.B_IRON_LIMIT, turns_for_48V=n_turns,
               phase_current_rms_at_those_turns=H.I_RATED_RMS * H.N_TURNS / n_turns,
               assumptions=dict(K_W=H.K_W, K_LEAK=H.K_LEAK,
                                note="2D axisymmetric + 3D leakage factor: indicative, ~+/-30 %"))
    with open(os.path.join(HERE, f"results_{H.DESIGN_TAG}.json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
    print(f"==== sketch 3 ({H.DESIGN_TAG}) ====")
    print(f"  torque {r['torque_rated']:.1f} N*m (indicative), mass {mass:.2f} kg -> {res['Nm_per_kg']:.2f} N*m/kg")
    print(f"  B peak {b_pk:.2f} T ({'OK' if res['iron_ok'] else 'EXCEEDED'}): magnets {max(r['b_noload'].values()):.2f}, "
          f"current {max(r['b_current_only'].values()):.2f}, mixed {max(r['b_mixed'].values()):.2f}")
    print(f"  losses: Cu {r['P_cu']:.0f} W, iron {r['P_fe']:.0f} W at {r['f_e']:.0f} Hz -> efficiency "
          f"{100 * r['efficiency']:.1f} %; power factor ~{r['power_factor']:.2f}")
    print(f"  turns for 48 V: {n_turns} per ring coil ({res['phase_current_rms_at_those_turns']:.0f} A rms phase)")


if __name__ == "__main__":
    main()
