"""
Pass 8: concept + power-category sweep around the A2-T prototype master.
Every machine keeps the Harman concept: wound stator wings + wireless-fed wound
rotor wings + side magnets, outer drum on a fixed axle.

Concepts (on A2-T, 3 radial slices, 1500 rpm):
  K1 6ph      two winding sets per machine (dual three-phase, 12 belts): every
              coil EMF lands on a belt -> distribution factor 1.0 vs 0.966
  K2 rpm      thin magnets on both faces of every rotor EM disc: magnet MMF in
              every stage, so deeper stacks are no longer diluted
              (2+1, 3+2, 4+3 stacks)
  K3 mfree    magnet-free (rare-earth-free): field from the rotor coils only,
              bigger rotor coils at double field current density
Power categories (geometry scaled; pole pitch kept ~17-25 mm; cooling class
sets the continuous stator current density):
  P1 robot    exoskeleton / robot joint, R 30-55, 18/16, 300 rpm, 5 A/mm^2
  P2 ebike    e-bike / scooter / wheelchair hub, A2-C size, 250 rpm
  P3 ebike30  same envelope, 30/28 (more poles for low speed)
  P4 ev       light-EV / cargo in-wheel, R 70-130, 30/28, 800 rpm, axle-liquid-cooled 7 A/mm^2
  P5 drone    drone / fan, R 30-55, 18/16, 5000 rpm, prop-airflow 10 A/mm^2
(the generator use case reuses A2-T + field_range.py)
Run: python 02_femm/sweep/concept_sweep.py [ids...]
Writes 02_femm/concept_sweep.json (+ rows in sweep_results.csv)
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402
import gen_axial  # noqa: E402
import wing_sweep as WS  # noqa: E402
import femm  # noqa: E402

P = gen_axial.P
OUT = os.path.join(os.path.dirname(HERE), "concept_sweep.json")
A2T = dict(WS.D.DESIGNS["a2t"]["params"], N_FEMM_SLICES=3, N_SLOTS=24, N_POLES=20)


def sized(o):
    """Raise R_CORE_I until every core is buildable; back iron follows."""
    o = dict(o)
    o["R_CORE_I"] = WS.buildable_r_in(o)
    o["R_BACK_IRON_I"] = o["R_CORE_I"] - 1.0
    return o


RPM = dict(ROTOR_PM_T=0.8, PM_T=1.0)                       # K2 rotor-face magnets
SHOE = dict(WAIST_FRAC_R=0.0, T_SHOE_R=2.0, COIL_AX_MARGIN_R=2.0)
P4BASE = dict(A2T, R_CORE_I=70.0, R_CORE_O=130.0, N_SLOTS=30, N_POLES=28, COIL_W_S=4.5, COIL_W_R=4.5,
              L_STATOR=24.0, L_ROTOR=14.0, BACK_IRON_T=7.0, SPEED_RATED_RPM=800.0)
SMALL = dict(N_SLOTS=18, N_POLES=16, R_CORE_I=30.0, R_CORE_O=55.0, COIL_W_S=3.0, COIL_W_R=3.0,
             L_STATOR=14.0, L_ROTOR=9.0, BACK_IRON_T=4.0)
CASES = [
    # id, family, label, overrides
    ("K0", "concept", "A2-T reference (3 slices)", dict(A2T)),
    ("K1", "concept", "two winding sets (6-phase)", dict(A2T, SIX_PHASE=True)),
    ("K2a", "concept", "rotor-face magnets 0.8, 2+1", dict(A2T, ROTOR_PM_T=0.8, PM_T=1.0)),
    ("K2b", "concept", "rotor-face magnets 0.8, 3+2", dict(A2T, ROTOR_PM_T=0.8, PM_T=1.0, N_STATOR_DISCS=3,
                                                         N_TURNS_S=4)),
    ("K2c", "concept", "rotor-face magnets 0.8, 4+3", dict(A2T, ROTOR_PM_T=0.8, PM_T=1.0, N_STATOR_DISCS=4,
                                                         N_TURNS_S=3)),
    ("K3", "concept", "magnet-free, rotor coils 5.5 x 13 @ 2x J",
     dict(A2T, PM_T=0.0, L_ROTOR=16.0, COIL_W_R=5.5, J_F_RATED=2 * 4.75e6)),
    ("P1", "robot joint", "R 30-55, 18/16, 300 rpm", sized(dict(A2T, **SMALL, SPEED_RATED_RPM=300.0))),
    ("P2", "e-bike hub", "A2-C size, 24/20, 250 rpm", dict(A2T, R_CORE_I=48.0, R_BACK_IRON_I=47.0, R_CORE_O=82.0,
                                                        SPEED_RATED_RPM=250.0)),
    ("P3", "e-bike hub", "A2-C size, 30/28, 250 rpm",
     sized(dict(A2T, R_CORE_I=48.0, R_CORE_O=82.0, N_SLOTS=30, N_POLES=28, COIL_W_S=3.0, COIL_W_R=3.0,
                BACK_IRON_T=5.0, SPEED_RATED_RPM=250.0))),
    ("P4", "light-EV in-wheel", "R 70-130, 30/28, 800 rpm, 7 A/mm^2",
     sized(dict(A2T, R_CORE_I=70.0, R_CORE_O=130.0, N_SLOTS=30, N_POLES=28, COIL_W_S=4.5, COIL_W_R=4.5,
                L_STATOR=24.0, L_ROTOR=14.0, BACK_IRON_T=7.0, J_S_RATED=7.0e6, J_S_PEAK=14.0e6,
                SPEED_RATED_RPM=800.0))),
    ("P5", "drone / fan", "R 30-55, 18/16, 5000 rpm, 10 A/mm^2",
     sized(dict(A2T, **SMALL, J_S_RATED=10.0e6, J_S_PEAK=15.0e6, SPEED_RATED_RPM=5000.0))),
    # ---- round 2: rotor-face magnets (K2) saturate the rotor shoes (1.72 T) -> fixes,
    # then combined with the other winners
    ("K4a", "concept", "K2a + rotor waist 0, rotor shoes 2.0", dict(A2T, **RPM, **SHOE)),
    ("K4b", "concept", "K2a + rotor waist 0, rotor magnets 0.6", dict(A2T, PM_T=1.0, WAIST_FRAC_R=0.0,
                                                                      ROTOR_PM_T=0.6)),
    ("K4c", "concept", "K4a as 3+2", dict(A2T, **RPM, **SHOE, N_STATOR_DISCS=3, N_TURNS_S=4)),
    ("K4d", "concept", "K4a as 4+3", dict(A2T, **RPM, **SHOE, N_STATOR_DISCS=4, N_TURNS_S=3)),
    ("K4e", "concept", "K4a + two winding sets (6-phase)", dict(A2T, **RPM, **SHOE, SIX_PHASE=True)),
    ("K4f", "concept", "K4a + big rotor coils 5.0 x 10 (field authority)",
     dict(A2T, **RPM, **SHOE, L_ROTOR=14.0, COIL_W_R=5.0)),
    ("K4g", "concept", "K4a + rotor coils 5.0, rotor disc 13", dict(A2T, **RPM, **SHOE, L_ROTOR=13.0,
                                                                     COIL_W_R=5.0)),
    ("P2b", "e-bike hub", "A2-C size + K4a rotor-face magnets, 250 rpm",
     dict(A2T, **RPM, **SHOE, R_CORE_I=48.0, R_BACK_IRON_I=47.0, R_CORE_O=82.0, SPEED_RATED_RPM=250.0)),
    ("P4b", "light-EV in-wheel", "P4 at 6 A/mm^2, shoes 1.5, magnets 1.2",
     sized(dict(P4BASE, J_S_RATED=6.0e6, J_S_PEAK=12.0e6, T_SHOE_S=1.5, COIL_AX_MARGIN_S=1.5, PM_T=1.2))),
    ("P4d", "light-EV in-wheel", "P4b + rotor shoes 2.0, waist 0 (no rotor-face magnets)",
     sized(dict(P4BASE, J_S_RATED=6.0e6, J_S_PEAK=12.0e6, T_SHOE_S=1.5, COIL_AX_MARGIN_S=1.5, PM_T=1.2,
                **SHOE))),
    ("P4e", "light-EV in-wheel", "P4d at 5.5 A/mm^2, magnets 1.15",
     sized(dict(P4BASE, J_S_RATED=5.5e6, J_S_PEAK=11.0e6, T_SHOE_S=1.5, COIL_AX_MARGIN_S=1.5, PM_T=1.15,
                **SHOE))),
    ("P4c", "light-EV in-wheel", "P4b + K4a rotor-face magnets",
     sized(dict(P4BASE, J_S_RATED=6.0e6, J_S_PEAK=12.0e6, T_SHOE_S=1.5, COIL_AX_MARGIN_S=1.5, PM_T=1.0,
                ROTOR_PM_T=0.8, **SHOE))),
]


def main():
    want = set(sys.argv[1:])
    done = {r["id"] for r in C.read_rows()}
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    femm.openfemm(1)
    for cid, fam, label, over in CASES:
        if (cid in done and cid in res and "failed" not in res[cid]) or (want and cid not in want):
            continue
        try:
            row = gen_axial.evaluate(cid, over, f"{fam}: {label}")
        except Exception as e:                                 # noqa: BLE001
            print(f"{cid:4s} {fam:18s} {label:42s} NOT EVALUATED: FEMM {str(e).strip()[-40:]}", flush=True)
            res[cid] = dict(family=fam, label=label, failed=str(e)[-80:])
            femm.closefemm()
            femm.openfemm(1)
            continue
        bal = all(sum(s[0] == ph for s in P.WINDING_SEQ) == P.N_SLOTS // (6 if P.SIX_PHASE else 3)
                  for ph in ("ABCUVW" if P.SIX_PHASE else "ABC"))
        w = P.SPEED_RATED_RPM * 2 * math.pi / 60
        # stator turns that put the no-load EMF at 85 % of the 48 V phase limit
        n_fit = max(1, int(P.N_TURNS_S * 0.85 * 27.7 / row["emf_pk"])) if row["emf_pk"] > 0 else P.N_TURNS_S
        heat = row["P_cu_W"] + row["field_W"]
        rec = dict(family=fam, label=label, torque=row["torque_Nm"], mass=row["mass_kg"],
                   Nm_per_kg=row["Nm_per_kg"], W_per_kg=row["torque_Nm"] * w / row["mass_kg"],
                   power_W=row["torque_Nm"] * w, speed_rpm=P.SPEED_RATED_RPM, efficiency=row["efficiency"],
                   mNm_per_W=1e3 * row["torque_Nm"] / heat, b_peak=row["b_peak_T"], em_share=row["em_share"],
                   field_pct=min(row["field_boost_pct"], row["field_weaken_pct"]), field_W=row["field_W"],
                   pm_kg=P.pm_mass_kg(), emf_pk=row["emf_pk"], turns_now=P.N_TURNS_S, turns_for_48V=n_fit,
                   r_core=(P.R_CORE_I, P.R_CORE_O), slots_poles=(P.N_SLOTS, P.N_POLES),
                   stack_mm=P.L_STACK, od_mm=2 * P.R_DRUM_O, pass_basic=row["pass_basic"],
                   iron_ok=row["b_peak_T"] < 1.65,
                   balanced=bal, notes=row["notes"])
        row["notes"] += f"; PM {rec['pm_kg']:.2f} kg; {rec['W_per_kg']:.0f} W/kg"
        C.log(row)
        res[cid] = rec
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
        print(f"{cid:4s} {fam:18s} {label:42s} T {rec['torque']:6.2f} m {rec['mass']:5.2f} -> "
              f"{rec['Nm_per_kg']:.2f} N*m/kg, {rec['W_per_kg']:4.0f} W/kg @ {rec['speed_rpm']:.0f} rpm | "
              f"eff {100 * rec['efficiency']:.1f} % | B {rec['b_peak']:.2f} | EM {100 * rec['em_share']:.1f} % "
              f"field +-{rec['field_pct']:.0f} % | PM {rec['pm_kg']:.2f} kg | "
              f"{'B ok' if rec['iron_ok'] else 'B FAILS'}{'' if bal else ' UNBALANCED'} | {row['notes']}", flush=True)
    femm.closefemm()


if __name__ == "__main__":
    main()
