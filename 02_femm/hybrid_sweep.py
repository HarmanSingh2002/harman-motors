"""
Sketch 3 (hybrid U-core) design sweep.  Every design: 3 rings (3 phases),
rated J 5 A/mm^2; turns re-chosen so the back-EMF fits the 48 V bus at
1500 rpm (torque per ampere-turn is unchanged).  Keeps designs with
torque >= 14.2 N*m, iron < 1.65 T at peak, efficiency >= 90 %, and ranks
them by N*m/kg.

Run:  python 02_femm/hybrid_sweep.py
(one FEMM job at a time).  Writes 02_femm/hybrid_sweep.json.
"""
import itertools
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hybrid_model as HM  # noqa: E402

H = HM.H
BASE = {k: getattr(H, k) for k in dir(H) if k.isupper()}
T_TARGET, EFF_MIN = 14.2, 0.90
E_LIMIT = 0.85 * H.V_DC / math.sqrt(3)          # peak phase EMF budget at rated speed

GRID = dict(POLE_PAIRS=(14, 18), R_COIL_I=(50.0, 60.0), W_COIL=(8.0, 12.0),
            H_COIL=(12.0, 16.0), T_STATOR=(10.0, 14.0), T_INNER=(24.0, 30.0),
            T_ROTOR=(14.0, 18.0), T_PM_AX=(1.0,))


def apply(over):
    for k, v in BASE.items():
        setattr(H, k, v)
    for k, v in over.items():
        setattr(H, k, v)
    H.T_PM_RAD = H.T_PM_AX
    H.update()


def main():
    rows = []
    keys = list(GRID)
    combos = list(itertools.product(*GRID.values()))
    t0 = time.time()
    HM.open_femm()
    for n, vals in enumerate(combos):
        over = dict(zip(keys, vals))
        apply(over)
        try:
            r = HM.evaluate()
        except Exception as e:                                # noqa: BLE001
            print("fail", over, str(e)[:60])
            continue
        # turns for the EMF budget (EMF ~ N), torque and losses unchanged at fixed J
        n_turns = max(1, int(H.N_TURNS * E_LIMIT / r["back_emf_pk"]))
        b_pk = max(r["b_peak"].values())
        ok = bool(r["torque_rated"] >= T_TARGET and b_pk < H.B_IRON_LIMIT and r["efficiency"] >= EFF_MIN)
        row = dict(over=over, torque=r["torque_rated"], mass=r["mass"]["total"],
                   b_noload=max(r["b_noload"].values()), b_current=max(r["b_current_only"].values()),
                   b_parts=r["b_peak"],
                   Nm_per_kg=r["Nm_per_kg"], b_peak=b_pk, eff=float(r["efficiency"]), P_fe=float(r["P_fe"]),
                   P_cu=r["P_cu"], f_e=r["f_e"], pf=r["power_factor"], n_turns=n_turns,
                   magnets=r["mass"]["magnets"], ok=ok)
        rows.append(row)
        if n % 20 == 0:
            print(f"{n}/{len(combos)} {time.time() - t0:.0f} s", flush=True)
    HM.close_femm()
    with open(os.path.join(HERE, "hybrid_sweep.json"), "w") as f:
        json.dump(rows, f, indent=1)
    good = sorted([r for r in rows if r["ok"]], key=lambda r: -r["Nm_per_kg"])
    print(f"\n{len(rows)} designs, {len(good)} pass (T >= {T_TARGET}, B < {H.B_IRON_LIMIT}, eff >= {EFF_MIN})")
    for r in good[:8]:
        print(f"  {r['Nm_per_kg']:.2f} N*m/kg  T {r['torque']:.1f}  m {r['mass']:.2f} kg  B {r['b_peak']:.2f}  "
              f"eff {100 * r['eff']:.1f} %  Fe {r['P_fe']:.0f} W @ {r['f_e']:.0f} Hz  pf {r['pf']:.2f}  "
              f"magnets {r['magnets']:.2f}  {r['over']}")
    near = sorted([r for r in rows if r["b_peak"] < H.B_IRON_LIMIT and r["eff"] >= EFF_MIN],
                  key=lambda r: -r["torque"])[:3]
    print("highest-torque designs that meet B and efficiency:", [(round(r["torque"], 1), round(r["mass"], 2)) for r in near])


if __name__ == "__main__":
    main()
