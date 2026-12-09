"""
Sketch 3 (hybrid U-core) generator for the multi-topology sweep.

Wraps 02_femm/hybrid_model.py (axisymmetric ring model + the documented
transverse-flux factors K_W, K_LEAK).  Sketch 3 as drawn has a magnet rotor
and no wireless rotor electromagnet, so its electromagnet share and field
control are zero by construction (it cannot meet target A or B).  The 2D
torque has no independent stress-tensor check (indicative, ~+/-30 %).
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import hybrid_model as HM  # noqa: E402
import common as C  # noqa: E402

H = HM.H
BASE = {k: getattr(H, k) for k in dir(H) if k.isupper()}


def evaluate(cid, over, variant, notes=""):
    for k, v in BASE.items():
        setattr(H, k, v)
    for k, v in over.items():
        setattr(H, k, v)
    H.T_PM_RAD = H.T_PM_AX
    H.update()
    r = HM.evaluate()
    b_pk = max(r["b_peak"].values())
    row = dict(id=cid, sketch="3 hybrid", variant=variant, slots=f"{H.POLE_PAIRS} U-cores/ring",
               poles=2 * H.POLE_PAIRS, gap_mm=H.AIRGAP, magnet_mm=f"{H.T_PM_AX:g}",
               rotor_em_path="none (PM rotor)", iron_layer="-", torque_Nm=r["torque_rated"],
               torque_check_Nm=float("nan"), torque_check_dev=float("nan"), em_share=0.0,
               field_boost_pct=0.0, field_weaken_pct=0.0, field_W=0.0, b_peak_T=b_pk,
               mass_kg=r["mass"]["total"], Nm_per_kg=r["Nm_per_kg"], P_cu_W=r["P_cu"],
               P_fe_W=float(r["P_fe"]), efficiency=float(r["efficiency"]),
               notes=f"{r['f_e']:.0f} Hz, pf~{r['power_factor']:.2f}; K_W/K_LEAK assumed; {notes}")
    return C.judge(row)
