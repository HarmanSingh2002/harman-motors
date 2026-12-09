"""
Pass 6 final designs (2026-11-29) -- overrides applied on top of params.py (p5)
with  MOTOR_DESIGN=<tag>  (params.apply_design), or on params_radial.py (r1)
for the radial design.  Selected from 02_femm/sweep_results.csv rows X01-X26 /
Y01-Y10 (02_femm/sweep_x.log, sweep_y.log).

Key finding of the Pass 6 sweep: the end magnets drive flux through every air
gap in series, so each extra stator / rotor stage adds gaps that dilute the
magnet MMF (4+3 stack: +6 % torque for +26 % mass).  The 2-stator + 1-rotor
stack (4 gaps instead of 6) makes ~30 % more torque per kg than the 3+2 stack;
Halbach end rings (no back iron) lose to plain magnets on back iron because
their tangential field saturates the end stator faces.

Full-check fix (02_femm/peak_probe.py): with 25 % rotor-pole waisting the
rotor shoes reached 1.77 T at peak current at rotor positions the 2-slice
sweep did not sample -> waisting 10 %, magnets 1.40 mm (stator faces 1.63 T).

Field coils: turns chosen for ~4 A rated at the p5 field current density
(4.75 A/mm^2); stator turns keep the back-EMF inside the 48 V bus.
"""

_2P1 = dict(N_STATOR_DISCS=2, R_CORE_I=48.0, R_BACK_IRON_I=47.0, COIL_W_S=4.0,
            L_ROTOR=12.0, COIL_W_R=4.5, WAIST_FRAC_R=0.10, PM_T=1.40, N_TURNS_S=7,
            N_TURNS_F=26, I_FIELD_RATED=4.07, I_FIELD_BOOST=8.14)

DESIGNS = {
    # a2t = FINAL PROTOTYPE MASTER (Pass 7): wing-sweep variant a2t-W3, active band
    # moved outward (R 48-88 -> 52-91: +6 % torque per watt, field control kept)
    "a2t": dict(name="Harman A2-T (torque) -- prototype master", sweep_id="a2t-W3",
                params=dict(_2P1, R_CORE_I=52.0, R_BACK_IRON_I=51.0, R_CORE_O=91.0, N_TURNS_S=6)),
    "a2c": dict(name="Harman A2-C (compact)", sweep_id="X22",
                params=dict(_2P1)),
    "a2f": dict(name="Harman A2-F (strong rotor field)", sweep_id="X26",
                params=dict(_2P1, COIL_W_S=3.5, L_ROTOR=14.0, PM_T=1.5,
                            N_TURNS_F=32, I_FIELD_RATED=4.04, I_FIELD_BOOST=8.08)),
    "a3f": dict(name="Harman A3-F (sketch 3+2 layout, push-pull)", sweep_id="X25",
                params=dict(R_CORE_I=48.0, R_BACK_IRON_I=47.0, COIL_W_S=4.0, L_ROTOR=12.0,
                            COIL_W_R=4.5, WAIST_FRAC_R=0.10, PM_T=1.40, N_TURNS_S=5,
                            N_TURNS_F=26, I_FIELD_RATED=4.07, I_FIELD_BOOST=8.14)),
}

# ---- Pass 8 (concept sweep, 02_femm/concept_sweep.json): magnets on both faces of
# every rotor EM disc ("H" family).  Each stage now carries its own magnet MMF, so
# stages add torque almost linearly (2+1 / 3+2 / 4+3 = 24.5 / 36.2 / 47.8 N*m):
# one disc design, power set by the stage count.  Rotor poles unwaisted with
# 2 mm shoes (the face magnets saturated 1.5 mm shoes).  Field coils re-turned
# for ~4 A; stator turns for back-EMF <= the 48 V phase limit.  Magnet budget
# scaled with torque (~15 g NdFeB per N*m; A2-T uses 13.5 g/N*m).
_H = dict(DESIGNS["a2t"]["params"], ROTOR_PM_T=0.8, PM_T=1.0, WAIST_FRAC_R=0.0, T_SHOE_R=2.0,
          COIL_AX_MARGIN_R=2.0, N_TURNS_F=23, I_FIELD_RATED=4.09, I_FIELD_BOOST=8.18, N_TURNS_S=5)
DESIGNS.update({
    "h2": dict(name="Harman H2 (rotor-face magnets, 2+1)", sweep_id="K4a", params=dict(_H, ROTOR_PM_T=0.7)),   # 0.8 -> 0.7: stator face 1.67 T at peak
    "h3": dict(name="Harman H3 (rotor-face magnets, 3+2 -- the sketch layout)", sweep_id="K4c",
               params=dict(_H, N_STATOR_DISCS=3, N_TURNS_S=3, PM_MASS_BUDGET_KG=0.55)),
    "h4": dict(name="Harman H4 (rotor-face magnets, 4+3)", sweep_id="K4d",
               params=dict(_H, N_STATOR_DISCS=4, N_TURNS_S=2, PM_MASS_BUDGET_KG=0.72)),
    # light-EV / cargo in-wheel: bigger annulus, 30/28, axle-liquid-cooled 5.5 A/mm^2
    "ev1": dict(name="Harman EV1 (light-EV in-wheel)", sweep_id="P4e",
                params=dict(DESIGNS["a2t"]["params"], R_CORE_I=70.0, R_BACK_IRON_I=69.0, R_CORE_O=130.0,
                            N_SLOTS=30, N_POLES=28, COIL_W_S=4.5, COIL_W_R=4.5, L_STATOR=24.0,
                            L_ROTOR=14.0, BACK_IRON_T=7.0, J_S_RATED=5.5e6, J_S_PEAK=11.0e6,
                            T_SHOE_S=1.5, COIL_AX_MARGIN_S=1.5, PM_T=1.15, WAIST_FRAC_R=0.0,
                            T_SHOE_R=2.0, COIL_AX_MARGIN_R=2.0, N_TURNS_S=4, N_TURNS_F=29,
                            I_FIELD_RATED=4.06, I_FIELD_BOOST=8.12, SPEED_RATED_RPM=800.0,
                            PM_MASS_BUDGET_KG=1.15)),
})

# ---- Pass 9 (2026-11-29): fixes from the 3D-field / thermal / structural / IPT /
# inverter checks (02_femm/fv3d_<tag>.json, thermal.json, structural.json,
# ipt_link.json, inverter.json) applied to a2t, h3 and ev1.
#   * magnets N42SH (magnets run 72-117 C; plain N42 is limited to 80 C)
#   * PEEK thrust pads = hard axial end stops; the tip balls only guide
#   * end caps thickened for <= 0.05 mm deflection under the end-magnet pull
#   * bearing preload against the magnetic negative stiffness of the housing
#   * IPT coupler 4:5 turns, rotor bus scheduled 16-40 V, module rated 280 W
#   * series / parallel changeover by contactor (1.6-7.6 W vs 26-122 W solid state)
_FIX = dict(PM_GRADE="N42SH", THRUST_PADS=True, IPT_TURNS_TX=4, IPT_TURNS_RX=5,
            IPT_P_PEAK=280.0, IPT_V_ROTOR_BUS=(16.0, 40.0))
# h3 / ev1 overheat as drawn (coil 206 / 178 C): aluminium stator hub spider +
# aluminium rotor flange ring; ev1 also water-glycol grooves in the stator hubs
_ALU = dict(STATOR_HUB_MAT="alu", ROTOR_FLANGE_MAT="alu")
DESIGNS["a2t"]["params"].update(_FIX, END_CAP_T=3.6, BRG_PRELOAD_N=117.0)
DESIGNS["h3"]["params"].update(dict(_FIX, **_ALU), END_CAP_T=3.6, BRG_PRELOAD_N=182.0,
                               INVERTER_DEVICE="GaN 100 V", INVERTER_F_SW=80e3)   # L_ph 8.5 uH
DESIGNS["ev1"]["params"].update(
    dict(_FIX, **_ALU), HUB_COOLANT=True, END_CAP_T=5.6, BRG_PRELOAD_N=236.0,
    # 6010 main bearings (87 000 h vs 2 800 h for the 61906) on sleeves over a
    # 40 / 24 mm axle tube (3 g pothole: SF 4.8 in 304, 16 in 17-4PH H1150)
    BRG_NAME="6010", BRG_ID=50.0, BRG_OD=80.0, BRG_W=16.0, BRG_BALL_D=8.7, BRG_RACE_T=3.5,
    R_AXLE_O=20.0, R_AXLE_BORE=12.0,
    # the 16 mm bearings sit in bosses on the caps: boards and flange move outboard
    R_RECT_PCB=(82.0, 100.0), R_ROTOR_DRIVER_PCB=(82.0, 100.0),
    R_OUT_FLANGE=(44.0, 62.0), OPT_CAP_R=(44.0, 46.0))

# radial (sketch 1), applied to params_radial.py
RADIAL = {
    "r2": dict(name="Harman R2 (radial)", sweep_id="Y10",
               params=dict(L_ACTIVE=67.0, AIRGAP=0.5, RAIL_RADIAL_CLEAR=0.3, T_HALBACH=3.5, T_PM_OUT=2.5,
                           T_BACK_IRON=6.0)),
}

# ---- Pass 10 (2026-11-30): A2-S = option 1 of 02_femm/order_switch_study.py.
# A2-T with NO rotor field coils (plain iron rotor poles, no IPT link, no rotor
# electronics) and the stator coils driven as a dual three-phase (6-phase)
# winding: on 24 slots / 20 poles that puts every coil exactly in phase with its
# own EMF.  The A2-T field-coil heat goes into the stator (J 5.0 -> 5.57 A/mm^2,
# same 128 W copper heat).  02_femm/a2s_sweep.json: the rotor disc length does
# not matter without coils (12 -> 6 mm: -6 mm stack); wider rotor poles add up to
# +5 % torque but push the stator tooth faces to 1.70-1.77 T at peak (> the 1.65 T
# rule, current-insensitive: it is the magnet flux they funnel in), so the A2-T
# pole width is kept.  11 turns on 8-coil phases: no field weakening coil, so
# 8 % less back-EMF than A2-T to keep its 3500 / 4800 rpm two-speed range.
DESIGNS["a2s"] = dict(
    name="Harman A2-S (stator-switched, iron-pole rotor)", sweep_id="a2s-S0/6",
    params=dict(DESIGNS["a2t"]["params"], ROTOR_FIELD=False, SIX_PHASE=True, N_PHASES=6, N_TURNS_S=11,
                J_S_RATED=5.573e6, J_S_PEAK=11.146e6, WAIST_FRAC_R=0.0, L_ROTOR=6.0,
                COIL_AX_MARGIN_R=1.5, T_SHOE_R=1.5))

# ---- Pass 12 (2026-12-02): A2-S refined for 50 000 h commercial HVAC / industrial duty
# (02_femm/a2s_hvac.py).  The
# electromagnetic design is unchanged (22.35 N*m, results_a2s.json).
#   * Si3N4-on-PEEK tip balls removed (231 MPa Hertz at 5 N > 120 MPa for 3e9 rev):
#     the discs are stable with free tips (structural.json: rotor k_mount / k_mag = 34,
#     stator 120); the railing lips + PEEK thrust pads stay as fault-only end stops
#   * 61906 (C 7.28 kN) -> 6006 (30 x 55 x 13, C 13.8 kN, C0 8.3 kN) 2Z, long-life
#     polyurea grease, in the end-cap bosses (outside the stator bore)
#   * reinforced axle: 17-4PH H1150, bore 20 -> 16 mm
#   * aluminium hub spider + rotor flange ring (the "improved" thermal configuration)
DESIGNS["a2s"]["params"].update(
    dict(_ALU), TIP_BALLS=False, BRG_NAME="6006", BRG_ID=30.0, BRG_OD=55.0, BRG_W=13.0,
    BRG_BALL_D=7.1, BRG_N_BALLS=11, BRG_RACE_T=3.0, R_AXLE_BORE=8.0, AXLE_MAT="17-4PH H1150",
    BRG_GREASE="polyurea long-life (SKF GJN / WT class)")

# ---- Pass 13 (2026-12-02): S-series = A2-S stator switching (no rotor field coils, dual
# three-phase stator) + the H-family face magnets on BOTH faces of every intermediate
# rotor disc (iron poles, no back iron in the intermediate discs; back iron only in the
# two end caps).  One stamping toolset: refined A2-S stator / rotor laminations, 6006
# bearings in the end caps, alu hub spider, no tip balls; only the axle, tie-bolts,
# drum length and the number of discs change.
# ROTOR_PM_T from 02_femm/s_series.py (6-point sweep 0.5-1.0 mm, N42SH).
_S_PM = {"s1": 1.0, "s2": 1.0, "s3": 1.0}          # rewritten by 02_femm/s_choose.py
_S_GRADE = {"s1": "N40EH", "s2": "N40EH", "s3": "N40EH"}
_S = dict(DESIGNS["a2s"]["params"], PM_T=1.0, T_SHOE_R=2.0, COIL_AX_MARGIN_R=2.0, PM_SEGMENTS=8)   # 8 seg: magnet eddy -75 %
DESIGNS.update({
    "s1": dict(name="Harman S1 (2+1, face magnets, stator-switched)", sweep_id="S1",
               params=dict(_S, N_STATOR_DISCS=2, PM_MASS_BUDGET_KG=0.40, ROTOR_PM_T=_S_PM["s1"], PM_GRADE=_S_GRADE["s1"],
                           MAT_PM=("N42" if _S_GRADE["s1"] == "N42SH" else _S_GRADE["s1"]))),
    "s2": dict(name="Harman S2 (3+2, face magnets, stator-switched)", sweep_id="S2",
               params=dict(_S, N_STATOR_DISCS=3, N_TURNS_S=7, PM_MASS_BUDGET_KG=0.60, ROTOR_PM_T=_S_PM["s2"], PM_GRADE=_S_GRADE["s2"],
                           MAT_PM=("N42" if _S_GRADE["s2"] == "N42SH" else _S_GRADE["s2"]))),
    "s3": dict(name="Harman S3 (4+3, face magnets, stator-switched)", sweep_id="S3",
               params=dict(_S, N_STATOR_DISCS=4, N_TURNS_S=5, PM_MASS_BUDGET_KG=0.80, ROTOR_PM_T=_S_PM["s3"], PM_GRADE=_S_GRADE["s3"],
                           MAT_PM=("N42" if _S_GRADE["s3"] == "N42SH" else _S_GRADE["s3"]))),
})

# ---- Pass 14 (2026-12-03): cast-carrier variant: stator-carrier webs grow from the hub ring only
# and stop 1 mm short of the rim (the potting fills the gap); stator and rotor-disc carriers are
# cast from mineral-filled epoxy (non-laminated, no fibres); potting cures at room temperature.
_DA = dict(CARRIER_WEBS="hub_only", CARRIER_WEB_GAP=1.0,
           CARRIER_MAT="mineral-filled cast epoxy (non-laminated, no fibres)",
           ROTOR_CARRIER_MAT="mineral-filled cast epoxy (non-laminated, no fibres)",
           POTTING_CURE="room temperature (< 50 C), filled epoxy class H")
DESIGNS["a2s_dA"] = dict(
    name="Harman A2-S cast-carrier variant (hub-only carrier webs, cast carriers)", sweep_id="a2s-dA",
    params=dict(DESIGNS["a2s"]["params"], **_DA))

# ---- Pass 15 (2026-12-03): finned axle heatsinks (02_femm/axle_heatsink.py): 6063 disc fins Ø170 x 1.5 @ 7 mm
# on the non-drive (mount) end + Ø14 copper-water heat pipe in the axle bore; leads in a 3 x 4 mm axle keyway.
# Axle extended outboard to carry the fin pack.
def _hs(n):
    return dict(HS_N_FINS=n, R_AXLE_BORE=8.0, Z_AXLE_0=-34.0 - (n * 7.0 + 2.0) - 4.0)
DESIGNS["a2s"]["params"].update(_hs(5))
DESIGNS["s1"]["params"].update(_hs(3))
DESIGNS["s2"]["params"].update(_hs(15))

# ---- Pass 16 (2026-12-03): the Pass 14 cast-carrier construction adopted into the
# A2-S production design and S1-S3 (same carrier construction).  Carriers are
# non-magnetic, so the electromagnetic results are unchanged; cast epoxy (~0.8 W/m K) conducts
# better than G10 (~0.3), so the thermal results stay conservative.  a2s_dA is kept as an alias.
for _t in ("a2s", "s1", "s2", "s3"):
    DESIGNS[_t]["params"].update(_DA)
DESIGNS["a2s_dA"] = dict(DESIGNS["a2s"], name=DESIGNS["a2s"]["name"] + " [= a2s]",
                         params=dict(DESIGNS["a2s"]["params"]))
