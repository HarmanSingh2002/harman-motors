"""
A2-S study (option 1 of order_switch_study.py): A2-T with NO rotor field coils
and the stator driven per coil -- as a dual three-phase (6-phase) winding,
which on 24 slots / 20 poles puts every coil exactly in phase with its own
EMF (12 coil-EMF directions every 30 deg el. = 6 phases + polarity).

Every case at the A2-T rated copper heat (stator + field, results_a2t.json),
all of it in the stator here (J_S raised).  Without coils the rotor poles no
longer need slot room, so the rotor pole width (COIL_W_R sets the slot
2 * COIL_W_R + SLOT_WEB) and the rotor disc length L_ROTOR are swept.

3 radial slices, 6 rotor positions 1 deg apart (covers the 3 deg cogging and
the 6 deg 6th-harmonic periods); peak case at 2x rated J for the flux densities.

Run:  python 02_femm/a2s_sweep.py [ids...]
(one FEMM job at a time -- see CLAUDE.md).  Writes 02_femm/a2s_sweep.json
"""
import cmath
import json
import math
import os
import sys
import time

os.environ["MOTOR_DESIGN"] = "a2t"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "sweep"))
import femm_model as M  # noqa: E402
import axial_v1_check as AC  # noqa: E402
import femm  # noqa: E402
import gen_axial as G  # noqa: E402

P = M.P
M.GAP_CONTOUR_STEP = 10.0
OUT = os.path.join(HERE, "a2s_sweep.json")
A2T = json.load(open(os.path.join(HERE, "results_a2t.json")))["electrical"]
HEAT = A2T["P_cu_stator_W"] + A2T["P_field_W"]
BASE = {k: getattr(P, k) for k in dir(P) if k.isupper()}
POSITIONS = [float(k) for k in range(6)]

SIX = dict(SIX_PHASE=True, N_PHASES=6, N_TURNS_S=12, ROTOR_FIELD=False)
CASES = [("A2T", "A2-T as built (3-phase, field 4.07 A)", dict(ROTOR_FIELD=True)),
         ("T3", "A2-T, field coils off, 3-phase", dict(ROTOR_FIELD=False)),
         ("S0", "6-phase, A2-T rotor (coil slots empty)", dict(SIX))]
for cw in (2.5, 1.5, 0.75):
    for lr in (12.0, 8.0, 6.0):
        CASES.append((f"S{cw:g}_{lr:g}", f"6-phase, rotor slot {2 * cw + 0.8:.1f} mm, rotor {lr:g} mm",
                      dict(SIX, COIL_W_R=cw, WAIST_FRAC_R=0.0, L_ROTOR=lr,
                           COIL_AX_MARGIN_R=min(1.5, lr / 4), T_SHOE_R=min(1.5, lr / 4))))

# round 2: the wide poles push the stator faces past 1.65 T at peak -> in-between
# pole widths, or the wide poles with thinner magnets (rotor 6 mm: length does not matter)
for cw, pm in ((3.5, 1.40), (3.0, 1.40), (2.5, 1.25), (1.5, 1.25), (1.5, 1.15)):
    CASES.append((f"R{cw:g}_pm{pm:g}", f"6-phase, rotor slot {2 * cw + 0.8:.1f} mm, rotor 6 mm, magnets {pm:g} mm",
                  dict(SIX, COIL_W_R=cw, WAIST_FRAC_R=0.0, L_ROTOR=6.0, COIL_AX_MARGIN_R=1.5, T_SHOE_R=1.5, PM_T=pm)))


def setup(over):
    for k, v in BASE.items():
        setattr(P, k, v)
    P.ROTOR_FIELD = True
    for k, v in over.items():
        setattr(P, k, v)
    P.rederive()
    p0 = P.N_PHASES * P.I_RATED_RMS ** 2 * P.stator_phase_resistance()
    p_f = P.I_FIELD_RATED ** 2 * P.field_resistance() if P.ROTOR_FIELD else 0.0
    P.J_S_RATED = BASE["J_S_RATED"] * math.sqrt((HEAT - p_f) / p0)
    P.J_S_PEAK = 2 * P.J_S_RATED
    P.rederive()
    return p_f


def evaluate(cid, label, over):
    p_f = setup(over)
    i_f = P.I_FIELD_RATED if P.ROTOR_FIELD else 0.0
    mach = AC.Machine()
    pp = P.POLE_PAIRS
    mid = [1]
    uvw = {}

    def grab(k, s, used):
        uvw[k] = [femm.mo_getcircuitproperties(c)[2] / P.PARALLEL_PATHS for c in "UVW"] if P.SIX_PHASE else None

    r0 = mach.run(0.0, (0,) * 6, i_f, only=mid, probe=grab)
    sv1 = AC.space_vector(r0["psi"])
    d0 = cmath.phase(sv1)
    shift = cmath.phase(AC.space_vector(uvw[1]) / sv1) if P.SIX_PHASE else 0.0
    r1 = mach.run(2.0, (0,) * 6, i_f, only=mid)
    sgn = 1.0 if cmath.phase(AC.space_vector(r1["psi"]) / sv1) > 0 else -1.0

    def cur(th, amp):
        ang = d0 + sgn * pp * math.radians(th) + sgn * math.pi / 2
        c = AC.abc(amp, ang)
        return c + AC.abc(amp, ang + shift) if P.SIX_PHASE else c + [0, 0, 0]

    i_pk = P.I_RATED_RMS * math.sqrt(2)
    tq, b_rated = [], None
    for i, th in enumerate(POSITIONS):
        r = mach.run(th, cur(th, i_pk), i_f, want_b=(i == 0))
        tq.append(r["torque"])
        if i == 0:
            b_rated = {k: max(x[k] for x in r["b"]) for k in r["b"][0]}
        print(f"  {cid} @ {th:.0f} deg: {r['torque']:.2f} N*m", flush=True)
    pk = mach.run(POSITIONS[2], cur(POSITIONS[2], 2 * i_pk), 2 * i_f if P.ROTOR_FIELD else 0.0, want_b=True)
    b_pk = {k: (min if k == "pm_min_B_along_M" else max)(x[k] for x in pk["b"]) for k in pk["b"][0]}
    mach.cleanup()
    fill_f = P.FILL_F
    if not P.ROTOR_FIELD:
        P.FILL_F = 0.0                         # no rotor copper in the mass estimate
    mass, _ = G.mass_estimate(1)
    P.FILL_F = fill_f
    t = sum(tq) / len(tq)
    p_cu = P.N_PHASES * P.I_RATED_RMS ** 2 * P.stator_phase_resistance()
    row = dict(id=cid, label=label, over={k: v for k, v in over.items()}, torque=t, torque_pos=tq,
               ripple_pk_pk=(max(tq) - min(tq)) / t, peak_torque=pk["torque"], heat_W=p_cu + p_f,
               stator_cu_W=p_cu, field_W=p_f, J_S_rated=P.J_S_RATED / 1e6, I_rated_rms=P.I_RATED_RMS,
               set2_shift_deg=math.degrees(shift), direction=sgn, mass_est_kg=mass, Nm_per_kg=t / mass,
               stack_mm=P.L_STACK, b_rated=b_rated, b_peak=b_pk,
               b_peak_iron=max(b_pk[k] for k in ("stator_tooth", "rotor_pole", "back_iron")))
    print(f"{cid:10s} {t:6.2f} N*m  ripple {100 * row['ripple_pk_pk']:4.1f} %  peak {pk['torque']:5.1f}  "
          f"B_pk {row['b_peak_iron']:.2f} T  mass~{mass:.2f} kg  stack {P.L_STACK:.1f} mm  "
          f"(set-2 shift {row['set2_shift_deg']:+.0f} deg)", flush=True)
    return row


def main():
    ids = [a for a in sys.argv[1:] if not a.startswith("-")]
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    out["heat_W"] = HEAT
    M.open_femm()
    t0 = time.time()
    for cid, label, over in CASES:
        if ids and cid not in ids:
            continue
        out[cid] = evaluate(cid, label, over)
        with open(OUT, "w") as fh:
            json.dump(out, fh, indent=1)
    M.close_femm()
    ref = out.get("A2T", {}).get("torque")
    print(f"\n{'id':10s} {'N*m':>7s} {'vs A2T':>7s} {'ripple':>7s} {'peak':>6s} {'B_pk':>5s} {'kg~':>6s} {'stack':>6s}")
    for cid, *_ in CASES:
        if cid in out:
            r = out[cid]
            rel = f"{100 * (r['torque'] / ref - 1):+6.1f}%" if ref else ""
            print(f"{cid:10s} {r['torque']:7.2f} {rel:>7s} {100 * r['ripple_pk_pk']:6.1f}% {r['peak_torque']:6.1f} "
                  f"{r['b_peak_iron']:5.2f} {r['mass_est_kg']:6.2f} {r['stack_mm']:6.1f}")
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
