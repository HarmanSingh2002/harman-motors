"""
Structural check of the axial Harman motors a2t / h3 / ev1.

Inputs: 3D magnetic gap forces and disc stiffnesses (fv3d_<tag>.json), the
rotating-housing axial stiffness (computed here with the fv3d quasi-2D full
stack model), temperatures (thermal.json, "improved" configuration).

Checks
 1. end-cap deflection under the magnet pull (axisymmetric Kirchhoff plate FE),
    stator / rotor disc deflection and mounting stiffness vs the negative
    magnetic stiffness (stability)
 2. axial stability of the whole rotating housing (end caps + rotor discs move
    together on the bearings): magnetic stiffness vs bearing axial play ->
    required bearing preload
 3. Si3N4 tip balls in the PEEK rails: Hertz contact stress if a disc is pushed
    onto its end stop
 4. bearings: L10 life (61906 thin section; ev1 with in-wheel loads)
 5. axle bending (ev1 wheel loads)
 6. overspeed: rotor disc hoop stress, magnet bond shear, drum hoop stress
 7. thermal drift of the running gaps (drum aluminium vs axle stainless)
Limit for any running-gap change: 10 % of the 0.5 mm gap (0.05 mm).

Run: python 02_femm/structural_check.py [tags...]   -> structural.json (default a2t h3 ev1; other entries kept)
"""
import importlib
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
GAP_TOL = 0.05e-3
E = dict(alu=69e9, g10=18e9, steel=200e9, ss=193e9, peek=6e9, si3n4=310e9)
NU = dict(alu=0.33, g10=0.15, steel=0.3, ss=0.29, peek=0.4, si3n4=0.27)
BRG = {"61906": dict(d=30, D=47, B=7, C=7.28e3, C0=4.55e3),
       "6010": dict(d=50, D=80, B=16, C=22.9e3, C0=16.6e3),
       "6006": dict(d=30, D=55, B=13, C=13.8e3, C0=8.3e3)}
BOOST_FORCE = 1.10           # boost field + load raise the gap flux ~5 % -> force ~10 %


def load_params(tag):
    os.environ["MOTOR_DESIGN"] = tag
    import params as P
    importlib.reload(P)
    return P


# ------------------------------------------------------------ plate FE
def plate(r_i, r_o, D_of_r, q_of_r, bc_i, bc_o, ne=200, nu=0.3):
    """Axisymmetric Kirchhoff annular plate, Hermite elements.
    bc: 'clamped' | 'ss' | 'guided' | 'free'.  Returns r, w (deflection, +q direction)."""
    r = np.linspace(r_i, r_o, ne + 1)
    nd = 2 * (ne + 1)
    K = np.zeros((nd, nd))
    F = np.zeros(nd)
    gp, gw = np.polynomial.legendre.leggauss(4)
    for e in range(ne):
        r1, r2 = r[e], r[e + 1]
        h = r2 - r1
        ke = np.zeros((4, 4))
        fe = np.zeros(4)
        for x, wq in zip(gp, gw):
            s = 0.5 * (x + 1)
            rr = r1 + s * h
            N = np.array([1 - 3 * s ** 2 + 2 * s ** 3, h * (s - 2 * s ** 2 + s ** 3),
                          3 * s ** 2 - 2 * s ** 3, h * (-s ** 2 + s ** 3)])
            dN = np.array([-6 * s + 6 * s ** 2, h * (1 - 4 * s + 3 * s ** 2),
                           6 * s - 6 * s ** 2, h * (-2 * s + 3 * s ** 2)]) / h
            d2N = np.array([-6 + 12 * s, h * (-4 + 6 * s), 6 - 12 * s, h * (-2 + 6 * s)]) / h ** 2
            B = np.vstack([d2N, dN / rr])
            Dm = D_of_r(rr) * np.array([[1, nu], [nu, 1]])
            ke += B.T @ Dm @ B * 2 * math.pi * rr * 0.5 * h * wq
            fe += N * q_of_r(rr) * 2 * math.pi * rr * 0.5 * h * wq
        dofs = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        K[np.ix_(dofs, dofs)] += ke
        F[dofs] += fe
    fixed = []
    for node, bc in ((0, bc_i), (ne, bc_o)):
        if bc in ("clamped", "ss"):
            fixed.append(2 * node)
        if bc in ("clamped", "guided"):
            fixed.append(2 * node + 1)
    free = [i for i in range(nd) if i not in fixed]
    a = np.zeros(nd)
    a[free] = np.linalg.solve(K[np.ix_(free, free)], F[free])
    return r, a[0::2]


def D_plate(Emod, t, nu):
    return Emod * t ** 3 / (12 * (1 - nu ** 2))


def annulus_q(F, ra, rb):
    q0 = F / (math.pi * (rb ** 2 - ra ** 2))
    return lambda r: q0 if ra <= r <= rb else 0.0


def mean_w(r, w, ra, rb):
    m = (r >= ra) & (r <= rb)
    return float(np.sum(w[m] * r[m]) / np.sum(r[m]))


# ------------------------------------------------------------ magnetics
def housing_stiffness(P, delta=0.1):
    """Net axial force on the rotating assembly (end caps + rotor discs) when it
    moves +delta mm relative to the stator stack (fv3d quasi-2D full stack)."""
    import fv3d
    importlib.reload(fv3d)
    lay = [(n, k) for n, k, _, _ in P.stack()]

    def solve(sign):
        gd = {}
        for i, (n, k) in enumerate(lay):
            if k != "gap":
                continue
            stator_above = i + 1 < len(lay) and lay[i + 1][1] == "stator"
            # rotating part below the gap moves up -> the gap closes when the stator is above
            gd[n] = P.AIRGAP - sign * delta if stator_above else P.AIRGAP + sign * delta
        g = fv3d.Grid(full=True, q2d=True, gap_delta=gd)
        m = fv3d.Model(g)
        m.build(0.0).solve((0,) * len(fv3d.PHASES), fv3d.I_F_RATED)    # no field coils on a2s
        f = m.gap_forces()
        net = 0.0
        for i, (n, k) in enumerate(lay):
            if k == "gap":
                stator_above = i + 1 < len(lay) and lay[i + 1][1] == "stator"
                net += f[n] if stator_above else -f[n]     # rotating part pulled towards its stator
        return net
    f1 = solve(+1)
    return f1 / delta, f1                                # N/mm (net force is 0 when centred)


# ------------------------------------------------------------ contact
def hertz_ball_groove(F, d_ball, conformity=0.52, race="peek"):
    """Max contact pressure [Pa] of a Si3N4 ball in a circular groove (PEEK rail or steel race insert)."""
    R = d_ball / 2
    rg = conformity * d_ball
    # principal curvatures: ball 1/R, 1/R; groove 0 along, -1/rg across
    A = 0.5 * (1 / R + 0)
    B = 0.5 * (1 / R + 1 / R - 1 / rg)
    Rx, Ry = 1 / (2 * A), 1 / (2 * B)
    Re = math.sqrt(Rx * Ry)
    Es = 1 / ((1 - NU["si3n4"] ** 2) / E["si3n4"] + (1 - NU[race] ** 2) / E[race])
    a = (3 * F * Re / (4 * Es)) ** (1 / 3)
    return 3 * F / (2 * math.pi * a * a)


def l10_hours(C, P_eq, rpm):
    return (C / P_eq) ** 3 * 1e6 / (60 * rpm)


def deep_groove_P(Fr, Fa, C0):
    e = 0.22 * (Fa / C0 / 0.025) ** 0.23 if Fa > 0 else 0.2
    if Fr <= 0 or Fa / Fr <= e:
        return Fr
    Y = 0.44 / e
    return 0.56 * Fr + Y * Fa


def main():
    path = os.path.join(HERE, "structural.json")
    out = json.load(open(path)) if os.path.exists(path) else {}       # other designs: kept
    thermal = json.load(open(os.path.join(HERE, "thermal.json")))
    for tag in sys.argv[1:] or ["a2t", "h3", "ev1"]:
        P = load_params(tag)
        fv = json.load(open(os.path.join(HERE, f"fv3d_{tag}.json")))
        f3 = fv["3d"]["no_load"]["gap_forces_N"]
        fq = fv["q2d"]["no_load"]["gap_forces_N"]
        ratio = {k: f3[k] / fq[k] for k in f3}
        stf = fv["stiffness"]
        r = {}
        lay = P.stack()
        ra, rb = P.CORE_SECTIONS[0][0] * 1e-3, P.CORE_SECTIONS[-1][1] * 1e-3
        # -------- 1a end cap (aluminium plate; tape-wound back iron adds no bending stiffness)
        F_end = f3["gap1"] * BOOST_FORCE
        r_i, r_o = P.BRG_OD / 2e3 + 3e-3, P.R_DRUM_I * 1e-3
        cases = {}
        for t_mm in (P.END_CAP_T, 6.0, 8.0, 10.0, 12.0):
            Dp = D_plate(E["alu"], t_mm * 1e-3, NU["alu"])
            for bc in (("ss", "clamped"), ("ss", "ss")):
                rr, w = plate(r_i, r_o, lambda x: Dp, annulus_q(F_end, ra, rb), bc[0], bc[1], nu=NU["alu"])
                cases[(t_mm, bc)] = (float(np.max(np.abs(w))), mean_w(rr, w, ra, rb))
        w_now = cases[(P.END_CAP_T, ("ss", "clamped"))][0]
        w_now_ss = cases[(P.END_CAP_T, ("ss", "ss"))][0]
        # thickness needed (clamped rim, w ~ 1/t^3)
        t_req = P.END_CAP_T * (w_now / GAP_TOL) ** (1 / 3)
        t_req_ss = P.END_CAP_T * (w_now_ss / GAP_TOL) ** (1 / 3)
        dm = 2 * math.pi * (r_o ** 2 - r_i ** 2) * (max(t_req, P.END_CAP_T) - P.END_CAP_T) * 1e-3 * 2700
        # ribbed alternative: 3.5 mm skin + 24 radial ribs 4 mm wide x h tall -> equivalent thickness
        r["end_cap"] = dict(force_N=F_end, t_mm=P.END_CAP_T, w_max_mm=w_now * 1e3,
                            w_max_ss_rim_mm=w_now_ss * 1e3, limit_mm=GAP_TOL * 1e3,
                            ok=w_now <= GAP_TOL, t_required_mm=t_req, t_required_ss_rim_mm=t_req_ss,
                            added_mass_both_caps_kg=dm,
                            table={f"{t}mm {b[1]}": dict(w_max_mm=v[0] * 1e3, w_mean_mm=v[1] * 1e3)
                                   for (t, b), v in cases.items()})
        # -------- 1b discs: mounting stiffness vs magnetic stiffness, deflection under net pull
        discs = {}
        for name, d in stf.items():
            if name == "gap_forces_full_q2d_N":
                continue
            k_mag = d["k_N_per_mm"] * ratio.get(d["gaps"][0], 1.0)
            F_net = d["net_force_N"] * ratio.get(d["gaps"][0], 1.0) * BOOST_FORCE
            if name.startswith("stator"):
                # G10 + potted cores, clamped on the hub, outer tip free (balls only guide)
                Dp = D_plate(E["g10"], P.L_STATOR * 1e-3, NU["g10"])
                r_in, r_out, bc = P.R_SHUB_O * 1e-3, P.R_SRIM_O * 1e-3, ("clamped", "free")
            else:
                Dp = D_plate(E["g10"], P.L_ROTOR * 1e-3, NU["g10"])
                r_in, r_out, bc = P.R_RRIM_I * 1e-3, P.R_DRUM_I * 1e-3, ("free", "clamped")
            rr, w1 = plate(r_in, r_out, lambda x: Dp, annulus_q(1.0, ra, rb), bc[0], bc[1], nu=NU["g10"])
            wm = mean_w(rr, w1, ra, rb)
            k_mount = 1.0 / wm * 1e-3                  # N/mm
            discs[name] = dict(k_magnetic_N_per_mm=k_mag, k_mount_N_per_mm=k_mount,
                               stability_margin=k_mount / max(abs(k_mag), 1e-9),
                               net_pull_N=F_net, deflection_net_mm=abs(F_net) * float(np.max(np.abs(w1))) * 1e3,
                               stable=k_mount > abs(k_mag))
        r["discs"] = discs
        # -------- 2 rotating housing on its bearings
        k_h, f_h = housing_stiffness(P)
        k_h *= np.mean(list(ratio.values()))
        play = 0.10                                     # mm, axial play of an unpreloaded 61906 (C3)
        r["housing"] = dict(k_magnetic_N_per_mm=k_h, force_at_full_play_N=k_h * play,
                            bearing_axial_play_mm=play,
                            required_preload_N=1.5 * k_h * 0.02,          # keep motion < 0.02 mm
                            note="end caps + rotor discs move together; without preload the housing "
                                 "snaps to one side of the bearing play")
        # -------- 3 axial end stop: disc pushed onto its stop by the boost net pull
        nets = [abs(v["net_pull_N"]) for v in discs.values()]
        F_stop = max(nets + [1.0])
        if P.THRUST_PADS:
            # flat PEEK pads in the railing lips take the axial load (one lip face:
            # N_THRUST_PADS pads); the balls run in a flat track with BALL_AX_FLOAT
            # > THRUST_PAD_CLEAR of axial freedom, so they carry no axial load
            p_pad = F_stop / (P.N_THRUST_PADS * P.THRUST_PAD_AREA)            # MPa
            defl = max(v["deflection_net_mm"] for v in discs.values())
            r["tip_balls"] = dict(
                end_stop="flat PEEK thrust pads", ball_axial_load_N=0.0,
                stop_force_N=F_stop, pads_per_face=P.N_THRUST_PADS, pad_area_mm2=P.THRUST_PAD_AREA,
                pad_pressure_MPa=p_pad, peek_limit_MPa=120.0, ok=p_pad < 120.0,
                pad_clearance_mm=P.THRUST_PAD_CLEAR, ball_float_mm=P.BALL_AX_FLOAT,
                max_disc_deflection_mm=defl, pads_touch_in_operation=defl >= P.THRUST_PAD_CLEAR,
                tip_balls_fitted=getattr(P, "TIP_BALLS", True),
                note="fault-only stop: the discs run clear of the pads (deflection < clearance); "
                     "PEEK is not rated for continuous rubbing at rim speed")
        else:
            # balls are the end stop: Hertz contact of a ball in its groove
            F_ball = F_stop / P.N_BALLS_O
            p_ball = hertz_ball_groove(F_ball, P.BALL_D * 1e-3)
            p_steel = hertz_ball_groove(F_ball, P.BALL_D * 1e-3, race="steel")
            # static limit 120 MPa PEEK, 2500 MPa hardened 440C strip
            r["tip_balls"] = dict(end_stop="tip balls", load_per_ball_N=F_ball, hertz_MPa=p_ball / 1e6,
                                  peek_limit_MPa=120.0, ok=p_ball / 1e6 < 120.0,
                                  steel_race_hertz_MPa=p_steel / 1e6, steel_race_limit_MPa=2500.0,
                                  steel_race_ok=p_steel / 1e6 < 2500.0)
        # -------- 4 bearings
        rpm = P.SPEED_RATED_RPM
        z_brg = 0.5 * (sum(P.Z_BRG_B) - sum(P.Z_BRG_A)) * 1e-3     # bearing span
        Fa_mag = k_h * play
        if tag == "ev1":
            W = 450 * 9.81 / 4                         # light EV, 450 kg GVW, 4 in-wheel motors
            R_t = 0.25
            duty = [(0.85, 1.3 * W, 0.0), (0.15, 1.3 * W, 0.6 * W)]        # straight / cornering
            res_b = {}
            for bname in ("61906", "6010"):
                b = BRG[bname]
                inv = 0.0
                for frac, Fv, Fl in duty:
                    Fr_max = Fv / 2 + Fl * R_t / z_brg
                    P_eq = deep_groove_P(Fr_max, Fl + 0.0, b["C0"])
                    inv += frac / l10_hours(b["C"], P_eq, 600.0)
                res_b[bname] = dict(L10_h=1 / inv, static_ok=1.3 * W / 2 + 0.6 * W * R_t / z_brg < b["C0"])
            r["bearings"] = dict(load_case="light EV 450 kg / 4 wheels, R_tyre 0.25 m, 600 rpm mean",
                                 span_mm=z_brg * 1e3, options=res_b, target_h=8000)
            # -------- 5 axle bending, single-side mount (knuckle on side A)
            arm = (0.5 * P.L_STACK - P.Z_AXLE_0) * 1e-3
            for D_o, D_i, mat, sy in ((2 * P.R_AXLE_O, 2 * P.R_AXLE_BORE, "304", 215e6),
                                      (40.0, 24.0, "304", 215e6), (40.0, 24.0, "17-4PH H1150", 725e6)):
                Z = math.pi * ((D_o * 1e-3) ** 4 - (D_i * 1e-3) ** 4) / (32 * D_o * 1e-3)
                M = 3.0 * W * arm                       # 3 g pothole
                s = M / Z
                r.setdefault("axle", {})[f"{D_o:.0f}/{D_i:.0f} {mat}"] = dict(
                    moment_Nm=M, stress_MPa=s / 1e6, yield_MPa=sy / 1e6, SF=sy / s)
        else:
            Fr = 300.0                                 # generic drive: 300 N per bearing
            for bname in sorted({"61906", getattr(P, "BRG_NAME", "61906")}):
                b = BRG[bname]
                P_eq = deep_groove_P(Fr, Fa_mag, b["C0"])
                r.setdefault("bearings", dict(load_case=f"generic 300 N radial + magnetic axial {Fa_mag:.0f} N "
                                                        f"(unpreloaded play), {rpm:.0f} rpm", options={}))
                r["bearings"]["options"].update({bname: dict(L10_h=l10_hours(b["C"], P_eq, rpm),
                                                          L10_h_preloaded=l10_hours(
                                                              b["C"], deep_groove_P(Fr, 1.5 * k_h * 0.02, b["C0"]), rpm))})
                r["bearings"]["fitted"] = getattr(P, "BRG_NAME", "61906")
        # -------- 6 overspeed
        n_max = 6000.0 if tag != "ev1" else 1600.0
        w = n_max * 2 * math.pi / 60
        r_d = P.R_DRUM_O * 1e-3
        # rotor disc: G10 with cores + coils smeared (mass ratio ~4)
        sig_disc = (3 + NU["g10"]) / 8 * 1900 * 4.0 * w ** 2 * (P.R_DRUM_I * 1e-3) ** 2
        t_pm = max(P.PM_T, getattr(P, "ROTOR_PM_T", 0.0)) * 1e-3
        tau_bond = 7500 * t_pm * w ** 2 * rb                 # magnet segment, radial inertia / bond area
        sig_drum = 2700 * w ** 2 * r_d ** 2
        r["overspeed"] = dict(rpm=n_max, rotor_disc_hoop_MPa=sig_disc / 1e6, g10_allow_MPa=60.0,
                              magnet_bond_shear_MPa=tau_bond / 1e6, adhesive_allow_MPa=5.0,
                              drum_hoop_MPa=sig_drum / 1e6, alu_allow_MPa=120.0)
        # -------- 7 thermal drift of the gaps
        th = thermal[tag]["improved"]["rated_temps_C"]
        T_drum = th["drum"]
        T_axle = th["axle"]
        zmid = 0.5 * P.L_STACK
        drift = {}
        for i, (n, k, z0, z1) in enumerate(lay):
            if k != "gap":
                continue
            # gap position measured from the mid-plane; rotating side located by the drum,
            # stator side by the axle (stator hub spacers)
            zc = 0.5 * (z0 + z1)
            d = abs(zc - zmid) * 1e-3
            stator_above = i + 1 < len(lay) and lay[i + 1][1] == "stator"
            stator_outer = (stator_above and zc < zmid) or (not stator_above and zc > zmid)
            grow_rot = 23e-6 * (T_drum - 20) * d
            grow_sta = 17e-6 * (T_axle - 20) * d
            # positive = gap opens
            drift[n] = ((grow_rot - grow_sta) if not stator_outer else (grow_sta - grow_rot)) * 1e3
        r["thermal_gap_drift_mm"] = dict(T_drum=T_drum, T_axle=T_axle, gaps=drift,
                                         max_abs=max(abs(v) for v in drift.values()))
        out[tag] = r
        ec = r["end_cap"]
        print(f"{tag}: end-cap pull {ec['force_N'] / 1e3:.2f} kN -> {ec['w_max_mm']:.3f} mm with {ec['t_mm']} mm Al "
              f"(limit 0.05) {'OK' if ec['ok'] else 'FAIL'}; needs {math.ceil(ec['t_required_mm'] * 10) / 10:.1f} mm "
              f"({math.ceil(ec['t_required_ss_rim_mm'] * 10) / 10:.1f} mm if the rim only pins), +{ec['added_mass_both_caps_kg']:.2f} kg")
        for n, d in discs.items():
            print(f"   {n}: magnetic stiffness {d['k_magnetic_N_per_mm']:8.0f} N/mm, mount {d['k_mount_N_per_mm']:9.0f} N/mm "
                  f"(margin x{d['stability_margin']:.0f}), net pull {d['net_pull_N']:7.0f} N -> {d['deflection_net_mm'] * 1e3:.1f} um")
        print(f"   housing: magnetic stiffness {k_h:.0f} N/mm -> {k_h * play:.0f} N at full bearing play; "
              f"preload >= {r['housing']['required_preload_N']:.0f} N")
        tb = r["tip_balls"]
        if P.THRUST_PADS:
            print(f"   end stop: {tb['stop_force_N']:.0f} N on {tb['pads_per_face']} x {tb['pad_area_mm2']:.0f} mm^2 PEEK pads -> "
                  f"{tb['pad_pressure_MPa']:.1f} MPa (limit ~120) {'OK' if tb['ok'] else 'FAIL'}; balls 0 N axial; "
                  f"disc deflection {tb['max_disc_deflection_mm'] * 1e3:.0f} um < pad clearance {tb['pad_clearance_mm'] * 1e3:.0f} um")
        else:
            print(f"   tip balls {tb['load_per_ball_N']:.1f} N each -> {tb['hertz_MPa']:.0f} MPa on PEEK (limit ~120); "
                  f"{tb['steel_race_hertz_MPa']:.0f} MPa on a 440C race strip (limit 2500)")
        print(f"   bearings: {json.dumps(r['bearings']['options'])}")
        if "axle" in r:
            print(f"   axle: " + "; ".join(f"{k}: {v['stress_MPa']:.0f} MPa SF {v['SF']:.1f}" for k, v in r["axle"].items()))
        o = r["overspeed"]
        print(f"   overspeed {o['rpm']:.0f} rpm: disc {o['rotor_disc_hoop_MPa']:.1f} MPa, magnet bond "
              f"{o['magnet_bond_shear_MPa']:.2f} MPa, drum {o['drum_hoop_MPa']:.1f} MPa")
        print(f"   thermal gap drift (rated, improved cooling): max {r['thermal_gap_drift_mm']['max_abs'] * 1e3:.0f} um")
    json.dump(out, open(path, "w"), indent=1)
    print("wrote structural.json")


if __name__ == "__main__":
    main()
