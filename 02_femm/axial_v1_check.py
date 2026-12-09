"""
Magnetic check for the axial Harman motor (sketch 2).  Started as the v1
baseline check; it now checks whatever 01_specs/params.py describes and
tags its outputs with params.DESIGN_TAG (v1 results: 02_femm/v1_baseline/).

Run:  python 02_femm/axial_v1_check.py [--quick]
(one FEMM script at a time -- see CLAUDE.md)

What it does (params.N_FEMM_SLICES radial 2D slices, torques summed):
  1. no-load sweep      -> phase flux linkage, back-EMF constant, d-axis angle
  2. current-angle sweep -> confirms where the torque peak sits
  3. commutated rotation -> torque at every rotor position over one electrical
                            cycle with sinusoidal q-axis currents
  4. excitation variants -> magnets only / + field coils / field coils only
  5. peak-current case   -> flux densities at 2x current with field boost
Outputs (all in 02_femm/, <tag> = params.DESIGN_TAG):
  axial_<tag>_<slice>.fem/.ans   rated-load solution of each slice
  results_<tag>.json, torque_<tag>.png, bfield_<tag>.png
"""
import cmath
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import femm_model as M  # noqa: E402
import iron_loss as IL  # noqa: E402

P = M.P
import femm  # noqa: E402

QUICK = "--quick" in sys.argv          # coarser sweeps for a fast smoke run
A120 = cmath.exp(2j * math.pi / 3)
TAG = P.DESIGN_TAG
SLICE_NAMES = (["inner", "outer"] if P.N_FEMM_SLICES == 2 else
               ["inner", "mid", "outer"] if P.N_FEMM_SLICES == 3 else
               [f"s{k}" for k in range(P.N_FEMM_SLICES)])
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]   # validated categorical order
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def abc(amplitude, angle_rad):
    return [amplitude * math.cos(angle_rad - k * 2 * math.pi / 3) for k in range(3)]


SIX = getattr(P, "SIX_PHASE", False)          # dual three-phase: set 2 = U, V, W
FIELD = getattr(P, "ROTOR_FIELD", True)       # False: iron-pole rotor, no field coils
SHIFT = [0.0]                                 # set-2 current angle vs set 1 (from the no-load psi)


def drive(amplitude, angle_rad):
    """Phase currents: one 3-phase set, or both sets of a 6-phase winding."""
    c = abc(amplitude, angle_rad)
    return c + abc(amplitude, angle_rad + SHIFT[0]) if SIX else c


def torque_psi(p, psi, cur):
    """T = 1.5 p Im(conj(psi) i), summed over the winding sets."""
    t = 1.5 * p * (space_vector(psi).conjugate() * space_vector(cur)).imag
    if SIX:
        t += 1.5 * p * (space_vector(psi[3:]).conjugate() * space_vector(cur[3:])).imag
    return t


def space_vector(v):
    return (2.0 / 3.0) * (v[0] + A120 * v[1] + A120 ** 2 * v[2])


class Machine:
    """All slices together; every method returns totals over the slices."""

    def __init__(self):
        self.slices = [M.Slice(k) for k in range(len(P.femm_slices()))]
        self.work = [os.path.join(HERE, f"_work_{n}.fem") for n in SLICE_NAMES]
        self.n_solves = 0

    def run(self, theta, i_abc, i_field, pm_on=True, want_b=False, save_as=None,
            probe=None, only=None):
        """Solve every slice (or only the slice indices in `only`) and sum.
        probe(k, slice, theta_used) is called while each solution is loaded."""
        torque, psi, parts, check = 0.0, None, [], 0.0
        breport = []
        for k, s in enumerate(self.slices):
            if only is not None and k not in only:
                continue
            path = self.work[k] if save_as is None else os.path.join(HERE, save_as[k])
            used = s.build_and_solve(theta, i_abc, i_field, pm_on, path)
            self.n_solves += 1
            t = s.force_wst() * s.r * 1e-3
            check += s.force_gaplines() * s.r * 1e-3
            torque += t
            parts.append(t)
            fl = s.flux_linkages()
            psi = fl if psi is None else [a + b for a, b in zip(psi, fl)]
            if want_b:
                breport.append(s.b_report(used))
            if probe is not None:
                probe(k, s, used)
        return dict(torque=torque, torque_slices=parts, torque_lines=check,
                    psi=psi, b=breport)

    def sweep_angle(self, theta, amplitude, angles_rad, i_field, cur=abc):
        """Fixed rotor, rotate the current vector (no geometry rebuild)."""
        out = [dict(torque=0.0, psi=None) for _ in angles_rad]
        for k, s in enumerate(self.slices):
            s.build_and_solve(theta, (0, 0, 0), i_field, True, self.work[k])   # meshable position
            for n, ang in enumerate(angles_rad):
                s.set_currents(cur(amplitude, ang), i_field)
                s.solve(self.work[k])
                self.n_solves += 1
                out[n]["torque"] += s.force_wst() * s.r * 1e-3
                fl = s.flux_linkages()
                out[n]["psi"] = fl if out[n]["psi"] is None else [a + b for a, b in zip(out[n]["psi"], fl)]
        return out

    def cleanup(self):
        for w in self.work:
            for ext in (".fem", ".ans"):
                f = w[:-4] + ext
                if os.path.exists(f):
                    os.remove(f)


def design_summary():
    """Key parameters + the CAD mass report, so results_<tag>.json stands alone."""
    keys = ["N_SLOTS", "N_POLES", "R_CORE_I", "R_CORE_O", "AIRGAP", "L_STATOR", "L_ROTOR",
            "BACK_IRON_T", "PM_T", "PM_ARC_RATIO", "PM_SEGMENTS", "COIL_W_S", "COIL_W_R",
            "T_SHOE_S", "T_SHOE_R", "WAIST_FRAC_S", "WAIST_FRAC_R", "N_TURNS_S",
            "PARALLEL_PATHS", "N_TURNS_F", "I_RATED_RMS", "I_PEAK_RMS", "I_FIELD_RATED",
            "I_FIELD_BOOST", "V_DC", "SPEED_RATED_RPM", "BACK_IRON_LAMINATED", "R_DRUM_O",
            "L_STACK", "RAIL_AXIAL_CLEAR", "N_PHASES", "J_S_RATED", "J_S_PEAK"]
    out = {k: getattr(P, k) for k in keys}
    out["winding"] = P.WINDING_SEQ
    out["SIX_PHASE"], out["ROTOR_FIELD"] = SIX, FIELD
    out["materials"] = P.MATERIALS
    out["pm_mass_kg"] = P.pm_mass_kg()
    sub = ("designs", P.DESIGN_TAG) if os.environ.get("MOTOR_DESIGN") else ()
    rep = os.path.join(HERE, "..", "03_cad_renders", *sub, "export", "assembly_report.json")
    if os.path.exists(rep):
        with open(rep) as f:
            out["cad_mass"] = json.load(f)
    return out


def b_grid(s, nx, ny):
    """|B| sampled on a regular grid over the stack (for the field picture)."""
    ys = [P.L_STACK * (j + 0.5) / ny for j in range(ny)]
    xs = [s.L * (i + 0.5) / nx for i in range(nx)]
    return [[math.hypot(*femm.mo_getb(x, y)) for x in xs] for y in ys]


def main():
    t0 = time.time()
    P.check()
    mach = Machine()
    p = P.POLE_PAIRS
    period = 360.0 / p                       # one electrical cycle, mech deg
    i_pk = P.I_RATED_RMS * math.sqrt(2)
    i_f = P.I_FIELD_RATED if FIELD else 0.0
    i_boost = P.I_FIELD_BOOST if FIELD else 0.0
    res = {"params": {"I_rated_rms": P.I_RATED_RMS, "I_field": i_f,
                      "N_turns_s": P.N_TURNS_S, "N_turns_f": P.N_TURNS_F}}
    M.open_femm()

    # ---- 1. no-load sweep ------------------------------------------------
    n_nl = 6 if QUICK else 12
    thetas = [period * k / n_nl for k in range(n_nl)]
    nl = [mach.run(th, (0, 0, 0), i_f) for th in thetas]
    sv = [space_vector(r["psi"]) for r in nl]
    psi_m = sum(abs(v) for v in sv) / len(sv)
    steps = [cmath.phase(sv[k + 1] / sv[k]) for k in range(len(sv) - 1)]
    sgn = 1.0 if sum(steps) > 0 else -1.0    # electrical direction for +theta
    delta0 = cmath.phase(sum(v * cmath.exp(-1j * sgn * p * math.radians(th))
                             for v, th in zip(sv, thetas)))

    def delta(theta_deg):                    # angle of the rotor flux vector
        return delta0 + sgn * p * math.radians(theta_deg)

    if SIX:                                  # set 2 sits at a fixed electrical offset from set 1
        SHIFT[0] = cmath.phase(sum(space_vector(r["psi"][3:]) / space_vector(r["psi"]) for r in nl))
        print(f"    6-phase: set 2 (U, V, W) at {math.degrees(SHIFT[0]):+.1f} deg el. from set 1")
    res["no_load"] = dict(theta_deg=thetas, psi_abc=[r["psi"] for r in nl],
                          set2_shift_deg=math.degrees(SHIFT[0]),
                          cogging_torque=[r["torque"] for r in nl],
                          psi_m=psi_m, direction=sgn, delta0_deg=math.degrees(delta0))
    print(f"[1] no-load: psi_m = {psi_m * 1e3:.2f} mWb, "
          f"flux-vector magnitude spread {100 * (max(map(abs, sv)) - min(map(abs, sv))) / psi_m:.1f} %")

    # ---- 2. current-angle sweep at a fixed rotor position -------------------
    th_fix = 0.3 * period
    n_g = 6 if QUICK else 12
    gammas = [2 * math.pi * k / n_g for k in range(n_g)]
    sw = mach.sweep_angle(th_fix, i_pk, [delta(th_fix) + g for g in gammas], i_f, cur=drive)
    res["angle_sweep"] = dict(gamma_deg=[math.degrees(g) for g in gammas],
                              torque=[r["torque"] for r in sw])
    g_best = gammas[max(range(n_g), key=lambda k: sw[k]["torque"])]
    print(f"[2] current-angle sweep: torque peak at gamma = {math.degrees(g_best):.0f} deg "
          f"(predicted {90 * sgn % 360:.0f}), T = {max(r['torque'] for r in sw):.2f} N*m, "
          f"min = {min(r['torque'] for r in sw):.2f} N*m")
    # d / q inductances from the gamma = 0 and gamma = +/-90 points
    psi_d0 = (space_vector(sw[0]["psi"]) * cmath.exp(-1j * delta(th_fix))).real
    kq = min(range(n_g), key=lambda k: abs(cmath.exp(1j * gammas[k]) - 1j * sgn))
    psi_q = (space_vector(sw[kq]["psi"]) * cmath.exp(-1j * delta(th_fix))).imag
    l_d = (psi_d0 - psi_m) / i_pk
    l_q = abs(psi_q) / i_pk

    # ---- 3. commutated rotation over one electrical cycle --------------------
    gamma_q = sgn * math.pi / 2              # current vector 90 deg ahead of rotor flux
    n_rot = 12 if QUICK else 24
    th_rot = [period * k / n_rot for k in range(n_rot)]
    rot, t_psi_k = [], []
    stator_loss = IL.StatorCollector(P, femm)
    for k, th in enumerate(th_rot):
        save = [f"axial_{TAG}_{n}.fem" for n in SLICE_NAMES] if k == 0 else None
        cur = drive(i_pk, delta(th) + gamma_q)
        r = mach.run(th, cur, i_f, want_b=(k == 0), save_as=save, probe=stator_loss.sample)
        rot.append(r)
        # torque from the on-load flux linkage:  T = 1.5 p Im(conj(psi) i)
        t_psi_k.append(torque_psi(p, r["psi"], cur))
    tq = [r["torque"] for r in rot]
    t_mean = sum(tq) / len(tq)
    ripple = (max(tq) - min(tq)) / t_mean
    t_lines = sum(r["torque_lines"] for r in rot) / len(rot)
    t_psi = sum(t_psi_k) / len(t_psi_k)
    checks = dict(wst=t_mean, gap_line_stress=t_lines, flux_linkage=t_psi,
                  dev_gap_line=t_lines / t_mean - 1, dev_flux_linkage=t_psi / t_mean - 1,
                  max_dev_gap_line_single_position=max(
                      abs(r["torque_lines"] / r["torque"] - 1) for r in rot),
                  gap_mesh_mm=M.GAP_MESH, gap_contours=list(M.GAP_CONTOURS))
    res["rotation"] = dict(theta_deg=th_rot, torque=tq,
                           torque_slices={n: [r["torque_slices"][k] for r in rot]
                                          for k, n in enumerate(SLICE_NAMES)},
                           torque_gap_line=[r["torque_lines"] for r in rot],
                           torque_flux_linkage=t_psi_k,
                           mean=t_mean, min=min(tq), max=max(tq), ripple_pk_pk=ripple,
                           torque_method_check=checks)
    res["b_rated"] = dict(zip(SLICE_NAMES, rot[0]["b"]))
    print(f"[3] commutated rotation: T mean {t_mean:.2f}, min {min(tq):.2f}, max {max(tq):.2f} N*m "
          f"(ripple {100 * ripple:.1f} % pk-pk)")
    print(f"    torque methods (mean over the cycle): weighted stress tensor {t_mean:.2f}, "
          f"gap-line stress tensor {t_lines:.2f} ({100 * checks['dev_gap_line']:+.1f} %), "
          f"flux linkage {t_psi:.2f} ({100 * checks['dev_flux_linkage']:+.1f} %)")

    # field picture of the rated-load solution (rotor at theta = 0)
    grids = []
    for k, s in enumerate(mach.slices):
        s.build_and_solve(0.0, drive(i_pk, delta(0.0) + gamma_q), i_f, True, mach.work[k])
        grids.append(b_grid(s, 180 if QUICK else 380, 60 if QUICK else 140))

    # ---- 4. excitation variants (same rotor position, q-axis current) ---------
    th0 = th_rot[1]
    cur = drive(i_pk, delta(th0) + gamma_q)
    variants = {}
    cases = ([("magnets only", True, 0.0),
              ("magnets + rated field", True, P.I_FIELD_RATED),
              ("magnets + boost field", True, P.I_FIELD_BOOST),
              ("boost field only (no magnets)", False, P.I_FIELD_BOOST)] if FIELD else
             [("magnets only", True, 0.0), ("no magnets (rotor saliency only)", False, 0.0)])
    for label, pm_on, field in cases:
        variants[label] = mach.run(th0, cur, field, pm_on)["torque"]
    res["excitation_variants"] = variants
    print("[4] excitation: " + ", ".join(f"{k} {v:.2f}" for k, v in variants.items()) + " N*m")

    # ---- 5. peak case ----------------------------------------------------------
    # flux densities are taken as the worst over several rotor positions
    i_pk2 = P.I_PEAK_RMS * math.sqrt(2)
    th_pk = [th0] if QUICK else [th0, th_rot[len(th_rot) // 6], th_rot[len(th_rot) // 3]]
    pks = [mach.run(th, drive(i_pk2, delta(th) + gamma_q), i_boost, want_b=True)
           for th in th_pk]
    pk = dict(torque=sum(r["torque"] for r in pks) / len(pks))
    worst = {n: {key: (min if key == "pm_min_B_along_M" else max)(r["b"][k][key] for r in pks)
                 for key in pks[0]["b"][k]} for k, n in enumerate(SLICE_NAMES)}
    res["peak"] = dict(torque=pk["torque"], I_rms=P.I_PEAK_RMS, I_field=i_boost,
                       rotor_positions_deg=th_pk, b=worst)
    print(f"[5] peak: {pk['torque']:.1f} N*m at {P.I_PEAK_RMS:.0f} A rms + {i_boost:.0f} A field "
          f"(B checked at {len(th_pk)} rotor position(s))")

    # ---- 6. rotor-frame sweep for rotor iron / magnet losses ----------------------
    # The rotor sees the stator slots and the asynchronous winding harmonics; its
    # field repeats every 180 deg mechanical (machine symmetry), fundamental
    # 2 x rev/s in the rotor frame.
    n_rs = 36 if QUICK else 48
    only = [len(mach.slices) // 2] if QUICK else None
    rotor_loss = IL.RotorCollector(P, femm)
    for k in range(n_rs):
        th = 180.0 * k / n_rs
        mach.run(th, drive(i_pk, delta(th) + gamma_q), i_f, probe=rotor_loss.sample, only=only)
    print(f"[6] rotor-frame sweep: {n_rs} positions over 180 deg"
          + (" (mid slice only, scaled)" if QUICK else ""))

    M.close_femm()
    mach.cleanup()

    # ---- losses at rated speed -----------------------------------------------------
    f_e = p * P.SPEED_RATED_RPM / 60.0                  # stator-frame fundamental
    f_r = 2 * P.SPEED_RATED_RPM / 60.0                  # rotor-frame fundamental
    ls = stator_loss.loss(f_e, P.DENSITY["steel"])
    lr = rotor_loss.loss(f_r, P.DENSITY["steel"], solid_back_iron=not P.BACK_IRON_LAMINATED,
                         back_iron_sigma=P.BACK_IRON_SIGMA, back_iron_mu_r=P.BACK_IRON_MU_R_AC,
                         pm_segments=P.PM_SEGMENTS)
    if QUICK:
        lr = {key: v * len(mach.slices) for key, v in lr.items()}
    res["iron_loss"] = dict(
        speed_rpm=P.SPEED_RATED_RPM, f_stator_Hz=f_e, f_rotor_frame_Hz=f_r,
        material_fit=IL.coef(), stator_teeth_W=ls, rotor_W=lr,
        back_iron_material="laminated (tape-wound M-19)" if P.BACK_IRON_LAMINATED
        else "solid 1018 steel", pm_segments=P.PM_SEGMENTS)
    p_iron = ls["total"] + lr["total"]
    print(f"[7] losses at {P.SPEED_RATED_RPM:.0f} rpm: stator teeth {ls['total']:.1f} W "
          f"(hyst {ls['hysteresis']:.1f} + eddy/excess {ls['eddy_excess']:.1f}), rotor poles "
          f"{lr['pole']:.1f} W, back iron {lr['back_iron']:.1f} W "
          f"[laminated would be {lr['back_iron_laminated']:.1f} W, solid {lr['back_iron_solid']:.1f} W], "
          f"magnet eddy {lr['magnets']:.1f} W ({P.PM_SEGMENTS} segment(s)/pole)")

    # ---- electrical summary ------------------------------------------------------
    w_m = P.SPEED_RATED_RPM * 2 * math.pi / 60
    w_e = p * w_m
    r_ph = P.stator_phase_resistance()
    e_pk = w_e * psi_m
    v_d = -w_e * l_q * i_pk
    v_q = e_pk + r_ph * i_pk
    v_pk = math.hypot(v_d, v_q)
    p_out = t_mean * w_m
    p_cu = P.N_PHASES * P.I_RATED_RMS ** 2 * r_ph
    p_f = i_f ** 2 * P.field_resistance() if FIELD else 0.0
    res["electrical"] = dict(
        psi_m_Wb=psi_m, kt_Nm_per_Arms=t_mean / P.I_RATED_RMS,
        ke_Vpk_per_krpm=p * psi_m * 2 * math.pi / 60 * 1000,
        L_d_H=l_d, L_q_H=l_q, R_phase_ohm=r_ph,
        speed_rpm=P.SPEED_RATED_RPM, f_elec_Hz=w_e / (2 * math.pi),
        back_emf_pk_V=e_pk, phase_voltage_pk_V=v_pk,
        phase_voltage_limit_pk_V=P.V_DC / math.sqrt(3),
        P_out_W=p_out, P_cu_stator_W=p_cu, P_field_W=p_f, P_iron_and_magnet_W=p_iron,
        efficiency_copper_only=p_out / (p_out + p_cu + p_f),
        efficiency_total=p_out / (p_out + p_cu + p_f + p_iron))
    b_all = {k: max(res["b_rated"][n][k] for n in SLICE_NAMES)
             for k in ("stator_tooth", "rotor_pole", "back_iron", "gap1_peak_By")}
    b_pk = {k: max(res["peak"]["b"][n][k] for n in SLICE_NAMES) for k in b_all}
    pm_min = min(res["peak"]["b"][n]["pm_min_B_along_M"] for n in SLICE_NAMES)
    res["verdict"] = dict(
        positive_torque_all_positions=min(tq) > 0,
        b_max_rated_T=b_all, b_max_peak_T=b_pk, pm_min_B_peak_case_T=pm_min,
        solves=mach.n_solves, seconds=round(time.time() - t0, 1))
    res["verdict"]["iron_below_limit_peak"] = max(
        b_pk["stator_tooth"], b_pk["rotor_pole"], b_pk["back_iron"]) < P.B_IRON_LIMIT
    res["design"] = design_summary()
    with open(os.path.join(HERE, f"results_{TAG}.json"), "w") as f:
        json.dump(res, f, indent=1)

    e = res["electrical"]
    print(f"\n==== {TAG} result ({'quick' if QUICK else 'full'} run) ====")
    print(f"  torque, rated      : {t_mean:.2f} N*m mean, always positive: {min(tq) > 0} "
          f"(min {min(tq):.2f}), ripple {100 * ripple:.1f} % pk-pk")
    print(f"  torque, peak       : {pk['torque']:.1f} N*m")
    print(f"  kt / ke            : {e['kt_Nm_per_Arms']:.3f} N*m/Arms, {e['ke_Vpk_per_krpm']:.2f} Vpk/krpm (phase)")
    print(f"  Ld / Lq            : {l_d * 1e6:.0f} / {l_q * 1e6:.0f} uH,  R_phase {r_ph * 1e3:.1f} mohm")
    print(f"  at {P.SPEED_RATED_RPM:.0f} rpm        : EMF {e_pk:.1f} Vpk, terminal {v_pk:.1f} Vpk "
          f"(limit {P.V_DC / math.sqrt(3):.1f} at {P.V_DC:.0f} V bus), {p_out:.0f} W out")
    print(f"  losses             : stator Cu {p_cu:.0f} W + field Cu {p_f:.0f} W + iron/magnet "
          f"{p_iron:.0f} W -> efficiency {100 * e['efficiency_total']:.1f} % "
          f"(copper only {100 * e['efficiency_copper_only']:.1f} %; bearings, windage, "
          f"inverter and IPT converter not included)")
    print("  peak |B| rated     : " + ", ".join(f"{k} {v:.2f} T" for k, v in b_all.items()))
    print("  peak |B| peak case : " + ", ".join(f"{k} {v:.2f} T" for k, v in b_pk.items())
          + f"  (iron limit {P.B_IRON_LIMIT} T: "
          + ("OK" if res["verdict"]["iron_below_limit_peak"] else "EXCEEDED") + ")")
    print(f"  magnet working pt  : lowest B along magnetisation {pm_min:.2f} T in the peak case")
    print(f"  {mach.n_solves} FEMM solves in {time.time() - t0:.0f} s")

    plots(res, grids, mach)


def plots(res, grids, mach):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                         "axes.titlesize": 11, "axes.titleweight": "bold",
                         "axes.titlelocation": "left", "legend.frameon": False})
    p = P.POLE_PAIRS
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))

    r = res["rotation"]
    el = [t * p for t in r["theta_deg"]]
    curves = [("total", r["torque"])] + [(f"{n} slice", r["torque_slices"][n])
                                         for n in reversed(SLICE_NAMES)]
    for (name, y), c in zip(curves, SERIES):
        ax[0].plot(el, y, color=c, lw=2, marker="o", ms=3.5, label=name)
        ax[0].annotate(name, (el[-1], y[-1]), xytext=(6, 0),
                       textcoords="offset points", va="center", color=INK, fontsize=9)
    ax[0].set_ylim(0, max(r["torque"]) * 1.2)
    ax[0].set_xlim(0, 360 * 1.22)
    ax[0].set_xticks(range(0, 361, 60))
    ax[0].set_title(f"Torque through one electrical cycle, rated current\n"
                    f"mean {r['mean']:.1f} N·m, ripple {100 * r['ripple_pk_pk']:.1f} % pk-pk")
    ax[0].set_xlabel("rotor position (electrical degrees)")
    ax[0].set_ylabel("torque (N·m)")
    ax[0].legend(loc="lower left", ncols=len(curves))

    s = res["angle_sweep"]
    g = s["gamma_deg"] + [360.0]
    ax[1].plot(g, s["torque"] + s["torque"][:1], color=SERIES[0], lw=2, marker="o", ms=3.5)
    ax[1].axhline(0, color=INK2, lw=0.8)
    ax[1].set_xticks(range(0, 361, 60))
    ax[1].set_title("Torque vs. current angle, rotor held still\n"
                    "(angle of current vector ahead of rotor flux)")
    ax[1].set_xlabel("current angle γ (electrical degrees)")
    ax[1].set_ylabel("torque (N·m)")

    n = res["no_load"]
    eln = [t * p for t in n["theta_deg"]] + [360.0]
    for k, ph in enumerate("ABC"):
        y = [v[k] * 1e3 for v in n["psi_abc"]]
        ax[2].plot(eln, y + y[:1], color=SERIES[k], lw=2, marker="o", ms=3.5, label=f"phase {ph}")
    ax[2].axhline(0, color=INK2, lw=0.8)
    ax[2].set_xticks(range(0, 361, 60))
    ax[2].set_title(f"No-load phase flux linkage\nψ = {n['psi_m'] * 1e3:.1f} mWb peak")
    ax[2].set_xlabel("rotor position (electrical degrees)")
    ax[2].set_ylabel("flux linkage (mWb)")
    top = 1.45 * n["psi_m"] * 1e3
    ax[2].set_ylim(-1.15 * n["psi_m"] * 1e3, top)
    ax[2].legend(loc="upper right", ncols=3)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, f"torque_{TAG}.png"), dpi=140)

    n_s = len(grids)
    l_max = max(s.L for s in mach.slices)
    fig, ax = plt.subplots(n_s, 1, figsize=(14, 2.0 + 2.9 * n_s), squeeze=False)
    ax = ax[:, 0]
    for k, (a, grid) in enumerate(zip(ax, grids)):
        s = mach.slices[k]
        im = a.imshow(grid, origin="lower", extent=[0, s.L, 0, P.L_STACK], cmap="Blues",
                      vmin=0, vmax=2.0, aspect="equal", interpolation="bilinear")
        a.set_xlim(0, l_max * 1.09)            # same scale in every row
        a.grid(False)
        a.set_title(f"|B| at rated load, {SLICE_NAMES[k]} slice "
                    f"(unrolled at r = {s.r:.0f} mm)")
        a.set_ylabel("axial z (mm)")
        for name, kind, z0, z1 in P.stack():
            if kind in ("stator", "rotor", "back_iron"):
                a.text(s.L + l_max * 0.006, 0.5 * (z0 + z1), name.replace("_", " "),
                       va="center", fontsize=8, color=INK)
    ax[-1].set_xlabel("circumferential position (mm)")
    fig.tight_layout(rect=(0, 0, 0.93, 1))
    cax = fig.add_axes((0.94, 0.25, 0.012, 0.5))
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("|B| (T)")
    fig.savefig(os.path.join(HERE, f"bfield_{TAG}.png"), dpi=130)


if __name__ == "__main__":
    main()
