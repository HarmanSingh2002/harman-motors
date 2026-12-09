"""
S-series (s1 / s2 / s3): fast targeted FEMM checks (no full axial_v1_check, which takes
48 min for a 3+2 stack).  Reuses axial_v1_check.Machine (quasi-3D: 3 radial slices).

  sweep <tag>   ROTOR_PM_T 0.5 .. 1.0 mm (6 points), MID slice only:
                rated torque (q-axis current, 3 rotor positions), peak (2x current,
                2 positions): stator tooth-face B and the lowest B along M in the end and
                face magnets -> demagnetisation margin at 120 C (N42SH).
  final <tag>   chosen ROTOR_PM_T, ALL slices: no-load psi, rated torque, peak B / demag,
                stator iron loss (12 positions, mid slice, scaled) and rotor iron + magnet
                eddy loss (36 rotor-frame positions, mid slice, scaled) for 4 and 8
                magnet segments; electrical constants for the winding specs.

Every run stops after 25 min (keeps the points done so far) -- overnight rule.
Demagnetisation (typical N42SH datasheet values, assumption): Br 1.30 T, mu_r 1.05,
Hcj 1592 kA/m at 20 C, beta -0.55 %/K -> 716 kA/m at 120 C; knee Hk = 0.9 Hcj = 645 kA/m.
H along M = (B_along_M - Br) / (mu0 mu_r) from the 20 C solution; margin = Hk / |H|.

Run:  MOTOR_DESIGN=<tag> python 02_femm/s_series.py sweep|final <tag> [pm_t]
Writes 02_femm/s_series.json (entries per tag / stage)
"""
import cmath
import json
import math
import os
import sys
import time

TAG = sys.argv[2]
os.environ["MOTOR_DESIGN"] = TAG
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import axial_v1_check as AV  # noqa: E402

M, P, IL = AV.M, AV.P, AV.IL
OUT = os.path.join(HERE, "s_series.json")
CAP_S = 25 * 60
MU0 = 4e-7 * math.pi
GRADES = {"N42SH": (1.30, 1592e3), "N42UH": (1.29, 1990e3), "N40EH": (1.25, 2388e3), "N35AH": (1.19, 2786e3)}
BR, HCJ20 = GRADES.get(P.PM_GRADE, GRADES["N42SH"])
MU_R = 1.05
HK_120 = 0.9 * HCJ20 * (1 - 0.0055 * 100)           # N42SH 645, N40EH 967 kA/m
T0 = time.time()


def pm_min(s, theta_used):
    """Lowest B along M in end magnets and in rotor-face magnets separately (same sampling
    as femm_model.b_report)."""
    x_rot = s.x_of_angle(theta_used)
    w = P.PM_ARC_RATIO * s.tau_p
    out = {"end": 9.0, "face": 9.0}
    for name, y0, y1 in P.layers("pm"):
        key = "face" if name.startswith("pm_r") else "end"
        for j in range(P.N_POLES):
            xc = x_rot + (j + 0.5) * s.tau_p
            pol = 1.0 if j % 2 == 0 else -1.0
            for f in [(i + 0.5) / 15 - 0.5 for i in range(15)]:
                for fy in (0.2, 0.5, 0.8):
                    by = s._getb(xc + f * w * 0.97, y0 + fy * (y1 - y0))[1]
                    out[key] = min(out[key], pol * by)
    return out


def demag(b_min):
    h = (b_min - BR) / (MU0 * MU_R)
    return dict(B_min_T=b_min, H_kA_m=h / 1e3, margin_120C=HK_120 / max(-h, 1.0))


class Probe:
    def __init__(self, pm_t, only):
        P.ROTOR_PM_T = pm_t
        P.rederive()
        self.mach = AV.Machine()
        self.only = only
        self.p = P.POLE_PAIRS
        self.period = 360.0 / self.p

    def run(self, th, cur, **kw):
        return self.mach.run(th, cur, 0.0, only=self.only, **kw)

    def no_load(self, n=6):
        th = [self.period * k / n for k in range(n)]
        nl = [self.run(t, AV.drive(0.0, 0.0)) for t in th]
        sv = [AV.space_vector(r["psi"]) for r in nl]
        self.psi_m = sum(abs(v) for v in sv) / len(sv)
        steps = [cmath.phase(sv[k + 1] / sv[k]) for k in range(len(sv) - 1)]
        self.sgn = 1.0 if sum(steps) > 0 else -1.0
        self.delta0 = cmath.phase(sum(v * cmath.exp(-1j * self.sgn * self.p * math.radians(t))
                                      for v, t in zip(sv, th)))
        AV.SHIFT[0] = cmath.phase(sum(AV.space_vector(r["psi"][3:]) / AV.space_vector(r["psi"]) for r in nl))
        return dict(psi_m=self.psi_m, cogging=[r["torque"] for r in nl])

    def delta(self, th):
        return self.delta0 + self.sgn * self.p * math.radians(th)

    def cur(self, i_rms, th):
        return AV.drive(math.sqrt(2) * i_rms, self.delta(th) + self.sgn * math.pi / 2)

    def rated(self, n=3, collector=None, n_pos=None):
        ths = [3.0 * k / n for k in range(n)]                       # one cogging period (3 deg)
        rs = [self.run(t, self.cur(P.I_RATED_RMS, t)) for t in ths]
        return sum(r["torque"] for r in rs) / n

    def peak(self):
        out = dict(tooth_face=0.0, end=9.0, face=9.0, torque=0.0)
        ths = [0.6, 0.3 * self.period]
        for t in ths:
            def probe(k, s, used):
                b = s.b_report(used)
                out["tooth_face"] = max(out["tooth_face"], b["stator_tooth_face"])
                pm = pm_min(s, used)
                out["end"] = min(out["end"], pm["end"])
                out["face"] = min(out["face"], pm["face"])
            r = self.run(t, self.cur(P.I_PEAK_RMS, t), probe=probe)
            out["torque"] += r["torque"] / len(ths)
        out["demag_end"] = demag(out["end"])
        out["demag_face"] = demag(out["face"]) if out["face"] < 9 else None
        return out


def slice_scale():
    """total / mid torque ratio of the quasi-3D model (from the a2s full check)."""
    r = json.load(open(os.path.join(HERE, "results_a2s.json")))["rotation"]
    sl = r["torque_slices"]
    return sum(sum(v) for v in sl.values()) / sum(sl["mid"])


def save(key, data):
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    out.setdefault(TAG, {})[key] = data
    json.dump(out, open(OUT, "w"), indent=1, default=float)


def grade_for(margin_n42sh):
    """Hcj (20 C) needed for margin >= 1.1 at 120 C, given the N42SH margin; and a grade."""
    h = HK_120 / margin_n42sh                                      # |H| at the worst point [A/m]
    hcj20 = 1.1 * h / (0.9 * (1 - 0.0055 * 100))
    grade = ("N42SH" if hcj20 <= 1592e3 else "N42UH (Hcj >= 1990 kA/m)" if hcj20 <= 1990e3
             else "N40EH (Br ~1.25 T, Hcj >= 2388 kA/m)" if hcj20 <= 2388e3 else "N35AH (Hcj >= 2786 kA/m)")
    return dict(Hcj20_required_kA_m=hcj20 / 1e3, grade=grade)


def choose(rows):
    ok = [r for r in rows if r["tooth_face_peak_T"] <= 1.65]
    if not ok:
        return None
    best = max(r["T_rated_est"] for r in ok)
    c = dict(min((r for r in ok if r["T_rated_est"] >= 0.99 * best), key=lambda r: r["ROTOR_PM_T"]))
    m = min(c["demag_end"]["margin_120C"], (c["demag_face"] or {"margin_120C": 9})["margin_120C"])
    c["magnet_grade"] = grade_for(m) if m < 1.1 else dict(grade="N42SH")
    return c


def sweep():
    mid = [len(P.femm_slices()) // 2]
    k = slice_scale()
    rows = []
    M.open_femm()
    for pm_t in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        if time.time() - T0 > CAP_S:
            print(f"25-min cap reached: stopping the sweep after {len(rows)} points", flush=True)
            break
        pr = Probe(pm_t, mid)
        pr.no_load()
        t = pr.rated() * k
        pk = pr.peak()
        row = dict(ROTOR_PM_T=pm_t, T_rated_est=t, T_peak_est=pk["torque"] * k, psi_m_mid=pr.psi_m,
                   tooth_face_peak_T=pk["tooth_face"], demag_end=pk["demag_end"], demag_face=pk["demag_face"],
                   pm_mass_kg=P.pm_mass_kg(), seconds=time.time() - T0)
        rows.append(row)
        print(f"{TAG} PM_T {pm_t:.1f}: T ~{t:.2f} N*m (peak ~{row['T_peak_est']:.1f}), tooth face {pk['tooth_face']:.2f} T, "
              f"demag margin 120C end {pk['demag_end']['margin_120C']:.2f} / face "
              f"{pk['demag_face']['margin_120C'] if pk['demag_face'] else float('nan'):.2f}, PM {row['pm_mass_kg']:.3f} kg "
              f"({row['seconds']:.0f} s)", flush=True)
        pr.mach.cleanup()
    M.close_femm()
    choice = choose(rows)
    save("sweep", dict(rows=rows, choice=choice, rule="tooth face <= 1.65 T at peak; smallest PM_T within 1 % of "
                       "the best rated torque; magnet grade then sized for demag margin >= 1.1 at 120 C, 2x current",
                       slice_scale=k))
    print("choice:", choice and choice["ROTOR_PM_T"], flush=True)


def final(pm_t):
    M.open_femm()
    pr = Probe(pm_t, None)
    nl = pr.no_load()
    t = pr.rated()
    pk = pr.peak()
    print(f"{TAG} final PM_T {pm_t}: psi_m {pr.psi_m * 1e3:.2f} mWb, T rated {t:.2f}, peak {pk['torque']:.1f} N*m, "
          f"tooth face {pk['tooth_face']:.2f} T ({time.time() - T0:.0f} s)", flush=True)
    mid = [len(P.femm_slices()) // 2]
    pr.only = mid
    n_sl = len(P.femm_slices())
    st = IL.StatorCollector(P, AV.femm)
    for k in range(12):
        if time.time() - T0 > CAP_S:
            break
        th = pr.period * k / 12
        pr.run(th, pr.cur(P.I_RATED_RMS, th), probe=st.sample)
    rt = IL.RotorCollector(P, AV.femm)
    n_r = 0
    for k in range(36):
        if time.time() - T0 > CAP_S:
            print("25-min cap reached in the rotor-frame sweep", flush=True)
            break
        th = 180.0 * k / 36
        pr.run(th, pr.cur(P.I_RATED_RMS, th), probe=rt.sample)
        n_r += 1
    M.close_femm()
    pr.mach.cleanup()
    f_e, f_r = pr.p * P.SPEED_RATED_RPM / 60.0, 2 * P.SPEED_RATED_RPM / 60.0
    ls = {kk: v * n_sl for kk, v in st.loss(f_e, P.DENSITY["steel"]).items()}
    lr = {}
    for seg in (4, 8):
        l = rt.loss(f_r, P.DENSITY["steel"], solid_back_iron=not P.BACK_IRON_LAMINATED,
                    back_iron_sigma=P.BACK_IRON_SIGMA, back_iron_mu_r=P.BACK_IRON_MU_R_AC, pm_segments=seg)
        lr[seg] = {kk: v * n_sl for kk, v in l.items()}
    w = P.SPEED_RATED_RPM * 2 * math.pi / 60
    r_ph = P.stator_phase_resistance()
    p_cu = P.N_PHASES * r_ph * P.I_RATED_RMS ** 2
    seg = P.PM_SEGMENTS
    p_fe = ls["total"] + lr[seg]["pole"] + lr[seg]["back_iron"] + lr[seg]["magnets"]
    p_out = t * w
    res = dict(
        params=dict(I_rated_rms=P.I_RATED_RMS, I_field=0.0, N_turns_s=P.N_TURNS_S, ROTOR_PM_T=pm_t),
        no_load=dict(psi_m=pr.psi_m, cogging_torque=nl["cogging"], set2_shift_deg=math.degrees(AV.SHIFT[0]),
                     direction=pr.sgn, delta0_deg=math.degrees(pr.delta0)),
        rotation=dict(mean=t), peak=dict(torque=pk["torque"], I_rms=P.I_PEAK_RMS),
        b_peak=dict(stator_tooth_face=pk["tooth_face"]), demag=dict(end=pk["demag_end"], face=pk["demag_face"],
                                                                    grade=P.PM_GRADE, Br=BR, Hcj20_kA_m=HCJ20 / 1e3),
        iron_loss=dict(speed_rpm=P.SPEED_RATED_RPM, stator_teeth_W=ls,
                       rotor_W=dict(pole=lr[seg]["pole"], back_iron=lr[seg]["back_iron"], magnets=lr[seg]["magnets"],
                                    total=lr[seg]["pole"] + lr[seg]["back_iron"] + lr[seg]["magnets"]),
                       magnets_4_vs_8_segments_W={4: lr[4]["magnets"], 8: lr[8]["magnets"]},
                       rotor_frame_positions=n_r, note="mid slice scaled x slices"),
        electrical=dict(psi_m_Wb=pr.psi_m, kt_Nm_per_Arms=t / P.I_RATED_RMS, R_phase_ohm=r_ph,
                        speed_rpm=P.SPEED_RATED_RPM, back_emf_pk_V=w * pr.p * pr.psi_m, P_out_W=p_out,
                        P_cu_stator_W=p_cu, P_field_W=0.0, P_iron_and_magnet_W=p_fe,
                        efficiency_total=p_out / (p_out + p_cu + p_fe),
                        L_q_H_est=None),
        design=dict(N_STATOR_DISCS=P.N_STATOR_DISCS, N_TURNS_S=P.N_TURNS_S, PARALLEL_PATHS=P.PARALLEL_PATHS,
                    COILS_PER_PHASE=P.COILS_PER_PHASE, L_STACK=P.L_STACK, pm_mass_kg=P.pm_mass_kg(),
                    I_RATED_RMS=P.I_RATED_RMS, I_PEAK_RMS=P.I_PEAK_RMS),
        seconds=time.time() - T0)
    save("final", res)
    json.dump(res, open(os.path.join(HERE, f"results_{TAG}.json"), "w"), indent=1, default=float)
    print(f"{TAG}: Cu {p_cu:.0f} W, stator iron {ls['total']:.1f} W, rotor {res['iron_loss']['rotor_W']['total']:.1f} W "
          f"(magnets 4 seg {lr[4]['magnets']:.1f} / 8 seg {lr[8]['magnets']:.1f} W), eff {100 * res['electrical']['efficiency_total']:.2f} % "
          f"({res['seconds']:.0f} s)", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "sweep":
        sweep()
    else:
        final(float(sys.argv[3]))
