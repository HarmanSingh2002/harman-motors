"""
R4: improved magnet-free reluctance motors, fast 2D planar FEMM comparison inside the
same Ø210 x 100 mm envelope as 3R / 3E (radial machines, 0.30 mm air gap, M-19).

  srm    R4-SRM   radial 12/8 switched reluctance, concentrated pole coils, 4 coils per
                  phase (N-S-N-S), asymmetric half-bridges at 540 V DC (3~ 400 V).
                  psi(theta, i) map (9 positions aligned..unaligned x 16 currents) ->
                  02_femm/trf_drive.py drive simulation (angles optimised, overlap allowed).
  synrm  R4-SynRM radial 4-pole, 36-slot double-layer 7/9 distributed winding, 3 U-shaped
                  flux barriers per pole (annular-sector bottom + radial legs, 0.5 mm ribs),
                  sine FOC on the A2-S-type inverter: MTPA angle, Ld / Lq, torque ripple
                  over one slot pitch, copper + iron loss.

Both at J = 5 A/mm^2 rms (as the whole family), 1500 rpm rated.  Geometry is drawn
from polar sectors (the 02_femm/radial_model.py builder): SRM poles are radial
sectors, SynRM barriers are stepped U shapes -- a fast screen, not a final lamination.

Run:  python 02_femm/r4_femm.py srm|synrm|both     -> 02_femm/r4_results.json, r4_maps/
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import femm  # noqa: E402
import iron_loss as IL  # noqa: E402

OUT = os.path.join(HERE, "r4_results.json")
MAPS = os.path.join(HERE, "r4_maps")
ROTOR, STATOR = 1, 2
ANG_TOL, MIN_ARC = 1e-6, 0.02
MAT_AIR, MAT_CORE, MAT_COIL = "Air", "M-19 14 mil", "Copper"
OD_MAX, ENVELOPE_L = 210.0, 100.0
GAP = 0.30
J_RMS = 5.0e6
FILL = 0.45
RHO_CU = 1.72e-8 * (1 + 0.0039 * (85 - 20))
DENS = dict(steel=7650.0, copper=8960.0)
STRUCT_K = 3.04e-5                     # kg per mm^2 of outer shell (params_hybrid.py calibration)
T0 = time.time()


def _norm(a):
    a = a % 360.0
    return 0.0 if abs(a - 360.0) < ANG_TOL else a


class TinyArc(Exception):
    pass


def fill(items, start=0.0):
    """Sort sectors (a0, a1, mat, mesh, group, circ, turns) and fill gaps with air."""
    items = sorted(items, key=lambda t: t[0])
    out, a = [], start
    for it in items:
        if it[0] > a + ANG_TOL:
            out.append((a, it[0], MAT_AIR, 1.0, 0, "<None>", 0))
        out.append(it)
        a = it[1]
    if start + 360.0 > a + ANG_TOL:
        out.append((a, start + 360.0, MAT_AIR, 1.0, 0, "<None>", 0))
    return out


def build(annuli, depth, circuits, r_out):
    """annuli: (r0, r1, items or None, mat, mesh, group).  circuits: {name: current}."""
    circles, sectors = {}, []

    def add(r, a):
        if r > 0:
            circles.setdefault(r, set()).add(round(_norm(a), 6))
    for (r0, r1, items, mat, mesh, group) in annuli:
        if items is None:
            add(r0, 0.0)
            add(r1, 0.0)
            sectors.append((r0, r1, None, None, (mat, mesh, group, "<None>", 0)))
            continue
        start = min(it[0] for it in items) if items else 0.0
        for (a0, a1, m, ms, g, circ, turns) in fill(items, start):
            for rr in (r0, r1):
                add(rr, a0)
                add(rr, a1)
            sectors.append((r0, r1, a0, a1, (m, ms, g, circ, turns)))
    for r, angs in circles.items():
        if len(angs) < 2:
            angs.add(round(_norm(min(angs) + 180.0), 6))
        sa = sorted(angs)
        gaps = [b - a for a, b in zip(sa, sa[1:])] + [sa[0] + 360.0 - sa[-1]]
        if min(gaps) < MIN_ARC:
            raise TinyArc()
    femm.newdocument(0)
    femm.mi_probdef(0, "millimeters", "planar", 1e-8, depth, 30)
    for m in (MAT_AIR, MAT_CORE, MAT_COIL):
        femm.mi_getmaterial(m)
    for name, cur in circuits.items():
        femm.mi_addcircprop(name, cur, 1)
    pt = lambda r, a: (r * math.cos(math.radians(a)), r * math.sin(math.radians(a)))
    for r, angs in circles.items():
        for a in angs:
            femm.mi_addnode(*pt(r, a))
    for r, angs in circles.items():
        sa = sorted(angs)
        for i, a in enumerate(sa):
            b = sa[(i + 1) % len(sa)]
            span = (b - a) % 360.0 or 360.0
            femm.mi_addarc(*pt(r, a), *pt(r, b), span, min(1.0, span / 2))
    done = set()
    for (r0, r1, a0, a1, _) in sectors:
        if a0 is None:
            continue
        for a in (a0, a1):
            key = (r0, r1, round(_norm(a), 6))
            if key not in done:
                done.add(key)
                femm.mi_addsegment(*pt(r0, a), *pt(r1, a))
    femm.mi_addboundprop("A0", 0, 0, 0, 0, 0, 0, 0, 0, 0)
    for a in sorted(circles[r_out]):
        femm.mi_selectarcsegment(*pt(r_out, a + 0.5))
    femm.mi_setarcsegmentprop(1.0, "A0", 0, 0)
    femm.mi_clearselected()
    for (r0, r1, a0, a1, (m, ms, g, circ, turns)) in sectors:
        rm = 0.5 * (r0 + r1) if r0 > 0 else 0.5 * r1
        am = 0.5 * (a0 + a1) if a0 is not None else 0.5
        x, y = pt(rm, am)
        femm.mi_addblocklabel(x, y)
        femm.mi_selectlabel(x, y)
        femm.mi_setblockprop(m, 0, ms, circ, 0, g, turns)
        femm.mi_clearselected()


def solve(make, theta, path, tries=8):
    th = theta
    for attempt in range(tries):
        try:
            make(th)
            femm.mi_saveas(path)
            femm.mi_analyze(1)
            femm.mi_loadsolution()
            return th
        except TinyArc:
            pass
        except Exception as e:                       # noqa: BLE001
            if attempt == tries - 1:
                raise
        th += 0.03
    raise RuntimeError("no meshable model")


def torque():
    femm.mo_groupselectblock(ROTOR)
    t = femm.mo_blockintegral(22)
    femm.mo_clearblock()
    return t


def bmag(r, a):
    bx, by = femm.mo_getb(r * math.cos(math.radians(a)), r * math.sin(math.radians(a)))
    return math.hypot(bx, by)


def shell_mass(r_o_mm, length_mm):
    return STRUCT_K * (2 * math.pi * r_o_mm ** 2 + 2 * math.pi * r_o_mm * length_mm)


# ============================================================== R4-SRM 12/8
class SRM:
    NS, NR = 12, 8
    R_SO = 100.0                        # stator OD 200 (housing wall to 210)
    R_RO = 57.0                         # rotor OD 114 (split ratio 0.57)
    R_SI = R_RO + GAP
    BETA_S, BETA_R = 15.0, 16.5         # pole arcs [deg] (beta_s <= beta_r, beta_s + beta_r < 45)
    YOKE_S = 11.0
    H_RP = 13.0                         # rotor pole height
    R_SHAFT = 20.0
    END_EXT = 16.0                      # concentrated coil overhang each side [mm]

    def __init__(self):
        self.L = ENVELOPE_L - 2 * self.END_EXT                # active length
        self.R_YI = self.R_SO - self.YOKE_S                   # stator pole roots
        self.R_RC = self.R_RO - self.H_RP                     # rotor core
        slot = 360.0 / self.NS - self.BETA_S                  # angular slot width
        self.a_coil = 0.5 * (math.pi * (self.R_YI ** 2 - self.R_SI ** 2) * (slot - 0.6) / 360.0)   # one coil side mm^2
        self.N = 40                                           # turns per pole coil (map basis)

    def i_rated(self):
        i_rms = J_RMS * self.a_coil * 1e-6 * FILL / self.N
        return i_rms * math.sqrt(3), i_rms                    # flat-top 1/3 conduction

    def annuli(self, theta, cur_a):
        ps = 360.0 / self.NS
        st_poles, st_coils = [], []
        for k in range(self.NS):
            c = k * ps
            st_poles.append((c - self.BETA_S / 2, c + self.BETA_S / 2, MAT_CORE, 1.0, STATOR, "<None>", 0))
            ph = "ABC"[k % 3]
            pol = 1 if (k // 3) % 2 == 0 else -1                # N, S, N, S around each phase
            sw = (ps - self.BETA_S - 0.6) / 2
            st_coils.append((c + self.BETA_S / 2, c + self.BETA_S / 2 + sw, MAT_COIL, 1.0, STATOR, ph, pol * self.N))
            st_coils.append((c - self.BETA_S / 2 - sw, c - self.BETA_S / 2, MAT_COIL, 1.0, STATOR, ph, -pol * self.N))
        rr = [(theta + j * 360.0 / self.NR - self.BETA_R / 2, theta + j * 360.0 / self.NR + self.BETA_R / 2,
               MAT_CORE, 0.6, ROTOR, "<None>", 0) for j in range(self.NR)]
        r_air = self.R_SO + 10.0
        return [(0.0, self.R_SHAFT, None, MAT_AIR, 3.0, ROTOR),
                (self.R_SHAFT, self.R_RC, None, MAT_CORE, 2.0, ROTOR),
                (self.R_RC, self.R_RO, rr, MAT_CORE, 1.0, ROTOR),
                (self.R_RO, self.R_RO + GAP / 2, None, MAT_AIR, 0.1, 0),
                (self.R_RO + GAP / 2, self.R_SI, None, MAT_AIR, 0.1, 0),
                (self.R_SI, self.R_YI, st_poles + st_coils, MAT_AIR, 1.5, STATOR),
                (self.R_YI, self.R_SO, None, MAT_CORE, 2.0, STATOR),
                (self.R_SO, r_air, None, MAT_AIR, 4.0, 0)], r_air

    def make(self, cur_a):
        def f(theta):
            ann, r_air = self.annuli(theta, cur_a)
            build(ann, self.L, {"A": cur_a, "B": 0.0, "C": 0.0}, r_air)
        return f

    def b_stator(self):
        return max(bmag(0.5 * (self.R_SI + self.R_YI), a) for a in (0.0, 90.0, 180.0, 270.0))

    def masses(self):
        L = self.L
        a_poles = self.NS * math.pi * (self.R_YI ** 2 - self.R_SI ** 2) * self.BETA_S / 360.0
        st = (a_poles + math.pi * (self.R_SO ** 2 - self.R_YI ** 2)) * L * 1e-9 * DENS["steel"]
        rot = (math.pi * (self.R_RC ** 2 - self.R_SHAFT ** 2)
               + self.NR * math.pi * (self.R_RO ** 2 - self.R_RC ** 2) * self.BETA_R / 360.0) * L * 1e-9 * DENS["steel"]
        w_pole = 2 * math.pi * self.R_SI * self.BETA_S / 360.0
        w_coil = (self.R_YI - self.R_SI) * 0.35
        mlt = 2 * (L + w_pole) + math.pi * w_coil
        cu = self.NS * 2 * self.a_coil * FILL * (mlt / L) * L * 1e-9 * DENS["copper"]
        shaft = math.pi * self.R_SHAFT ** 2 * (ENVELOPE_L + 40) * 1e-9 * 7900 * 0.6
        housing = shell_mass(self.R_SO + 5.0, ENVELOPE_L)
        return dict(stator_iron=st, rotor_iron=rot, copper=cu, shaft=shaft, housing=housing,
                    total=st + rot + cu + shaft + housing), mlt

    def resistance_phase(self):
        _, mlt = self.masses()
        a_wire = self.a_coil * FILL / self.N
        return 4 * RHO_CU * self.N * mlt * 1e-3 / (a_wire * 1e-6)          # 4 coils in series


def run_srm():
    m = SRM()
    ip, ir = m.i_rated()
    cur = [k / 8 * ip for k in range(1, 17)]                      # I/8 steps to 2 I_pk
    half = 360.0 / m.NR / 2
    ths = list(np.linspace(0.0, half, 9))
    psi = np.zeros((len(ths), len(cur)))
    bst = np.zeros_like(psi)
    path = os.path.join(HERE, "_r4_srm.fem")
    femm.openfemm(1)
    t_check = []
    for a, th in enumerate(ths):
        for b, i in enumerate(cur):
            used = solve(m.make(i), th, path)
            psi[a, b] = abs(femm.mo_getcircuitproperties("A")[2])
            bst[a, b] = m.b_stator()
        if a == 4:                                                 # stress torque at mid position, rated current
            solve(m.make(ip), th, path)
            t_check.append(torque())
        print(f"  srm map: position {a + 1}/{len(ths)} ({time.time() - T0:.0f} s)", flush=True)
    femm.closefemm()
    os.makedirs(MAPS, exist_ok=True)
    np.savez(os.path.join(MAPS, "srm.npz"), theta=np.radians(ths), i=np.array(cur), psi=psi, b_stator=bst)
    # ideal torque (dense co-energy) and stress-torque check
    W = lambda p: np.concatenate([[0], np.cumsum(0.5 * (np.r_[0, p][1:] + np.r_[0, p][:-1]) * np.diff(np.r_[0, cur]))])
    t_ideal = 3 * m.NR * (W(psi[0])[8] - W(psi[-1])[8]) / (2 * math.pi)
    # coenergy torque at the mid position from neighbours, for the stress check
    dth = math.radians(ths[5] - ths[3])
    t_co = -(W(psi[5])[8] - W(psi[3])[8]) / dth                   # torque pulling towards aligned
    mass, mlt = m.masses()
    return dict(model=m, ip=ip, ir=ir, t_ideal=t_ideal, t_stress_mid=t_check[0] if t_check else None,
                t_coenergy_mid=t_co, ratio=psi[0, 7] / psi[-1, 7], mass=mass, L=m.L, R=m.resistance_phase(),
                b_aligned_peak=float(bst[0, 7]))


def srm_drive(r):
    import types
    import trf_drive as DR
    m = r["model"]
    DR.T = types.SimpleNamespace(N_TURNS=m.N, NR=m.NR)
    path = os.path.join(MAPS, "srm.npz")
    geo = dict(m_ph=3, n_rings=3, mass_iron_st=r["mass"]["stator_iron"], mass_iron_rot=r["mass"]["rotor_iron"],
               rot_mat="m19")
    _phase = DR.phase_cycle
    DR.phase_cycle = lambda m_, rpm, a, b, c, R_, v_dc=540.0: _phase(m_, rpm, a, b, c, R_, v_dc=540.0)
    # turns for 540 V DC: largest N whose rated torque still holds at 3000 rpm
    best_n = None
    for n in (20, 30, 40, 50, 60, 70, 80, 100, 120, 150, 180):
        k = n / m.N
        mp = DR.Map(path, n)
        lo = DR.best(mp, 300, r["R"] * k * k, geo, i_rms_max=r["ir"] / k)
        hi = DR.best(mp, 3000, r["R"] * k * k, geo, i_rms_max=r["ir"] / k)
        if lo and hi and hi["T"] >= 0.97 * lo["T"]:
            best_n = n
    n = best_n or 20
    k = n / m.N
    mp = DR.Map(path, n)
    R = r["R"] * k * k
    rated = DR.best(mp, 1500, R, geo, i_rms_max=r["ir"] / k)
    # low-ripple setting: among candidates within the current limit, the lowest ripple with T >= 85 % rated
    cands = []
    for th_on in np.linspace(0.25, 0.55, 7):
        for dur in np.linspace(0.30, 0.60, 7):                    # stroke = 1/3 pitch -> overlap allowed
            for ir_ in np.linspace(0.2, 1.0, 9) * mp.i_max:
                e = DR.evaluate(mp, 1500, th_on, (th_on + dur) % 1.0, ir_, R, **geo)
                if e["i_rms"] <= r["ir"] / k * 1.0001 and e["T"] >= 0.85 * rated["T"]:
                    e.update(th_on=float(th_on), dur=float(dur))
                    cands.append(e)
    low_rip = min(cands, key=lambda c: c["ripple"]) if cands else None
    env = {rpm: (DR.best(mp, rpm, R, geo, i_rms_max=r["ir"] / k) or {}).get("T", 0.0) for rpm in (1500, 3000, 6000)}
    DR.phase_cycle = _phase
    keep = lambda b: None if b is None else {kk: b[kk] for kk in ("T", "eff", "eff_with_drive", "ripple", "i_rms",
                                                                  "P_cu", "P_fe", "P_conv", "energy_err")}
    return dict(turns_per_pole=n, I_rms_rated=r["ir"] / k, rated=keep(rated), low_ripple=keep(low_rip),
                torque_vs_speed=env)


# ============================================================== R4-SynRM 4p / 36s
class SynRM:
    P, QS = 4, 36
    R_SO = 100.0
    R_SI = 62.0                          # stator bore 124
    R_RO = R_SI - GAP
    YOKE = 14.0
    TOOTH_FRAC = 0.50                    # tooth / slot pitch
    R_SHAFT = 20.0
    RIB = 0.5
    END_EXT = 24.0                       # distributed 7/9 end winding overhang each side [mm]
    # barriers (from the shaft side): bottom radius band, half-span [deg] about the q axis, leg width [deg]
    BARRIERS = [((30.0, 34.0), 34.0, 4.0), ((40.0, 43.5), 24.0, 3.5), ((48.5, 51.5), 14.0, 3.0)]

    def __init__(self):
        self.L = ENVELOPE_L - 2 * self.END_EXT
        self.R_SB = self.R_SO - self.YOKE                       # slot bottom
        sp = 360.0 / self.QS
        self.a_slot = math.pi * (self.R_SB ** 2 - self.R_SI ** 2) * sp * (1 - self.TOOTH_FRAC) / 360.0
        self.N = 10                                              # turns per coil (basis), 1 path
        self.layout = self._layout()

    def _layout(self):
        """Double-layer 7/9 winding: (phase, sign) per slot for top and bottom layers."""
        belt = ["A", "-C", "B", "-A", "C", "-B"]
        top = []
        for s in range(self.QS):
            b = belt[(s // 3) % 6]
            top.append((b[-1], -1 if b.startswith("-") else 1))
        bot = [(top[(s - 2) % self.QS][0], top[(s - 2) % self.QS][1]) for s in range(self.QS)]
        return top, bot

    def i_rated(self):
        # one slot holds 2 coil sides (layers); each coil side N turns; phase = 12 coils in series
        i_rms = J_RMS * (self.a_slot / 2) * 1e-6 * FILL / self.N
        return i_rms

    def annuli(self, theta, i_abc):
        sp = 360.0 / self.QS
        tw = sp * self.TOOTH_FRAC
        top, bot = self.layout
        r_mid = 0.5 * (self.R_SI + self.R_SB)
        teeth = [(s * sp - tw / 2, s * sp + tw / 2, MAT_CORE, 1.0, STATOR, "<None>", 0) for s in range(self.QS)]

        def slots(layer):
            out = []
            for s in range(self.QS):
                ph, sg = layer[s]
                out.append((s * sp + tw / 2, (s + 1) * sp - tw / 2, MAT_COIL, 1.5, STATOR, ph, sg * self.N))
            return out
        # rotor: q axes at theta + 45 + k*90 (d axis along theta)
        bands = sorted({self.R_SHAFT, self.R_RO - self.RIB, self.R_RO}
                       | {r for (rb, _, _) in self.BARRIERS for r in rb})
        ann = [(0.0, self.R_SHAFT, None, MAT_AIR, 3.0, ROTOR)]
        for r0, r1 in zip(bands, bands[1:]):
            items = []
            for k in range(self.P):
                q = theta + 45.0 + k * 90.0
                for (rb, half, leg) in self.BARRIERS:
                    if abs(r0 - rb[0]) < 1e-9 and abs(r1 - rb[1]) < 1e-9:              # barrier bottom
                        items.append((q - half - leg, q + half + leg, MAT_AIR, 0.8, ROTOR, "<None>", 0))
                    elif r0 >= rb[1] - 1e-9 and r1 <= self.R_RO - self.RIB + 1e-9:     # legs
                        items.append((q - half - leg, q - half, MAT_AIR, 0.8, ROTOR, "<None>", 0))
                        items.append((q + half, q + half + leg, MAT_AIR, 0.8, ROTOR, "<None>", 0))
            if items:
                iron = []
                its = sorted(items, key=lambda t: t[0])
                a = its[0][0] - 360.0 + 360.0
                # fill the gaps with iron (instead of air)
                filled = []
                start = its[0][0]
                cur_a = start
                for it in its:
                    if it[0] > cur_a + ANG_TOL:
                        filled.append((cur_a, it[0], MAT_CORE, 1.2, ROTOR, "<None>", 0))
                    filled.append(it)
                    cur_a = it[1]
                if start + 360.0 > cur_a + ANG_TOL:
                    filled.append((cur_a, start + 360.0, MAT_CORE, 1.2, ROTOR, "<None>", 0))
                ann.append((r0, r1, filled, MAT_CORE, 1.2, ROTOR))
            else:
                ann.append((r0, r1, None, MAT_CORE, 0.5 if r0 >= self.R_RO - self.RIB - 1e-9 else 1.5, ROTOR))
        r_air = self.R_SO + 10.0
        ann += [(self.R_RO, self.R_RO + GAP / 2, None, MAT_AIR, 0.1, 0),
                (self.R_RO + GAP / 2, self.R_SI, None, MAT_AIR, 0.1, 0),
                (self.R_SI, r_mid, teeth + slots(top), MAT_AIR, 1.5, STATOR),
                (r_mid, self.R_SB, teeth + slots(bot), MAT_AIR, 1.5, STATOR),
                (self.R_SB, self.R_SO, None, MAT_CORE, 2.0, STATOR),
                (self.R_SO, r_air, None, MAT_AIR, 4.0, 0)]
        return ann, r_air

    def make(self, i_abc):
        def f(theta):
            ann, r_air = self.annuli(theta, i_abc)
            build(ann, self.L, dict(zip("ABC", i_abc)), r_air)
        return f

    def masses(self):
        L = self.L
        sp = 360.0 / self.QS
        teeth = self.QS * math.pi * (self.R_SB ** 2 - self.R_SI ** 2) * sp * self.TOOTH_FRAC / 360.0
        st = (teeth + math.pi * (self.R_SO ** 2 - self.R_SB ** 2)) * L * 1e-9 * DENS["steel"]
        bar = sum(self.P * (math.pi * (rb[1] ** 2 - rb[0] ** 2) * (2 * h + 2 * lg) / 360.0
                            + 2 * math.pi * ((self.R_RO - self.RIB) ** 2 - rb[1] ** 2) * lg / 360.0)
                  for (rb, h, lg) in self.BARRIERS)
        rot = (math.pi * (self.R_RO ** 2 - self.R_SHAFT ** 2) - bar) * L * 1e-9 * DENS["steel"]
        coil_pitch = 7 * sp
        end = math.pi * 0.5 * (self.R_SI + self.R_SB) * coil_pitch / 180.0 * 1.2      # end-turn length per side
        mlt = 2 * L + 2 * end
        cu = self.QS * self.a_slot * FILL * mlt * 1e-9 * DENS["copper"]
        shaft = math.pi * self.R_SHAFT ** 2 * (ENVELOPE_L + 40) * 1e-9 * 7900 * 0.6
        housing = shell_mass(self.R_SO + 5.0, ENVELOPE_L)
        return dict(stator_iron=st, rotor_iron=rot, copper=cu, shaft=shaft, housing=housing,
                    total=st + rot + cu + shaft + housing), mlt

    def resistance_phase(self):
        _, mlt = self.masses()
        a_wire = (self.a_slot / 2) * FILL / self.N
        return 12 * RHO_CU * self.N * mlt * 1e-3 / (a_wire * 1e-6)


def run_synrm():
    m = SynRM()
    ir = m.i_rated()
    ipk = math.sqrt(2) * ir
    path = os.path.join(HERE, "_r4_synrm.fem")
    femm.openfemm(1)

    def cur(gamma_deg, theta, amp=ipk):
        # d axis along theta (electrical: p/2 * theta); current angle gamma from d
        e = math.radians(2 * theta + gamma_deg)
        return [amp * math.cos(e - k * 2 * math.pi / 3) for k in range(3)]

    def psi_abc():
        return [femm.mo_getcircuitproperties(c)[2] for c in "ABC"]

    def clarke(v):
        a, b, c = v
        return (2 / 3) * (a + b * complex(-0.5, math.sqrt(3) / 2) + c * complex(-0.5, -math.sqrt(3) / 2))
    th0 = 2.5
    g_t, g_psi = {}, {}
    for g in range(0, 180, 15):
        solve(m.make(cur(g, th0)), th0, path)
        g_t[g] = torque()
        g_psi[g] = abs(clarke(psi_abc()))
    print(f"  synrm gamma sweep done ({time.time() - T0:.0f} s)", flush=True)
    sgn = 1.0 if max(g_t.values()) >= -min(g_t.values()) else -1.0
    g_best = max(g_t, key=lambda g: sgn * g_t[g])
    for g in (g_best - 7.5, g_best + 7.5):                         # refine
        solve(m.make(cur(g, th0)), th0, path)
        g_t[g] = torque()
        g_psi[g] = abs(clarke(psi_abc()))
    g_best = max(g_t, key=lambda g: sgn * g_t[g])
    g_d = max(g_psi, key=lambda g: g_psi[g])
    g_q = min(g_psi, key=lambda g: g_psi[g])
    ld, lq = g_psi[g_d] / ipk, g_psi[g_q] / ipk
    solve(m.make(cur(g_best, th0)), th0, path)
    pv, iv = clarke(psi_abc()), clarke(cur(g_best, th0))
    pf = abs(math.sin(math.atan2(iv.imag, iv.real) - math.atan2(pv.imag, pv.real)))
    psi_amp = abs(pv)
    # torque ripple over one slot pitch (10 deg mech), 10 positions, MTPA angle
    tq, bt, by = [], 0.0, 0.0
    for k in range(10):
        th = k * 1.0
        solve(m.make(cur(g_best, th)), th, path)
        tq.append(sgn * torque())
        if k == 0:
            bt = max(bmag(0.5 * (m.R_SI + m.R_SB), s * 10.0) for s in range(9))
            by = max(bmag(0.5 * (m.R_SB + m.R_SO), a) for a in range(0, 90, 5))
        print(f"  synrm ripple position {k + 1}/10 ({time.time() - T0:.0f} s)", flush=True)
    femm.closefemm()
    t_mean = float(np.mean(tq))
    ripple = (max(tq) - min(tq)) / t_mean
    mass, mlt = m.masses()
    R = m.resistance_phase()
    w = 1500 * 2 * math.pi / 60
    f_e = 1500 / 60 * m.P / 2
    p_cu = 3 * R * ir ** 2
    # iron: Bertotti at the tooth / yoke peak B (sinusoidal) x 1.3 for harmonics; rotor ~ 15 % of stator
    sp = 360.0 / m.QS
    m_teeth = m.QS * math.pi * (m.R_SB ** 2 - m.R_SI ** 2) * sp * m.TOOTH_FRAC / 360.0 * m.L * 1e-9 * DENS["steel"]
    m_yoke = mass["stator_iron"] - m_teeth
    p_fe = 1.3 * (IL.p_sinusoidal(f_e, bt) * m_teeth + IL.p_sinusoidal(f_e, by) * m_yoke)
    p_fe *= 1.15
    p_mech = 0.012 * w
    p_out = t_mean * w
    eff = p_out / (p_out + p_cu + p_fe + p_mech)
    # turns for 540 V DC (3~ 400 V): back-EMF amplitude w_e |psi| scales with N
    v_lim = 0.92 * 0.95 * 460.0 / math.sqrt(3)
    v_basis = 2 * math.pi * f_e * psi_amp + R * ipk
    n_400 = int(m.N * v_lim / v_basis)
    return dict(I_rms_rated=ir, turns_per_coil=m.N, turns_per_coil_400V=n_400, I_rms_400V=ir * m.N / n_400,
                gamma_mtpa_deg=g_best, gamma_d_deg=g_d, torque_vs_gamma=g_t, Ld_H=ld, Lq_H=lq,
                saliency=ld / max(lq, 1e-12), T_mean=t_mean, ripple=ripple, torque_positions=tq,
                b_tooth=bt, b_yoke=by, mass=mass, L_active=m.L, R_phase=R, P_cu=p_cu, P_fe=p_fe, P_mech=p_mech,
                P_out=p_out, eff=eff, power_factor=pf, Nm_per_kg=t_mean / mass["total"])


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "both"
    out = json.load(open(OUT)) if os.path.exists(OUT) else {}
    if which in ("srm", "both"):
        r = run_srm()
        d = srm_drive(r)
        m = r["model"]
        out["R4-SRM"] = dict(
            topology="radial 12/8 SRM, concentrated pole coils, asymmetric half-bridges, 540 V DC",
            geometry=dict(OD_stator=2 * m.R_SO, OD_rotor=2 * m.R_RO, gap=GAP, beta_s=m.BETA_S, beta_r=m.BETA_R,
                          L_active=m.L, end_overhang=m.END_EXT),
            ideal_T=r["t_ideal"], aligned_unaligned_ratio=r["ratio"], b_aligned_peak=r["b_aligned_peak"],
            torque_check=dict(stress_mid=r["t_stress_mid"], coenergy_mid=r["t_coenergy_mid"]),
            mass=r["mass"], drive=d,
            Nm_per_kg=(d["rated"] or {}).get("T", 0.0) / r["mass"]["total"])
        rr = out["R4-SRM"]
        print(f"R4-SRM: ratio {r['ratio']:.2f}, ideal {r['t_ideal']:.2f} N*m, rated {d['rated']['T']:.2f} N*m, "
              f"{r['mass']['total']:.2f} kg -> {rr['Nm_per_kg']:.3f} N*m/kg, eff {100 * d['rated']['eff']:.1f} % "
              f"(with drive {100 * d['rated']['eff_with_drive']:.1f} %), ripple {100 * d['rated']['ripple']:.0f} %; "
              f"low-ripple setting: {d['low_ripple'] and round(100 * d['low_ripple']['ripple'])} % at "
              f"{d['low_ripple'] and round(d['low_ripple']['T'], 2)} N*m; stress/coenergy check "
              f"{r['t_stress_mid']:.2f} / {r['t_coenergy_mid']:.2f} N*m; T(n) {d['torque_vs_speed']}", flush=True)
    if which in ("synrm", "both"):
        s = run_synrm()
        out["R4-SynRM"] = dict(topology="radial 4-pole 3-barrier SynRM, 36-slot 7/9 double layer, sine FOC", **s)
        print(f"R4-SynRM: T {s['T_mean']:.2f} N*m, ripple {100 * s['ripple']:.1f} %, Ld/Lq {s['saliency']:.2f}, "
              f"{s['mass']['total']:.2f} kg -> {s['Nm_per_kg']:.3f} N*m/kg, eff {100 * s['eff']:.1f} %, PF "
              f"{s['power_factor']:.2f}, B tooth {s['b_tooth']:.2f} / yoke {s['b_yoke']:.2f} T", flush=True)
    out["seconds"] = time.time() - T0
    json.dump(out, open(OUT, "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
