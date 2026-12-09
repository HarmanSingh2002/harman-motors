"""
Drive simulation of the sketch-3R TF-SRM from the 3D flux-linkage maps
(02_femm/trf_sweep.py stage 3 -> trf_maps/<id>.npz, psi(theta, i) of one ring
at N_TURNS = params_trf.N_TURNS).

Per ring (= one phase): asymmetric half-bridge on the 48 V bus.  +V from the
turn-on angle (soft chopping at I_ref: 0 V freewheel when i > I_ref), -V after
the turn-off angle until the flux is back to zero.  Integrated in rotor angle:
d(psi)/d(theta) = (v - R i) / omega, i from the inverted map, torque from the
co-energy T = dW'/d(theta).  Phases are shifted by pitch / M_PH; the result is
checked by the energy balance  int v i dt = int T d(theta) + int R i^2 dt.

Turns: psi ~ N, i ~ 1/N, R ~ N^2 at the same ampere-turns, so one map serves
every winding; N is chosen so the rated torque still fits the bus at
SPEED_BASE (2400 rpm, the A2-S continuous series limit).

Losses: copper; iron from the flux waveform (B scaled from the 3D map peak,
02_femm/iron_loss.py Bertotti fit for M-19, an SMC fit for SMC flaps);
converter: two 100 V Si MOSFETs in conduction (2.4 mOhm hot each) + switching
energy at every chop / commutation edge.

Switching units off (ring sets or coil segments): only a fraction a of the
rings / ring circumference carries current, at the torque T / a per active
unit; idle units carry no flux (no magnets) -> no iron loss.  Segment coils pay
the extra end-turn copper (params_trf.coil_resistance(segments)).

Used by 02_femm/trf_sweep.py stage 4 / report.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params_trf as T  # noqa: E402
import iron_loss as IL  # noqa: E402

R_ON = 2.4e-3                 # ohm per device, hot (100 V Si, as inverter_design.py)
E_SW_PER_A = 1.2e-6           # J per switching edge per ampere at 48 V (~40 ns edges)
F_CHOP_MAX = 20e3             # Hz hysteresis band chop rate cap
SPEED_BASE = 2400.0           # rpm at which the rated torque must still fit the bus
SMC_KH, SMC_KE = 0.09, 2.5e-5  # SMC loss W/kg ~ kh f B^1.8 + ke f^2 B^2 (Somaloy-700-class, approximate)


class Map:
    def __init__(self, path, n_turns=None, steps=721):
        d = np.load(path)
        self.n0 = T.N_TURNS
        self.N = n_turns or self.n0
        k = self.N / self.n0
        th, i, psi = d["theta"], d["i"], d["psi"]
        self.pitch = 2 * th[-1]                      # last offset = unaligned = half pitch
        # full pitch by mirroring, fine theta grid
        tf = np.linspace(0, self.pitch, steps)
        tm = np.where(tf <= self.pitch / 2, tf, self.pitch - tf)
        ii = np.concatenate([[0.0], i]) / k
        pp = np.concatenate([np.zeros((len(th), 1)), psi], axis=1) * k
        self.i_max = ii[-1]
        self.ig = np.linspace(0, ii[-1], 241)
        # psi(theta_m, i): linear in theta, monotone cubic-free linear in i
        P_th = np.array([np.interp(self.ig, ii, row) for row in pp])           # (n_th, n_i)
        self.psi = np.array([[np.interp(t, th, P_th[:, j]) for j in range(len(self.ig))] for t in tm])
        # co-energy and torque tables
        W = np.concatenate([np.zeros((len(tf), 1)),
                            np.cumsum(0.5 * (self.psi[:, 1:] + self.psi[:, :-1]) * np.diff(self.ig), axis=1)], axis=1)
        self.W = W
        self.Tq = np.gradient(W, tf, axis=0)                                    # N*m per ring
        self.tf = tf
        self.b_ref = float(np.max(d["b_stator"]))
        self.psi_ref = float(np.max(pp))

    def i_of(self, it, psi):
        row = self.psi[it]
        return float(np.interp(psi, row, self.ig, right=self.ig[-1] + (psi - row[-1]) / max(1e-9, (row[-1] - row[-2]) / (self.ig[1]))))

    def t_of(self, it, i):
        return float(np.interp(i, self.ig, self.Tq[it]))


def phase_cycle(m, rpm, th_on, th_off, i_ref, R, v_dc=48.0):
    """One electrical period of one phase; angles in units of the pitch (0..1),
    0 = aligned, 0.5 = unaligned.  Returns per-step arrays over the pitch."""
    w = rpm * 2 * math.pi / 60
    n = len(m.tf)
    dth = m.tf[1] - m.tf[0]
    dt = dth / w
    psi = 0.0
    out_i, out_t, out_v, out_psi = np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n)
    edges = 0
    on_prev = False
    for rep in range(2):                                         # 2nd pass = periodic steady state
        for s in range(n):
            x = (m.tf[s] / m.pitch - th_on) % 1.0
            conduct = x < ((th_off - th_on) % 1.0)
            i = m.i_of(s, psi)
            if conduct:
                v = v_dc if i < i_ref else 0.0
            else:
                v = -v_dc if psi > 1e-9 else 0.0
            if rep == 1:
                on = v > 0
                edges += on != on_prev
                on_prev = on
            psi_s = psi                                              # sample (i, psi) at the step start
            psi = max(0.0, psi + (v - R * i) * dt)
            if rep == 1:
                out_i[s], out_v[s], out_psi[s] = i, v, psi_s
                out_t[s] = m.t_of(s, i)
    return out_i, out_t, out_v, out_psi, edges, dt


def evaluate(m, rpm, th_on, th_off, i_ref, R, m_ph, n_rings, mass_iron_st, mass_iron_rot, rot_mat, frac=1.0):
    """Machine with n_rings rings (m_ph phases), fraction `frac` of them active."""
    i, tq, v, psi, edges, dt = phase_cycle(m, rpm, th_on, th_off, i_ref, R)
    n = len(tq)
    shift = n // m_ph
    # average torque from the energy loop of each stroke (W = closed integral i dpsi): exact for the
    # map model; the co-energy torque table only gives the ripple shape (scaled to the loop average)
    ic = np.append(i, i[0])
    pc = np.append(psi, psi[0])
    w_loop = float(np.sum(0.5 * (ic[1:] + ic[:-1]) * np.diff(pc)))
    t_loop_ring = w_loop / m.pitch
    tot = sum(np.roll(tq[:-1], k * shift) for k in range(m_ph)) * (n_rings / m_ph) * frac
    t_tab = float(np.mean(tot))
    t_avg = t_loop_ring * n_rings * frac
    if t_tab > 1e-9:
        tot = tot * (t_avg / t_tab)
    i_rms = float(np.sqrt(np.mean(i[:-1] ** 2)))
    p_cu = n_rings * frac * R * i_rms ** 2
    f1 = rpm / 60 * T.NR
    b = psi[:-1] / m.psi_ref * m.b_ref
    h, e = IL.waveform_loss(b, np.zeros_like(b), f1)
    p_st = (h + e) * mass_iron_st * frac
    if rot_mat == "smc":
        a = 0.5 * (b.max() - b.min())
        p_rot = (SMC_KH * f1 * a ** 1.8 + SMC_KE * f1 ** 2 * a ** 2) * mass_iron_rot * frac
    else:
        p_rot = (h + e) * mass_iron_rot * frac
    p_cond = n_rings * frac * 2 * R_ON * i_rms ** 2
    sw_rate = min(edges * f1, F_CHOP_MAX)
    p_sw = n_rings * frac * sw_rate * E_SW_PER_A * float(np.mean(np.abs(i[:-1])))
    p_out = t_avg * rpm * 2 * math.pi / 60
    e_in = float(np.sum(v[:-1] * i[:-1]) * dt)
    e_cu = float(np.sum(R * i[:-1] ** 2) * dt)
    loss = p_cu + p_st + p_rot + p_cond + p_sw
    return dict(T=t_avg, ripple=float((tot.max() - tot.min()) / max(t_avg, 1e-9)), i_rms=i_rms,
                i_pk=float(i.max()), P_out=p_out, P_cu=p_cu, P_fe=p_st + p_rot, P_conv=p_cond + p_sw,
                eff=p_out / (p_out + p_cu + p_st + p_rot) if p_out > 0 else 0.0,          # motor only (as A2-S)
                eff_with_drive=p_out / (p_out + loss) if p_out > 0 else 0.0,
                energy_err=(e_in - e_cu - w_loop) / max(abs(e_in), 1e-12),            # electrical balance
                table_vs_loop=(t_tab / max(t_avg, 1e-12) - 1) if t_avg > 0 else 0.0)


def best(m, rpm, R, geo, i_rms_max=None, t_req=None, frac=1.0):
    """Max torque (i_rms <= limit) or min loss for t_req, over turn-on / off / I_ref."""
    cands = []
    for th_on in np.linspace(0.30, 0.55, 6):
        for dur in np.linspace(0.25, 0.50, 6):
            th_off = (th_on + dur) % 1.0
            for ir in np.linspace(0.15, 1.0, 9) * m.i_max:
                r = evaluate(m, rpm, th_on, th_off, ir, R, frac=frac, **geo)
                r.update(th_on=float(th_on), th_off=float(th_off), i_ref=float(ir))
                cands.append(r)
    if t_req is None:
        ok = [c for c in cands if c["i_rms"] <= i_rms_max * 1.0001] if i_rms_max else cands
        return max(ok, key=lambda c: c["T"]) if ok else None
    ok = [c for c in cands if c["T"] >= t_req and (i_rms_max is None or c["i_rms"] <= i_rms_max * 1.0001)]
    return min(ok, key=lambda c: c["P_cu"] + c["P_fe"] + c["P_conv"]) if ok else None
