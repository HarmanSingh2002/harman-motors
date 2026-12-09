"""
3D nonlinear magnetostatic model of the sketch-3E single-layer machine
(01_specs/params_te.py): separate C-core electromagnets with their own coils,
iron flaps wrapping them.

Same finite-volume method and solver as 02_femm/trf3d.py (scalar potential phi,
B = mu (-grad phi + M), M-19 B-H curve, laminations in the r-z plane with the
series-mix permeability across the sheets), with this geometry:
  * periodic sector of 3 stator pitches = one electromagnet of each phase
    (B, A, C) and 2 or 4 flaps (NR = 2/3 or 4/3 NS); NS/3 sectors;
  * half model in z, phi = 0 on the mirror plane z = 0;
  * each coil is a loop around its spine (current in the r-theta plane), i.e. an
    equivalent magnetisation M_z = N i / H_EFF times the fraction of turns that
    encircle the point (1 inside the spine, ramping to 0 across the bundle on
    all four sides, square corners), over the wound height (split around the
    joint when LIP = 1).  curl(M_z z) is exactly the bundle current.
  * only phase A is excited (SRM: the others are open), mutual flux into the
    B and C coils is reported.
Flux linkage of phase A: psi = sum B . M / i dV  x 2 halves x NS/3 sectors.
Torque from co-energy; cross-checked by the Maxwell stress on a closed surface in
the air gaps around the stator (sign: torque on the rotor, + = towards larger offset).  full_cover=True (KS = KR = 1, coil = two
opposite ring currents) is the axisymmetric case checked against FEMM by
02_femm/te_axi_check.py.

Standalone check: python 02_femm/te3d.py
"""
import math
import os
import sys

import numpy as np
import scipy.sparse as sp
import pyamg

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params_te as P  # noqa: E402
from trf3d import MU0, FILL_LAM, mu_of_h, _faces, coenergy  # noqa: E402,F401


def _adist(th, c, S):
    """Periodic angular distance on a sector of width S."""
    return np.abs(((th - c + 0.5 * S) % S) - 0.5 * S)


class Layer:
    def __init__(self, nth_ts=24, dr=1.0, dz=1.0, air=8.0, full_cover=False):
        P.update()
        self.full = full_cover
        self.S = 3 * P.TAU_S                                   # sector angle (rad)
        self.q = int(round(self.S / P.TAU_R))                  # flaps per sector
        self.nth = 1 if full_cover else 3 * nth_ts
        self.dth = self.S / self.nth
        self.th = (np.arange(self.nth) + 0.5) * self.dth
        self.cpr = self.nth / self.q                           # cells per flap pitch
        g = P.AIRGAP
        rb = [0.5, P.R_SHAFT, P.R_LIP[0], P.R_LIP[1], P.R_RET0, P.R_IN, P.R_ST_I, P.R_COIL_I, P.R_COIL_O,
              P.R_TIP, P.R_CYL[0], P.R_CYL[1], P.R_CYL[1] + air]
        if not P.LIP:
            rb = [v for v in rb if v not in (P.R_LIP[0], P.R_LIP[1])]
        zb = [0.0, P.Z_CS, P.H_COIL / 2, P.Z_ST, P.Z_ARM[0], P.Z_ARM[1], P.Z_ARM[1] + air]
        rb = sorted(v for v in rb if v >= 0.5)
        self.rf = _faces(rb, dr, g / 2) * 1e-3
        self.zf_mm = _faces(zb, dz, g / 2)
        self.zf = self.zf_mm * 1e-3
        self.r = 0.5 * (self.rf[1:] + self.rf[:-1])
        self.dr = np.diff(self.rf)
        self.zc = 0.5 * (self.zf[1:] + self.zf[:-1])
        self.dz = np.diff(self.zf)
        self.shape = (len(self.r), self.nth, len(self.dz))
        R = self.r[:, None, None] * 1e3
        Z = self.zc[None, None, :] * 1e3
        TH = self.th[None, :, None]

        def box(r0, r1, z0, z1):
            return (R > r0) & (R < r1) & (Z > z0) & (Z < z1)
        self.centres = [(k + 0.5) * P.TAU_S for k in range(3)]   # core 1 = phase A (sector middle)
        if full_cover:
            leg = sp_ = np.ones((1, 1, 1), bool)
        else:
            dmin = np.min([_adist(TH, c, self.S) for c in self.centres], axis=0)
            leg = dmin <= 0.5 * P.KS_LEG * P.TAU_S + 1e-9
            sp_ = dmin <= 0.5 * P.KS_SP * P.TAU_S + 1e-9
        plates = box(P.R_IN, P.R_TIP, P.H_COIL / 2, P.Z_ST)
        spine = box(P.R_ST_I, P.R_COIL_I, -1, P.H_COIL / 2)
        self.m_stator = (plates & leg) | (spine & sp_)
        rot = box(P.R_ARM_I, P.R_CYL[1], P.Z_ARM[0], P.Z_ARM[1]) | box(P.R_CYL[0], P.R_CYL[1], -1, P.Z_ARM[0])
        if P.LIP:
            rot = rot | box(P.R_LIP[0], P.R_LIP[1], P.Z_LIP_LO, P.Z_ARM[0])
        self.m_rot_rz = rot
        self.zcoil = (Z > P.Z_CS) & (Z < P.H_COIL / 2)
        self.w = {k: self.coil_weight(self.centres[k]) for k in range(3)}
        self.kA = 1

    def coil_weight(self, c):
        """Fraction of the coil's turns that encircle each cell (0..1)."""
        R = self.r[:, None, None] * 1e3
        d_r = np.maximum(np.maximum(R - P.R_COIL_I, P.R_ST_I - R), 0.0)
        if self.full:
            d = d_r * np.ones((1, 1, 1))
        else:
            TH = self.th[None, :, None]
            d_t = np.maximum(_adist(TH, c, self.S) - 0.5 * P.KS_SP * P.TAU_S, 0.0) * R
            d = np.maximum(d_r, d_t)
        w = np.clip(1.0 - d / P.W_COIL, 0.0, 1.0)
        return np.broadcast_to(w * self.zcoil, self.shape).astype(float)

    # ------------------------------------------------------------------
    def build(self, offset_cells=0):
        """Rotor offset in cells from phase-A aligned (flap centre on core A centre)."""
        if self.full:
            ro = np.ones((1, 1, 1), bool)
        else:
            TH = self.th[None, :, None]
            cA = self.centres[self.kA] + offset_cells * self.dth
            dmin = np.min([_adist(TH, cA + j * P.TAU_R, self.S) for j in range(self.q)], axis=0)
            ro = dmin <= 0.5 * P.KR * P.TAU_R + 1e-9
        mat = np.zeros(self.shape, np.int8)
        mat[np.broadcast_to(self.m_stator, self.shape)] = 1
        mat[np.broadcast_to(self.m_rot_rz & ro, self.shape)] = 2
        self.mat = mat
        self.Mw = self.w[self.kA] * (P.N_TURNS / (P.H_EFF * 1e-3))
        return self

    tol = 4e-3                                                 # T, nonlinear convergence (|B| change)

    def solve(self, i_coil, tol=None, maxit=50, x0=None, mu0=None):
        tol = tol or self.tol
        nr, nt, nz = self.shape
        M = self.Mw * i_coil
        st = self.mat == 1
        ro = self.mat == 2
        lam = st | ro                                          # all iron laminated (M-19, r-z sheets)
        iron = lam
        mu = np.where(iron, MU0 * 2000.0, MU0) if mu0 is None else np.where(iron, mu0, MU0)
        N = nr * nt * nz
        idx = np.arange(N).reshape(self.shape)
        rc = self.r[:, None, None]
        drc = self.dr[:, None, None]
        dz = self.dz[None, None, :]
        dth = self.dth
        x = np.zeros(N) if x0 is None else x0.copy()
        Bprev = None
        for it in range(maxit):
            mu_fe = np.maximum(mu / FILL_LAM, MU0)
            mu_ip = np.where(lam, mu, MU0)
            mu_th = np.where(lam, 1.0 / (FILL_LAM / mu_fe + (1 - FILL_LAM) / MU0), mu_ip)
            rows, cols, vals = [], [], []
            diag = np.zeros(self.shape)

            def couple(i1, i2, G):
                rows.extend([i1.ravel(), i2.ravel()])
                cols.extend([i2.ravel(), i1.ravel()])
                vals.extend([(-G).ravel(), (-G).ravel()])
            rface = self.rf[1:-1][:, None, None]
            A = rface * dth * dz
            G_r = 1.0 / (1.0 / (mu_ip[:-1] * A / (0.5 * drc[:-1])) + 1.0 / (mu_ip[1:] * A / (0.5 * drc[1:])))
            diag[:-1] += G_r
            diag[1:] += G_r
            couple(idx[:-1], idx[1:], G_r)
            G_t = G_w = None
            if nt > 1:
                gl = mu_th * (drc * dz) / (0.5 * rc * dth)
                G_t = 1.0 / (1.0 / gl[:, :-1] + 1.0 / gl[:, 1:])
                diag[:, :-1] += G_t
                diag[:, 1:] += G_t
                couple(idx[:, :-1], idx[:, 1:], G_t)
                G_w = 1.0 / (1.0 / gl[:, -1] + 1.0 / gl[:, 0])
                diag[:, -1] += G_w
                diag[:, 0] += G_w
                couple(idx[:, -1], idx[:, 0], G_w)
            A = rc * dth * drc
            gh = mu_ip * A / (0.5 * dz)
            G_z = 1.0 / (1.0 / gh[:, :, :-1] + 1.0 / gh[:, :, 1:])
            e = M[:, :, :-1] * 0.5 * dz[:, :, :-1] + M[:, :, 1:] * 0.5 * dz[:, :, 1:]
            diag[:, :, :-1] += G_z
            diag[:, :, 1:] += G_z
            couple(idx[:, :, :-1], idx[:, :, 1:], G_z)
            b = np.zeros(self.shape)
            b[:, :, :-1] -= G_z * e
            b[:, :, 1:] += G_z * e
            g0 = gh[:, :, 0]
            diag[:, :, 0] += g0
            b[:, :, 0] += g0 * M[:, :, 0] * 0.5 * dz[0, 0, 0]
            rows.append(idx.ravel())
            cols.append(idx.ravel())
            vals.append(diag.ravel())
            Am = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
            s = 1.0 / np.sqrt(Am.diagonal())
            D = sp.diags(s)
            As = (D @ Am @ D).tocsr()
            ml = pyamg.smoothed_aggregation_solver(As, symmetry="symmetric", max_coarse=400)
            y = ml.solve(b.ravel() * s, x0=x / s, tol=1e-9, accel="cg", maxiter=400)
            x = y * s
            phi = x.reshape(self.shape)
            Bz_f = np.zeros((nr, nt, nz + 1))
            Bz_f[:, :, 1:-1] = G_z * (phi[:, :, :-1] - phi[:, :, 1:] + e) / A
            Bz_f[:, :, 0] = g0 * (0.0 - phi[:, :, 0] + M[:, :, 0] * 0.5 * dz[0, 0, 0]) / A[:, :, 0]
            Br_f = np.zeros((nr + 1, nt, nz))
            Br_f[1:-1] = G_r * (phi[:-1] - phi[1:]) / (rface * dth * dz)
            Bt_f = np.zeros((nr, nt + 1, nz))
            if nt > 1:
                Bt_f[:, 1:-1] = G_t * (phi[:, :-1] - phi[:, 1:]) / (drc * dz)
                wrap = G_w * (phi[:, -1] - phi[:, 0]) / (drc[:, 0] * dz[:, 0])
                Bt_f[:, -1] = wrap
                Bt_f[:, 0] = wrap
            Bz = 0.5 * (Bz_f[:, :, 1:] + Bz_f[:, :, :-1])
            Br = 0.5 * (Br_f[1:] + Br_f[:-1])
            Bt = 0.5 * (Bt_f[:, 1:] + Bt_f[:, :-1])
            Bip = np.hypot(Br, Bz)
            Bmag = np.sqrt(Br ** 2 + Bz ** 2 + Bt ** 2)
            Hm = Bip / mu
            mu_new = np.where(lam, mu_of_h(Hm, "m19"), MU0)
            ch = float(np.max(np.abs(Bip[iron] - Bprev[iron]))) if Bprev is not None else 9.0
            Bprev = Bip
            if ch < tol:
                break
            mu = np.where(iron, np.exp(0.4 * np.log(mu) + 0.6 * np.log(mu_new)), MU0)
        self.phi, self.x, self.Bz, self.Br, self.Bt = phi, x, Bz, Br, Bt
        self.Bz_f, self.Br_f, self.Bt_f = Bz_f, Br_f, Bt_f
        self.Bmag, self.iters, self.conv, self.i, self.mu, self.Mcur = Bmag, it + 1, ch, i_coil, mu, M
        self.mu_ip, self.mu_th = mu_ip, mu_th
        return self

    # ------------------------------------------------------------------
    def _dV(self):
        return self.r[:, None, None] * self.dth * self.dr[:, None, None] * self.dz[None, None, :]

    def n_sect(self):
        return (2 * math.pi / self.dth) if self.full else P.N_SECT

    def psi(self, k=None):
        """Flux linkage of the phase whose core is k (default A) [Wb-turns], whole machine."""
        w = self.w[self.kA if k is None else k] * (P.N_TURNS / (P.H_EFF * 1e-3))
        return float(np.sum(self.Bz * w * self._dV())) * 2 * self.n_sect()

    def energy_check(self):
        """Linear check: 0.5 psi i vs field energy 0.5 int B.H dV (H = B / mu)."""
        wf = 0.5 * np.sum(((self.Br ** 2 + self.Bz ** 2) / self.mu_ip + self.Bt ** 2 / self.mu_th) * self._dV())
        wf = wf * 2 * self.n_sect()
        return 0.5 * self.psi() * self.i, float(wf)

    def b_peak(self):
        out = {}
        for k, m in (("stator", self.mat == 1), ("rotor", self.mat == 2)):
            out[k] = float(np.percentile(self.Bmag[m], 99.0)) if m.any() else 0.0
        return out

    def torque_stress(self):
        """Maxwell-stress torque [N m] on a closed surface in air around the stator
        (top gap plane, outer tip gap cylinder, inner cylinder inside the coil
        return side / lip gap), both halves, whole machine."""
        g = P.AIRGAP
        r_in = P.R_RET0 - 0.5 * g
        r_out = P.R_TIP + 0.5 * g
        rc_mm = self.r * 1e3
        kf = int(np.argmin(np.abs(self.zf_mm - (P.Z_ST + 0.5 * g))))
        sel = (rc_mm > r_in) & (rc_mm < r_out)
        bz = self.Bz_f[:, :, kf]
        bt = 0.5 * (self.Bt[:, :, kf - 1] + self.Bt[:, :, kf])
        dA = self.r[:, None] * self.dth * self.dr[:, None]
        tq = float(np.sum((self.r[:, None] * bz * bt / MU0 * dA)[sel]))
        zsel = self.zc * 1e3 < P.Z_ST + 0.5 * g
        for rr, sgn in ((r_out, 1.0), (r_in, -1.0)):
            jf = int(np.argmin(np.abs(self.rf * 1e3 - rr)))
            br = self.Br_f[jf]
            btt = 0.5 * (self.Bt[jf - 1] + self.Bt[jf])
            r = self.rf[jf]
            dA = r * self.dth * self.dz[None, :]
            tq += sgn * float(np.sum((r * br * btt / MU0 * dA)[:, zsel]))
        return -tq * 2 * P.N_SECT                                # stress acts on the stator; rotor = reaction


def psi_curve(lay, offset, currents):
    lay.build(offset)
    out, b = [], []
    x = mu = None
    for i in currents:
        lay.solve(i, x0=x, mu0=mu)
        x, mu = lay.x, lay.mu
        out.append(lay.psi())
        b.append(lay.b_peak())
    return out, b


if __name__ == "__main__":
    import time
    t0 = time.time()
    print(P.fits() or "fits", {k: round(v, 2) for k, v in P.mass_estimate().items()})
    lay = Layer()
    print("grid", lay.shape, int(np.prod(lay.shape)), "cells; cells per flap pitch", lay.cpr)
    I = [10.0, 40.0, 80.0]
    for off, lab in ((0, "aligned"), (int(lay.cpr // 2), "unaligned")):
        ps, bs = psi_curve(lay, off, I)
        print(lab, [f"{p * 1e3:.2f}" for p in ps], "mWb-t", bs[-1], f"iters {lay.iters}", f"{time.time() - t0:.0f} s")
        print("   mutual B/A, C/A:", round(lay.psi(0) / lay.psi(), 3), round(lay.psi(2) / lay.psi(), 3))
    lay.build(0)
    lay.solve(1.0)
    print("linear energy check 0.5 psi i vs field energy:", lay.energy_check())
    q = int(lay.cpr // 4)
    ps = []
    for off in (q - 1, q, q + 1):
        lay.build(off)
        lay.solve(5.0)
        ps.append(lay.psi())
        if off == q:
            ts = lay.torque_stress()
    # co-energy torque at q from the linear-ish neighbours (small current: W' ~ psi i / 2 at low saturation)
    print(f"quarter-pitch stress torque at 5 A {ts:.4f} N m;  approx co-energy (psi i/2 slope) "
          f"{(ps[2] - ps[0]) * 5.0 / 2 / (2 * lay.dth):.4f} N m   ({time.time() - t0:.0f} s)")
