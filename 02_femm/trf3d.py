"""
3D nonlinear magnetostatic model of ONE RING (one phase) of the sketch-3R
transverse-flux switched-reluctance motor (01_specs/params_trf.py).

Same method as 02_femm/fv3d.py (finite-volume reluctance network on a
structured (r, theta, z) grid, scalar potential phi, B = mu (-grad phi + M),
M-19 B-H curve from the FEMM library), with the geometry of a TF ring:
  * sector = one flap pitch (360 / NR), periodic in theta;
  * half model in z: phi = 0 on the mid-plane z = 0 (the ring is mirror-
    symmetric; B_z even, B_r odd), Neumann on the outer air faces;
  * the ring coil (current around the axis) is a uniformly magnetised
    cylinder M_z = N i / H inside its loop, ramping to 0 across the bundle
    (a magnetised cylinder is exactly a solenoid);
  * laminated M-19 parts (stator U-cores, and M-19 rotor flaps) have their
    sheets in the r-z plane, stacked around the circumference: in-plane
    (r, z) permeability mu, across the sheets (theta) the series mix ~ 22 mu0;
    SMC rotor flaps are isotropic (B-H below);
  * the joint (non-magnetic web) and the shaft are air.
Flux linkage psi = sum B_z (M / i) dV (x2 halves x NR sectors); torque from
co-energy  T = dW'/dtheta  (W' = int psi di), cross-checked with the Maxwell
stress on the closed air-gap surface around the stator core.

Used by 02_femm/trf_sweep.py.  Standalone check:
    python 02_femm/trf3d.py
"""
import math
import os
import sys

import numpy as np
import scipy.sparse as sp
import pyamg

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params_trf as T  # noqa: E402

MU0 = 4e-7 * math.pi
FILL_LAM = 0.955


def _m19():
    txt = open("/Applications/femm_gui.app/Contents/Resources/matlib.dat", errors="ignore").read()
    blk = txt[txt.index('"M-19 14 mil"'):]
    blk = blk[blk.index("<BHPoints>"):]
    n = int(blk.split("=")[1].split()[0])
    rows = blk.split("\n")[1:n + 1]
    b = np.array([float(l.split()[0]) for l in rows])
    h = np.array([float(l.split()[1]) for l in rows])
    h = np.append(h, h[-1] + 1e7)
    b = np.append(b, b[-1] + MU0 * 1e7)
    return FILL_LAM * b + (1 - FILL_LAM) * MU0 * h, h


# SMC (soft magnetic composite, Somaloy-700-class): approximate published
# characteristics -- relative permeability max ~ 750, B(10 kA/m) ~ 1.5 T,
# B(50 kA/m) ~ 1.85 T.  Verify against the supplier datasheet before a build.
SMC_H = np.array([0, 300, 600, 1000, 1500, 2500, 4000, 6000, 10000, 20000, 50000, 1e5, 1e7 + 1e5])
SMC_B = np.array([0, 0.20, 0.42, 0.66, 0.86, 1.07, 1.24, 1.36, 1.50, 1.65, 1.85, 1.95, 1.95 + MU0 * 1e7])
CURVES = {"m19": _m19(), "smc": (SMC_B, SMC_H)}


def mu_of_h(hmag, mat):
    b, h = CURVES[mat]
    hq = np.clip(hmag, 1.0, None)
    return np.interp(hq, h, b) / hq


def mu_lin(mat):
    b, h = CURVES[mat]
    return float(np.interp(0.5, b, h) and 0.5 / np.interp(0.5, b, h))


def _faces(breaks, step, fine):
    """Face coordinates through all break points; max cell `step`, `fine` inside thin intervals."""
    bs = sorted(set(round(v, 6) for v in breaks))
    out = [bs[0]]
    for a, b in zip(bs[:-1], bs[1:]):
        L = b - a
        if L < 1e-6:
            continue
        h = fine if L <= 1.0 + 1e-9 else step
        n = max(2 if L <= 1.0 + 1e-9 else 1, int(math.ceil(L / h)))
        out += list(np.linspace(a, b, n + 1)[1:])
    return np.array(out)


class Ring:
    """One ring sector at the current params_trf values."""

    def __init__(self, nth=24, dr=1.0, dz=1.0, air=8.0, full_cover=False):
        T.update()
        self.full = full_cover               # KS = KR = 1, nth = 1: axisymmetric check
        self.nth = 1 if full_cover else nth
        self.S = 360.0 / T.NR
        self.dth = math.radians(self.S) / self.nth
        self.th = (np.arange(self.nth) + 0.5) * self.dth
        g = T.AIRGAP
        rb = [0.5, T.R_SHAFT, T.R_LIP[0], T.R_LIP[1], T.R_ST_I, T.R_COIL_I, T.R_COIL_O, T.R_TIP,
              T.R_CYL[0], T.R_CYL[1], T.R_CYL[1] + air]
        zb = [0.0, T.Z_SLIT, T.Z_LIP_LO, T.H_COIL / 2, T.Z_ST, T.Z_ARM[0], T.Z_ARM[1], T.Z_ARM[1] + air]
        rb = [v for v in rb if v >= 0.5]
        self.rf = _faces(rb, dr, g / 2) * 1e-3
        self.zf_mm = _faces(zb, dz, g / 2)
        self.zf = self.zf_mm * 1e-3
        self.r = 0.5 * (self.rf[1:] + self.rf[:-1])
        self.dr = np.diff(self.rf)
        self.zc = 0.5 * (self.zf[1:] + self.zf[:-1])
        self.dz = np.diff(self.zf)
        self.shape = (len(self.r), self.nth, len(self.dz))
        R = self.r[:, None] * 1e3
        Z = self.zc[None, :] * 1e3
        inside = lambda r0, r1, z0, z1: (R > r0) & (R < r1) & (Z > z0) & (Z < z1)
        # r-z masks
        self.m_stator = (inside(T.R_ST_I, T.R_COIL_I, -1, T.Z_ST)
                         | inside(T.R_COIL_I, T.R_TIP, T.H_COIL / 2, T.Z_ST))
        rot = (inside(T.R_ARM_I, T.R_CYL[1], T.Z_ARM[0], T.Z_ARM[1])
               | inside(T.R_CYL[0], T.R_CYL[1], -1, T.Z_ARM[0]))
        if T.LIP_FRAC > 0:
            rot |= inside(T.R_LIP[0], T.R_LIP[1], T.Z_LIP_LO, T.Z_ARM[0])
        self.m_rotor = rot
        # coil: equivalent magnetisation weight (1 inside the loop, ramp across the bundle)
        w = np.clip((T.R_COIL_O - R) / T.W_COIL, 0.0, 1.0) * (Z < T.H_COIL / 2)
        self.w_coil = np.broadcast_to(w, (len(self.r), len(self.zc)))
        self.mat_rot = T.ROTOR_MAT

    # ------------------------------------------------------------------
    def build(self, offset_cells=0):
        """Material ids per cell: 0 air, 1 stator (lam), 2 rotor; rotor shifted by whole cells."""
        nr, nt, nz = self.shape
        if self.full:
            st_th = np.ones(1, bool)
            ro_th = np.ones(1, bool)
        else:
            c = 0.5 * math.radians(self.S)
            d = np.abs(self.th - c)
            st_th = d <= 0.5 * T.KS * math.radians(self.S) + 1e-12
            ro_th = np.roll(d <= 0.5 * T.KR * math.radians(self.S) + 1e-12, offset_cells)
        mat = np.zeros(self.shape, np.int8)
        mat[np.broadcast_to(self.m_stator[:, None, :], self.shape) & st_th[None, :, None]] = 1
        mat[np.broadcast_to(self.m_rotor[:, None, :], self.shape) & ro_th[None, :, None]] = 2
        self.mat = mat
        self.Mw = np.broadcast_to(self.w_coil[:, None, :] * T.N_TURNS / (T.H_COIL * 1e-3), self.shape)
        return self

    def solve(self, i_coil, tol=4e-3, maxit=50, x0=None, mu0=None):
        nr, nt, nz = self.shape
        M = self.Mw * i_coil
        st = self.mat == 1
        ro = self.mat == 2
        lam_r = ro & (self.mat_rot == "m19")
        smc = ro & (self.mat_rot == "smc")
        lam = st | lam_r
        iron = st | ro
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
            mu_ip = np.where(lam, mu, np.where(smc, mu, MU0))                        # r and z
            mu_th = np.where(lam, 1.0 / (FILL_LAM / mu_fe + (1 - FILL_LAM) / MU0), mu_ip)
            rows, cols, vals = [], [], []
            diag = np.zeros(self.shape)

            def couple(i1, i2, G):
                rows.extend([i1.ravel(), i2.ravel()])
                cols.extend([i2.ravel(), i1.ravel()])
                vals.extend([(-G).ravel(), (-G).ravel()])
            # r faces
            rface = self.rf[1:-1][:, None, None]
            A = rface * dth * dz
            G_r = 1.0 / (1.0 / (mu_ip[:-1] * A / (0.5 * drc[:-1])) + 1.0 / (mu_ip[1:] * A / (0.5 * drc[1:])))
            diag[:-1] += G_r
            diag[1:] += G_r
            couple(idx[:-1], idx[1:], G_r)
            # theta faces + periodic wrap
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
            # z faces with the coil MMF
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
            # mid-plane z = 0: phi = 0 (face at the bottom of cell row 0)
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
            # face flux densities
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
            # H-based fixed point: laminations use the in-plane |B|, SMC the full |B|
            Bdrive = np.where(smc, Bmag, Bip)
            Hm = Bdrive / mu
            mu_new = np.where(lam, mu_of_h(Hm, "m19"), mu)
            mu_new = np.where(smc, mu_of_h(Hm, "smc"), mu_new)
            mu_new = np.where(iron, mu_new, MU0)
            ch = float(np.max(np.abs(Bdrive[iron] - Bprev[iron]))) if Bprev is not None else 9.0
            Bprev = Bdrive
            if ch < tol:
                break
            mu = np.where(iron, np.exp(0.4 * np.log(mu) + 0.6 * np.log(mu_new)), MU0)
        self.x, self.Bz, self.Br, self.Bt, self.Bz_f, self.Br_f, self.Bt_f = x, Bz, Br, Bt, Bz_f, Br_f, Bt_f
        self.Bmag, self.iters, self.conv, self.i, self.mu = Bmag, it + 1, ch, i_coil, mu
        return self

    # ------------------------------------------------------------------
    def psi(self):
        """Flux linkage of the whole ring coil [Wb-turns]."""
        dV = self.r[:, None, None] * self.dth * self.dr[:, None, None] * self.dz[None, None, :]
        w = self.Mw / max(1e-30, 1.0)                     # N / H weight (per ampere)
        sectors = 1 if self.full else T.NR
        n_sec = (2 * math.pi / self.dth / self.nth) if self.full else sectors
        return float(np.sum(self.Bz * w * dV)) * 2 * n_sec

    def b_peak(self):
        """99th-percentile |B| in stator and rotor iron (robust peak)."""
        out = {}
        for k, m in (("stator", self.mat == 1), ("rotor", self.mat == 2)):
            out[k] = float(np.percentile(self.Bmag[m], 99.0)) if m.any() else 0.0
        return out

    def torque_stress(self):
        """Maxwell-stress torque on the rotor flaps [N m], whole ring, on the closed
        surface in the air gaps around the stator core (top gap plane, outer
        cylinder gap, inner lip gap), both z halves."""
        g = T.AIRGAP
        rc_mm = self.r * 1e3
        tq = 0.0
        # top gap plane z = Z_ST + g/2: face index nearest
        kf = int(np.argmin(np.abs(self.zf_mm - (T.Z_ST + 0.5 * g))))
        sel = (rc_mm > (T.R_LIP[1] + 0.5 * g if T.LIP_FRAC > 0 else T.R_ST_I - 2)) & (rc_mm < T.R_TIP + 0.5 * g)
        bz = self.Bz_f[:, :, kf]
        bt = 0.5 * (self.Bt[:, :, kf - 1] + self.Bt[:, :, kf])
        dA = self.r[:, None] * self.dth * self.dr[:, None]
        tq += float(np.sum((self.r[:, None] * bz * bt / MU0 * dA)[sel]))
        # outer cylinder gap r = R_TIP + g/2, z from 0 to Z_ST + g/2 (force on the region outside)
        jf = int(np.argmin(np.abs(self.rf * 1e3 - (T.R_TIP + 0.5 * g))))
        zsel = self.zc * 1e3 < T.Z_ST + 0.5 * g
        br = self.Br_f[jf]
        bt = 0.5 * (self.Bt[jf - 1] + self.Bt[jf])
        r = self.rf[jf]
        dA = r * self.dth * self.dz[None, :]
        tq_out = float(np.sum((r * br * bt / MU0 * dA)[:, zsel]))
        # inner lip gap r = R_ST_I - g/2 (rotor is inside: force sign flips)
        tq_in = 0.0
        if T.LIP_FRAC > 0:
            jf = int(np.argmin(np.abs(self.rf * 1e3 - (T.R_ST_I - 0.5 * g))))
            br = self.Br_f[jf]
            bt = 0.5 * (self.Bt[jf - 1] + self.Bt[jf])
            r = self.rf[jf]
            dA = r * self.dth * self.dz[None, :]
            tq_in = -float(np.sum((r * br * bt / MU0 * dA)[:, zsel]))
        # surface normal points away from the stator: top (+z), outer (+r), inner (-r)
        return (tq + tq_out + tq_in) * 2 * T.NR


def psi_curve(ring, offset, currents):
    """psi at each current for one rotor offset (warm-started)."""
    ring.build(offset)
    out, b = [], []
    x = mu = None
    for i in currents:
        ring.solve(i, x0=x, mu0=mu)
        x, mu = ring.x, ring.mu
        out.append(ring.psi())
        b.append(ring.b_peak())
    return out, b


def coenergy(currents, psis):
    """W'(I) = int_0^I psi di (trapezoid, psi(0) = 0)."""
    i = np.concatenate([[0.0], currents])
    p = np.concatenate([[0.0], psis])
    return np.concatenate([[0.0], np.cumsum(0.5 * (p[1:] + p[:-1]) * np.diff(i))])[1:]


if __name__ == "__main__":
    import time
    t0 = time.time()
    ring = Ring()
    print("grid", ring.shape, np.prod(ring.shape))
    I = [20.0, 60.0, 120.0]
    for off, lab in ((0, "aligned"), (ring.nth // 2, "unaligned")):
        ps, bs = psi_curve(ring, off, I)
        print(lab, [f"{p * 1e3:.2f}" for p in ps], "mWb-t", bs[-1], f"iters {ring.iters}", f"{time.time() - t0:.0f} s")
        if off == 0:
            print("  stress torque at aligned (should be ~0):", round(ring.torque_stress(), 3))
    ring.build(ring.nth // 4)
    ring.solve(120.0)
    print("quarter position stress torque", round(ring.torque_stress(), 2), "N m")
