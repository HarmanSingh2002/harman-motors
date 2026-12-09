"""
3D nonlinear magnetostatic check of the axial Harman motor (end effects that the
2D multi-slice FEMM model cannot see: radial leakage at the inner / outer core
edges, end windings, magnet-edge fringing, axial pull on every disc).

Method: finite-volume reluctance network on a structured cylindrical grid
(r, theta, z), scalar potential phi with equivalent magnetisation sources:
    B = mu(|H|) (-grad phi + M)
  - magnets:  M = Br / (mu0 mu_r) along +-z, mu = mu0 mu_r
  - coils:    Ampere-equivalent magnetisation M_z = N i / L_coil inside the
              coil's turn loop (ramping 1 -> 0 across the coil bundle width,
              wrapping the radial end turns too), so curl M = the coil current
  - iron:     M-19 B-H curve (FEMM library), laminated with fill 0.955:
              in-plane (theta, z) mu = f mu_Fe + (1 - f) mu0, across the
              laminations (r) mu = 1 / (f / mu_Fe + (1 - f) / mu0) ~ 22 mu0
              (tape-wound / radially stacked -- the same assumption as FEMM's
              2D slices, whose depth direction is r).
Sector: the smallest anti-periodic or periodic angular sector of the
slot / pole pattern; half stack with phi = 0 on the axial mid-plane (the stack
is mirror-symmetric: Bz even, Br and Btheta odd) unless full=True.
"q2d" mode removes all radial coupling and keeps only r in the core band ->
the same discretisation as an infinite number of FEMM slices, so
k_end = T_3D / T_q2D is the 3D correction factor for the FEMM numbers.

Run: MOTOR_DESIGN=a2t python 02_femm/fv3d.py   -> fv3d_<tag>.json
"""
import cmath
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import pyamg

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params as P  # noqa: E402

MU0 = 4e-7 * math.pi
FILL = 0.955
A120 = cmath.exp(2j * math.pi / 3)
SIX = getattr(P, "SIX_PHASE", False)          # dual three-phase (A2-S)
FIELD = getattr(P, "ROTOR_FIELD", True)       # False: iron-pole rotor
PHASES = "ABCUVW" if SIX else "ABC"
I_F_RATED = P.I_FIELD_RATED if FIELD else 0.0
I_F_BOOST = P.I_FIELD_BOOST if FIELD else 0.0
SHIFT = [0.0]                                 # set-2 current angle vs set 1


# ---------------------------------------------------------------- materials
def m19_curve():
    """Effective (laminated) B-H curve of FEMM's 'M-19 14 mil'."""
    txt = open("/Applications/femm_gui.app/Contents/Resources/matlib.dat", errors="ignore").read()
    blk = txt[txt.index('"M-19 14 mil"'):]
    blk = blk[blk.index("<BHPoints>"):]
    n = int(blk.split("=")[1].split()[0])
    nums = blk.split("\n")[1:n + 1]
    b = np.array([float(l.split()[0]) for l in nums])
    h = np.array([float(l.split()[1]) for l in nums])
    # extend linearly in saturation (slope mu0) far beyond the data
    h = np.append(h, h[-1] + 1e7)
    b = np.append(b, b[-1] + MU0 * 1e7)
    beff = FILL * b + (1 - FILL) * MU0 * h
    return beff, h


BEFF, HTAB = m19_curve()


def mu_of_b(bmag):
    """In-plane effective permeability of the laminated iron at |B|."""
    bq = np.clip(bmag, 1e-4, None)
    h = np.interp(bq, BEFF, HTAB)
    return bq / np.maximum(h, 1e-9)


def mu_of_h(hmag):
    hq = np.clip(hmag, 1.0, None)
    return np.interp(hq, HTAB, BEFF) / hq


MU_LIN = mu_of_b(np.array([0.5]))[0]


# ---------------------------------------------------------------- geometry
def sector():
    """(sector angle deg, sign) -- smallest anti-periodic (-1) or periodic (+1) sector."""
    q, n = P.N_SLOTS, P.N_POLES
    best = (360.0, 1)
    for k in range(1, q + 1):
        if q % k or n % k:
            continue
        ts, ps = q // k, n // k                  # teeth / poles per sector
        sign = -1 if ps % 2 else 1
        seq = P.WINDING_SEQ
        ok = all(seq[i + ts][0] == seq[i][0] and
                 (seq[i + ts][1] == seq[i][1]) == (sign == 1) for i in range(q - ts))
        if ok and 360.0 / k < best[0]:
            best = (360.0 / k, sign)
    return best


def half_angle(r, n, slot_w, scale=1.0):
    x = np.clip(0.5 * slot_w / np.maximum(r, 1e-6), -1, 1)
    return scale * (math.pi / n - np.arcsin(x))


def ang_dist(th, c):
    return (th - c + math.pi) % (2 * math.pi) - math.pi


class Grid:
    def __init__(self, full=False, q2d=False, gap_delta=None, dr=0.75, dth_deg=0.5, hz=1.0):
        self.full, self.q2d = full, q2d
        self.S, self.sign = sector()
        ts, ps = P.N_SLOTS * self.S / 360.0, P.N_POLES * self.S / 360.0
        lc = np.lcm(int(round(ts)), int(round(ps)))
        m = max(1, int(round(self.S / dth_deg / lc)))
        self.nth = lc * m
        self.dth = math.radians(self.S) / self.nth
        self.th = (np.arange(self.nth) + 0.5) * self.dth
        # radial grid: faces on the core band edges
        ri, ro = P.CORE_SECTIONS[0][0], P.CORE_SECTIONS[-1][1]
        n_act = max(4, int(round((ro - ri) / dr)))
        d = (ro - ri) / n_act
        if q2d:
            rf = ri + d * np.arange(n_act + 1)
        else:
            pad_i = min(ri, P.R_BACK_IRON_I) - ri - P.COIL_W_S - 8.0
            pad_o = max(ro, P.R_BACK_IRON_O) - ro + P.COIL_W_S + 8.0
            ni, no = int(math.ceil(-pad_i / d)), int(math.ceil(pad_o / d))
            rf = ri + d * np.arange(-ni, n_act + no + 1)
        self.rf = rf * 1e-3
        self.r = 0.5 * (self.rf[1:] + self.rf[:-1])
        self.dr = np.diff(self.rf)
        # axial layers (optionally with modified gap thickness: {gap_name: t})
        lay = [(n, k, z1 - z0) for n, k, z0, z1 in P.stack()]
        if gap_delta:
            lay = [(n, k, gap_delta.get(n, t)) for n, k, t in lay]
        z, self.layers = 0.0, []
        for n, k, t in lay:
            self.layers.append((n, k, z, z + t))
            z += t
        self.L = z
        zmid = 0.5 * z
        bps = {-6.0, z + 6.0, zmid}
        for n, k, z0, z1 in self.layers:
            bps |= {z0, z1}
            if k in ("stator", "rotor"):
                t, mg = (P.T_SHOE_S, P.COIL_AX_MARGIN_S) if k == "stator" else (P.T_SHOE_R, P.COIL_AX_MARGIN_R)
                bps |= {z0 + t, z1 - t, z0 + mg, z1 - mg}
        top = z + 6.0 if full else zmid
        bps = sorted(b for b in bps if -6.0 - 1e-9 <= b <= top + 1e-9)
        zf = [bps[0]]
        for a, b in zip(bps[:-1], bps[1:]):
            if b - a < 1e-6:
                continue
            kind = self.kind_at(0.5 * (a + b))
            if kind == "gap":
                n = 4
            elif kind == "pm":
                n = max(2, int(math.ceil((b - a) / 0.5)))
            elif kind == "air":
                n = max(1, int(math.ceil((b - a) / 2.0)))
            else:
                n = max(1, int(math.ceil((b - a) / hz)))
            zf += list(np.linspace(a, b, n + 1)[1:])
        self.zf_mm = np.array(zf)
        self.zf = self.zf_mm * 1e-3
        self.zc_mm = 0.5 * (self.zf_mm[1:] + self.zf_mm[:-1])
        self.dz = np.diff(self.zf)
        self.nr, self.nz = len(self.r), len(self.dz)
        self.shape = (self.nr, self.nth, self.nz)

    def kind_at(self, zc):
        for n, k, z0, z1 in self.layers:
            if z0 <= zc < z1:
                return k
        return "air"

    def layer_at(self, zc):
        for n, k, z0, z1 in self.layers:
            if z0 <= zc < z1:
                return n, k, z0, z1
        return None, "air", None, None


# ------------------------------------------------------------ model build
class Model:
    def __init__(self, grid):
        self.g = grid
        self.mu_r_pm = P.PM_BR / (MU0 * P.PM_HC)
        self.M_pm_val = P.PM_HC                       # = Br / (mu0 mu_r)

    def build(self, theta_rot_deg):
        """Material ids, magnet M, unit coil magnetisations for one rotor angle."""
        g = self.g
        R, TH = np.meshgrid(g.r * 1e3, g.th, indexing="ij")          # mm, rad (2D r-theta)
        nr, nth, nz = g.shape
        mat = np.zeros(g.shape, np.int8)       # 0 air, 1 core, 2 back iron, 3 magnet
        Mpm = np.zeros(g.shape)
        Mf = np.zeros(g.shape)                 # per ampere field current
        Mph = np.zeros((len(PHASES),) + g.shape)   # per ampere phase current (A, B, C[, U, V, W])
        rot = math.radians(theta_rot_deg)
        tp = 2 * math.pi / P.N_POLES
        ts = 2 * math.pi / P.N_SLOTS
        # stator teeth / rotor poles: 2D masks per sub-zone
        def comb_masks(n, pitch, off, slot_w, waist, coil_w):
            face = np.zeros(R.shape, bool)
            body = np.zeros(R.shape, bool)
            frac = np.zeros(R.shape)
            idx = np.full(R.shape, -1)
            for (ra, rb) in P.CORE_SECTIONS:
                for k in range(n):
                    c = off + (k + 0.5) * pitch
                    dth = np.abs(ang_dist(TH, c))
                    near = dth < 0.5 * pitch + 1e-9
                    ha = half_angle(R, n, slot_w)
                    hb = half_angle(R, n, slot_w, 1 - waist)
                    inr = (R >= ra) & (R <= rb)
                    face |= near & inr & (dth <= ha)
                    bmask = near & inr & (dth <= hb)
                    body |= bmask
                    # coil turn-loop weight: 1 inside the body, ramps to 0 over coil_w
                    ha_c = half_angle(np.clip(R, ra, rb), n, slot_w, 1 - waist)
                    d_t = np.maximum(0.0, R * (dth - ha_c))
                    d_r = np.maximum(0.0, np.maximum(ra - R, R - rb))
                    d = np.hypot(d_t, d_r)
                    w = np.where(near, np.clip(1.0 - d / coil_w, 0.0, 1.0), 0.0)
                    w = np.where(bmask, 1.0, w)
                    upd = w > frac
                    frac = np.where(upd, w, frac)
                    idx = np.where(upd, k, idx)
            return face, body, frac, idx

        st_face, st_body, st_frac, st_idx = comb_masks(P.N_SLOTS, ts, 0.0, P.SLOT_W_S,
                                                       P.WAIST_FRAC_S, P.COIL_W_S)
        ro_face, ro_body, ro_frac, ro_idx = comb_masks(P.N_POLES, tp, rot, P.SLOT_W_R,
                                                       P.WAIST_FRAC_R, P.COIL_W_R)
        # magnets
        pm2 = np.zeros(R.shape)
        for (ra, rb) in P.CORE_SECTIONS:
            for j in range(P.N_POLES):
                c = rot + (j + 0.5) * tp
                inside = (np.abs(ang_dist(TH, c)) <= 0.5 * P.PM_ARC_RATIO * tp) & (R >= ra) & (R <= rb)
                pm2 = np.where(inside, 1.0 if j % 2 == 0 else -1.0, pm2)
        rbi = (R >= P.R_BACK_IRON_I) & (R <= P.R_BACK_IRON_O)
        # winding: coil k -> phase index and sign
        ph_idx = {c: i for i, c in enumerate(PHASES)}
        st_ph = np.full(R.shape, -1)
        st_sg = np.zeros(R.shape)
        for k, s in enumerate(P.WINDING_SEQ):
            m = st_idx == k
            st_ph = np.where(m, ph_idx[s[0]], st_ph)
            st_sg = np.where(m, 1.0 if s[1] == "+" else -1.0, st_sg)
        ro_sg = np.where(ro_idx >= 0, np.where(ro_idx % 2 == 0, 1.0, -1.0), 0.0)

        for kz, zc in enumerate(g.zc_mm):
            name, kind, z0, z1 = g.layer_at(zc)
            if kind == "back_iron":
                mat[:, :, kz] = np.where(rbi, 2, 0)
            elif kind == "pm":
                mat[:, :, kz] = np.where(pm2 != 0, 3, 0)
                Mpm[:, :, kz] = pm2 * self.M_pm_val
            elif kind in ("stator", "rotor"):
                if kind == "stator":
                    t, mg, face, body, frac, L = (P.T_SHOE_S, P.COIL_AX_MARGIN_S, st_face, st_body,
                                                  st_frac, P.L_COIL_S)
                else:
                    t, mg, face, body, frac, L = (P.T_SHOE_R, P.COIL_AX_MARGIN_R, ro_face, ro_body,
                                                  ro_frac, P.L_COIL_R)
                if zc < z0 + t or zc > z1 - t:
                    mat[:, :, kz] = np.where(face, 1, 0)
                else:
                    mat[:, :, kz] = np.where(body, 1, 0)
                if z0 + mg <= zc <= z1 - mg:
                    if kind == "stator":
                        w = P.N_TURNS_S * frac * st_sg / (L * 1e-3) / P.PARALLEL_PATHS
                        for p_ in range(len(PHASES)):
                            Mph[p_, :, :, kz] = np.where(st_ph == p_, w, 0.0)
                    elif FIELD:
                        Mf[:, :, kz] = P.N_TURNS_F * frac * ro_sg / (L * 1e-3)
        self.mat, self.Mpm, self.Mf, self.Mph = mat, Mpm, Mf, Mph
        return self

    # ------------------------------------------------------------- solve
    def solve(self, i_abc, i_field, pm_on=True, mu0_init=None, tol=5e-3, maxit=60, verbose=False):
        g = self.g
        M = (self.Mpm if pm_on else 0.0) + i_field * self.Mf + np.tensordot(np.asarray(i_abc, float),
                                                                            self.Mph, axes=1)
        mat = self.mat
        iron = (mat == 1) | (mat == 2)
        if not pm_on:
            mat = np.where(mat == 3, 0, mat)
        base = np.where(mat == 3, MU0 * self.mu_r_pm, MU0)
        mu_ip = np.where(iron, MU_LIN, base) if mu0_init is None else mu0_init.copy()
        nr, nth, nz = g.shape
        N = nr * nth * nz
        idx = np.arange(N).reshape(g.shape)
        rc = g.r[:, None, None]
        drc = g.dr[:, None, None]
        dz = g.dz[None, None, :]
        dth = g.dth
        x = np.zeros(N)
        hist = []
        for it in range(maxit):
            mu_fe = np.maximum(mu_ip / FILL, MU0)                  # sheet permeability
            mu_r_dir = np.where(iron, 1.0 / (FILL / mu_fe + (1 - FILL) / MU0), base)
            mu_t = np.where(iron, mu_ip, base)
            mu_z = mu_t
            rows, cols, vals = [], [], []
            b = np.zeros(N)
            diag = np.zeros(g.shape)

            def couple(i1, i2, G, sgn=1.0):
                rows.extend([i1.ravel(), i2.ravel()])
                cols.extend([i2.ravel(), i1.ravel()])
                vals.extend([(-sgn * G).ravel(), (-sgn * G).ravel()])

            # r faces
            if not g.q2d and nr > 1:
                rface = g.rf[1:-1][:, None, None]
                A = rface * dth * dz
                gl = mu_r_dir[:-1] * A / (0.5 * drc[:-1])
                gr = mu_r_dir[1:] * A / (0.5 * drc[1:])
                G = 1.0 / (1.0 / gl + 1.0 / gr)
                diag[:-1] += G
                diag[1:] += G
                couple(idx[:-1], idx[1:], G)
                Gr_faces = G
            else:
                Gr_faces = None
            # theta faces (incl. the wrap face with the sector sign)
            A = drc * dz
            gl = mu_t * A / (0.5 * rc * dth)
            G = 1.0 / (1.0 / gl[:, :-1] + 1.0 / gl[:, 1:])
            diag[:, :-1] += G
            diag[:, 1:] += G
            couple(idx[:, :-1], idx[:, 1:], G)
            Gw = 1.0 / (1.0 / gl[:, -1] + 1.0 / gl[:, 0])
            diag[:, -1] += Gw
            diag[:, 0] += Gw
            couple(idx[:, -1], idx[:, 0], Gw, g.sign)
            Gt_faces, Gt_wrap = G, Gw
            # z faces with MMF sources
            A = rc * dth * drc
            ghalf = mu_z * A / (0.5 * dz)
            G = 1.0 / (1.0 / ghalf[:, :, :-1] + 1.0 / ghalf[:, :, 1:])
            e = M[:, :, :-1] * 0.5 * dz[:, :, :-1] + M[:, :, 1:] * 0.5 * dz[:, :, 1:]
            diag[:, :, :-1] += G
            diag[:, :, 1:] += G
            couple(idx[:, :, :-1], idx[:, :, 1:], G)
            bz = np.zeros(g.shape)
            bz[:, :, :-1] -= G * e
            bz[:, :, 1:] += G * e
            Gz_faces, ez = G, e
            # top: Dirichlet phi = 0 on the mid-plane (half model)
            if not g.full:
                gt = ghalf[:, :, -1]
                diag[:, :, -1] += gt
                bz[:, :, -1] -= gt * M[:, :, -1] * 0.5 * dz[0, 0, -1]
            # bottom (outside air): Neumann; bottom has no MMF
            b = bz.ravel()
            rows.append(idx.ravel())
            cols.append(idx.ravel())
            vals.append(diag.ravel())
            Amat = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                                 shape=(N, N))
            if g.full and g.sign == 1:
                Amat = Amat + sp.csr_matrix(([diag.ravel()[0]], ([0], [0])), shape=(N, N))
            scale = 1.0 / np.sqrt(Amat.diagonal())
            D = sp.diags(scale)
            As = (D @ Amat @ D).tocsr()
            ml = pyamg.smoothed_aggregation_solver(As, symmetry="symmetric", max_coarse=500)
            y = ml.solve(b * scale, x0=x / scale, tol=1e-9, accel="cg", maxiter=400)
            x = y * scale
            phi = x.reshape(g.shape)
            # face fluxes -> cell flux densities
            Bz_f = np.zeros((nr, nth, nz + 1))
            Phi_z = Gz_faces * (phi[:, :, :-1] - phi[:, :, 1:] + ez)
            Bz_f[:, :, 1:-1] = Phi_z / (rc * dth * drc)[:, :, :]
            if not g.full:
                Bz_f[:, :, -1] = ghalf[:, :, -1] * (phi[:, :, -1] + M[:, :, -1] * 0.5 * dz[0, 0, -1]) / \
                    (rc * dth * drc)[:, :, 0]
            Bt_f = np.zeros((nr, nth + 1, nz))
            Bt_f[:, 1:-1, :] = Gt_faces * (phi[:, :-1] - phi[:, 1:]) / (drc * dz)
            wrap = Gt_wrap * (phi[:, -1] - g.sign * phi[:, 0]) / (drc[:, 0] * dz[:, 0])
            Bt_f[:, -1, :] = wrap
            Bt_f[:, 0, :] = g.sign * wrap
            Br_f = np.zeros((nr + 1, nth, nz))
            if Gr_faces is not None:
                rface = g.rf[1:-1][:, None, None]
                Br_f[1:-1] = Gr_faces * (phi[:-1] - phi[1:]) / (rface * dth * dz)
            Bz = 0.5 * (Bz_f[:, :, 1:] + Bz_f[:, :, :-1])
            Bt = 0.5 * (Bt_f[:, 1:] + Bt_f[:, :-1])
            Br = 0.5 * (Br_f[1:] + Br_f[:-1])
            Bip = np.hypot(Bt, Bz)
            # scalar-potential formulation -> H-based fixed point (stable): the field
            # strength in the iron is |B| / mu_used; new mu = B(H) / H
            Hip = Bip / mu_ip
            new = mu_of_h(Hip)
            mu_new = np.where(iron, new, base)
            # converged when |B| in the iron moves < tol (T) between iterations
            ch = float(np.max(np.abs(Bip[iron] - B_prev[iron]))) if it > 0 else 9.0
            B_prev = Bip
            hist.append(ch)
            if verbose:
                print(f"    it {it:2d}  max dB_iron {ch:.4f} T", flush=True)
            if ch < tol:
                break
            a = 0.6
            mu_ip = np.where(iron, np.exp((1 - a) * np.log(mu_ip) + a * np.log(mu_new)), base)
        self.phi, self.Bz_f, self.Bt, self.Br, self.Bz, self.mu_ip = phi, Bz_f, Bt, Br, Bz, mu_ip
        self.Bmag = np.sqrt(Bt ** 2 + Bz ** 2 + Br ** 2)
        self.iters, self.conv = it + 1, hist[-1]
        return self

    # ------------------------------------------------------- post-process
    def n_copies(self):
        return (360.0 / self.g.S) * (1 if self.g.full else 2)

    def gap_planes(self):
        """[(gap name, face index k in Bz_f, stator_above)] for gaps in the model."""
        g = self.g
        out = []
        for i, (n, k, z0, z1) in enumerate(g.layers):
            if k != "gap":
                continue
            zm = 0.5 * (z0 + z1)
            kf = int(np.argmin(np.abs(g.zf_mm - zm)))
            if abs(g.zf_mm[kf] - zm) > 1e-6 or kf >= g.nz:
                continue
            above = g.layers[i + 1][1] == "stator" if i + 1 < len(g.layers) else False
            out.append((n, kf, above))
        return out

    def torque_stress(self):
        g = self.g
        rc = g.r[:, None]
        dA = rc * g.dth * g.dr[:, None]
        Ts = 0.0
        for n, kf, above in self.gap_planes():
            bz = self.Bz_f[:, :, kf]
            bt = 0.5 * (self.Bt[:, :, kf - 1] + self.Bt[:, :, kf])
            t = np.sum(rc * bz * bt / MU0 * dA)
            Ts += -t if above else t           # torque on the stator
        return -Ts * self.n_copies()           # torque on the rotor

    def gap_forces(self):
        g = self.g
        dA = g.r[:, None] * g.dth * g.dr[:, None]
        out = {}
        for n, kf, above in self.gap_planes():
            bz = self.Bz_f[:, :, kf]
            bt = 0.5 * (self.Bt[:, :, kf - 1] + self.Bt[:, :, kf])
            br = 0.5 * (self.Br[:, :, kf - 1] + self.Br[:, :, kf])
            out[n] = float(np.sum((bz ** 2 - bt ** 2 - br ** 2) / (2 * MU0) * dA) * 360.0 / g.S)
        return out

    def linkages(self):
        g = self.g
        dV = (g.r[:, None, None] * g.dth * g.dr[:, None, None] * g.dz[None, None, :])
        k = self.n_copies()
        psi = [float(np.sum(self.Bz * self.Mph[p] * dV) * k) for p in range(len(PHASES))]
        psif = float(np.sum(self.Bz * self.Mf * dV) * k)
        return psi, psif

    def b_report(self):
        g = self.g
        out = {}
        zk = [g.layer_at(z)[1] for z in g.zc_mm]
        zsh = []
        for z in g.zc_mm:
            n, kind, z0, z1 = g.layer_at(z)
            t = P.T_SHOE_S if kind == "stator" else P.T_SHOE_R
            zsh.append(kind in ("stator", "rotor") and (z < z0 + t or z > z1 - t))
        zk, zsh = np.array(zk), np.array(zsh)
        Bip = np.hypot(self.Bt, self.Bz)
        for key, kind, m in (("stator_tooth", "stator", 1), ("rotor_pole", "rotor", 1),
                             ("back_iron", "back_iron", 2)):
            sel = (self.mat == m) & (zk == kind)[None, None, :]
            if not sel.any():
                continue
            v = Bip[sel]
            out[key + "_max"] = float(v.max())
            out[key + "_p99"] = float(np.percentile(v, 99.0))
            if kind in ("stator", "rotor"):
                s2 = sel & zsh[None, None, :]
                if s2.any():
                    out[key + "_face_p99"] = float(np.percentile(Bip[s2], 99.0))
        pm = self.mat == 3
        if pm.any():
            out["pm_min_B_along_M"] = float(np.min(np.sign(self.Mpm[pm]) * self.Bz[pm]))
        return out


# ------------------------------------------------------------------ driver
def abc(a, ang):
    c = [a * math.cos(ang - k * 2 * math.pi / 3) for k in range(3)]
    if SIX:
        c += [a * math.cos(ang + SHIFT[0] - k * 2 * math.pi / 3) for k in range(3)]
    return c


def torque_psi(p, psi, cur):
    t = 1.5 * p * (space_vector(psi).conjugate() * space_vector(cur)).imag
    if SIX:
        t += 1.5 * p * (space_vector(psi[3:]).conjugate() * space_vector(cur[3:])).imag
    return t


def space_vector(v):
    return (2.0 / 3.0) * (v[0] + A120 * v[1] + A120 ** 2 * v[2])


def run_mode(q2d, thetas, log, cases):
    g = Grid(q2d=q2d)
    m = Model(g)
    p = P.POLE_PAIRS
    tag = "q2d" if q2d else "3d"
    log(f"  [{tag}] grid {g.shape} = {np.prod(g.shape) / 1e6:.2f} M cells, sector {g.S:.0f} deg "
        f"({'anti' if g.sign < 0 else ''}periodic), copies {m.n_copies():.0f}")
    res = {"grid": [int(v) for v in g.shape]}
    t0 = time.time()
    m.build(0.0).solve((0,) * len(PHASES), I_F_RATED)
    psi0, psif0 = m.linkages()
    sv = space_vector(psi0)
    delta0 = cmath.phase(sv)
    if SIX:
        SHIFT[0] = cmath.phase(space_vector(psi0[3:]) / sv)
        log(f"  [{tag}] 6-phase: set 2 at {math.degrees(SHIFT[0]):+.1f} deg el. from set 1")
    res["no_load"] = dict(psi_abc=psi0, psi_m=abs(sv), delta0_deg=math.degrees(delta0),
                          torque_cogging=m.torque_stress(), gap_forces_N=m.gap_forces(),
                          b=m.b_report(), iters=m.iters, s=time.time() - t0)
    log(f"  [{tag}] no-load: psi_m {abs(sv) * 1e3:.3f} mWb, delta0 {math.degrees(delta0):.1f} deg, "
        f"forces {', '.join(f'{k} {v / 1e3:.2f} kN' for k, v in m.gap_forces().items())}  "
        f"({m.iters} it, {time.time() - t0:.0f} s)")
    mu_prev = m.mu_ip
    for cname, i_pk, i_f, ths in cases:
        tq, tpsi, bs = [], [], []
        for th in ths:
            t0 = time.time()
            ang = delta0 + p * math.radians(th) + math.pi / 2
            cur = abc(i_pk, ang)
            m.build(th).solve(cur, i_f, mu0_init=None)
            psi, _ = m.linkages()
            t_s = m.torque_stress()
            t_p = torque_psi(p, psi, cur)
            tq.append(t_s)
            tpsi.append(t_p)
            bs.append(m.b_report())
            log(f"  [{tag}] {cname} th {th:5.2f}: T_stress {t_s:7.2f}  T_psi {t_p:7.2f} N*m | "
                + " ".join(f"{k} {v:.2f}" for k, v in bs[-1].items() if k.endswith('p99') or k.startswith('pm'))
                + f"  ({m.iters} it, {time.time() - t0:.0f} s)")
        bmax = {k: max(b[k] for b in bs) for k in bs[0]}
        res[cname] = dict(theta_deg=ths, torque_stress=tq, torque_psi=tpsi,
                          mean_stress=float(np.mean(tq)), mean_psi=float(np.mean(tpsi)), b=bmax)
    return res


def main():
    tag = P.DESIGN_TAG
    out_path = os.path.join(HERE, f"fv3d_{tag}.json")
    lines = []

    def log(s):
        print(s, flush=True)
        lines.append(s)

    i_r = P.I_RATED_RMS * math.sqrt(2)
    i_p = P.I_PEAK_RMS * math.sqrt(2)
    ripple = 360.0 / np.lcm(P.N_SLOTS, P.N_POLES)
    ths = [0.0, ripple / 3, 2 * ripple / 3]
    cases = [("rated", i_r, I_F_RATED, ths), ("peak", i_p, I_F_BOOST, ths[:2])]
    log(f"{tag}: 3D finite-volume check, I_rated {i_r:.1f} A pk, I_peak {i_p:.1f} A pk")
    res = {"design": tag}
    res["q2d"] = run_mode(True, ths, log, cases)
    res["3d"] = run_mode(False, ths, log, cases)
    femm = json.load(open(os.path.join(HERE, f"results_{tag}.json")))
    T_femm, Tp_femm = femm["rotation"]["mean"], femm["peak"]["torque"]
    k_r = res["3d"]["rated"]["mean_stress"] / res["q2d"]["rated"]["mean_stress"]
    k_p = res["3d"]["peak"]["mean_stress"] / res["q2d"]["peak"]["mean_stress"]
    k_psi = res["3d"]["no_load"]["psi_m"] / res["q2d"]["no_load"]["psi_m"]
    res["summary"] = dict(
        T_femm_rated=T_femm, T_femm_peak=Tp_femm,
        T_q2d_rated=res["q2d"]["rated"]["mean_stress"], q2d_vs_femm=res["q2d"]["rated"]["mean_stress"] / T_femm - 1,
        k_end_rated=k_r, k_end_peak=k_p, k_end_psi_noload=k_psi,
        k_end_rated_psi=res["3d"]["rated"]["mean_psi"] / res["q2d"]["rated"]["mean_psi"],
        k_end_peak_psi=res["3d"]["peak"]["mean_psi"] / res["q2d"]["peak"]["mean_psi"],
        q2d_psi_vs_femm=res["q2d"]["rated"]["mean_psi"] / T_femm - 1,
        T_rated_3d_corrected=T_femm * k_r, T_peak_3d_corrected=Tp_femm * k_p,
        emf_3d_corrected_V=femm["electrical"]["back_emf_pk_V"] * k_psi,
        b_peak_3d=res["3d"]["peak"]["b"], gap_forces_noload_N=res["3d"]["no_load"]["gap_forces_N"])
    s = res["summary"]
    log(f"{tag} SUMMARY: FEMM {T_femm:.2f} N*m | q2d {s['T_q2d_rated']:.2f} ({100 * s['q2d_vs_femm']:+.1f} % vs FEMM) | "
        f"k_end rated {k_r:.3f}, peak {k_p:.3f}, no-load flux {k_psi:.3f} -> 3D rated {s['T_rated_3d_corrected']:.2f} N*m, "
        f"peak {s['T_peak_3d_corrected']:.1f} N*m, EMF {s['emf_3d_corrected_V']:.1f} Vpk")
    res["stiffness"] = stiffness(log)
    res["log"] = lines
    json.dump(res, open(out_path, "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print("wrote", out_path)


def stiffness(log, delta=0.1):
    """Axial magnetic stiffness of each disc (no load, rated field): full-stack
    quasi-2D model, the disc shifted by +delta mm (its lower gap opens, the upper
    one closes).  k > 0 means the pull grows towards the closing gap
    (negative / destabilising spring the disc mounting must overcome)."""
    lay = [(n, k) for n, k, _, _ in P.stack()]
    gaps = [i for i, (n, k) in enumerate(lay) if k == "gap"]
    discs = []
    for i, (n, k) in enumerate(lay):
        if k in ("stator", "rotor"):
            lo = max(j for j in gaps if j < i)
            hi = min(j for j in gaps if j > i)
            discs.append((n, lay[lo][0], lay[hi][0]))
    # only one disc per mirror pair
    zc = {n: 0.5 * (z0 + z1) for n, _, z0, z1 in P.stack()}
    half = 0.5 * P.L_STACK
    discs = [d for d in discs if zc[d[0]] <= half + 1e-6]

    def net(gd, disc):
        g = Grid(full=True, q2d=True, gap_delta=gd)
        m = Model(g)
        m.build(0.0).solve((0,) * len(PHASES), I_F_RATED)
        f = m.gap_forces()
        return f[disc[2]] - f[disc[1]], f

    out = {}
    f0_all = None
    for d in discs:
        f0, f0_all = net(None, d) if f0_all is None else (f0_all[d[2]] - f0_all[d[1]], f0_all)
        f1, _ = net({d[1]: P.AIRGAP + delta, d[2]: P.AIRGAP - delta}, d)
        k = (f1 - f0) / delta
        out[d[0]] = dict(net_force_N=f0, net_force_shifted_N=f1, k_N_per_mm=k, gaps=[d[1], d[2]])
        log(f"  [stiffness] {d[0]}: net axial force {f0:8.1f} N (+ toward {d[2]}), "
            f"shifted {delta} mm: {f1:8.1f} N -> magnetic stiffness {k:8.1f} N/mm")
    out["gap_forces_full_q2d_N"] = f0_all
    return out


if __name__ == "__main__":
    main()
