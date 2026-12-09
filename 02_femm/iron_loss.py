"""
Iron (core) and magnet eddy loss estimates for the axial Harman motor.

Material data
-------------
M-19 loss table: AK Steel Di-Max M-19, fully processed, 0.014 in (0.36 mm,
29 gauge), as sheared; total core loss in W/kg vs peak flux density and
frequency.  Source: Lamination Steels 3rd ed. (EMERF, 2007), MIT OCW 6.685
excerpt "Steel Data for Problem Set 3", page 5 (Core Loss Data):
https://www.ocw.mit.edu/courses/6-685-electric-machines-fall-2013/64bf1faf0a973d9607334321dd252794_MIT6_685F13_ps03data.pdf

Model
-----
Loss density fitted to that table (Bertotti form, sinusoidal flux):
    p [W/kg] = kh f B^a + kc f^2 B^2 + ke f^1.5 B^1.5
For a FEMM waveform B(t) at a point (one full period), hysteresis uses the
major-loop amplitude at the fundamental frequency; eddy and excess terms are
summed over the harmonics of Bx and By (B_n = |(Bx_n, By_n)|).  Minor loops,
DC-bias effects and rotational loss are not modelled (accuracy ~ +/-25 %).

Magnet eddy loss (sintered NdFeB, resistance limited -- skin depth >> piece):
    p [W/m^3] = sigma (2 pi f_n)^2 B_n^2 w^2 / 24   per harmonic,
w = circumferential width of one magnet segment, B_n = axial ripple.
"""
import math

import numpy as np

# W/kg; rows: peak B [T]; columns: frequency [Hz].  Blank table cells omitted.
M19_FREQ = [50, 60, 100, 150, 200, 300, 400, 600, 1000, 1500, 2000]
M19_TABLE = {
    0.1: [0.0176, 0.0198, 0.0375, 0.0639, 0.0926, 0.163, 0.247, 0.452, 1.02, 1.98, 3.20],
    0.2: [0.0683, 0.0860, 0.159, 0.262, 0.381, 0.661, 0.994, 1.79, 3.94, 7.43, 11.7],
    0.4: [0.240, 0.295, 0.555, 0.934, 1.37, 2.39, 3.60, 6.52, 14.0, 26.1, 40.8],
    0.7: [0.602, 0.749, 1.43, 2.44, 3.61, 6.44, 9.81, 18.0, 39.1, 74.3, 119],
    1.0: [1.09, 1.36, 2.61, 4.50, 6.74, 12.2, 18.9, 35.7, 80.0, 158, 257],
    1.2: [1.51, 1.89, 3.63, 6.30, 9.46, 17.3, 26.9, 51.8, 120, 240, 395],
    1.3: [1.79, 2.23, 4.28, 7.41, 11.2, 20.3, 31.8, 61.3, 143, 291],
    1.4: [2.14, 2.66, 5.09, 8.82, 13.2, 24.1, 37.5],
    1.5: [2.56, 3.19, 6.11, 10.5, 15.8, 28.7, 44.4],
    1.55: [2.77, 3.44, 6.59, 11.4, 17.0, 30.7, 47.6],
    1.6: [2.96, 3.67, 7.01, 12.0, 18.0],
    1.65: [3.13, 3.89, 7.44, 12.8, 19.1],
    1.7: [3.29, 4.08, 7.80, 13.4, 20.1],
}
M19_DENSITY = 7650.0           # kg/m^3 (params.DENSITY['steel'])
NDFEB_SIGMA = 1.0 / 1.5e-6     # S/m, sintered NdFeB (resistivity ~150 uOhm*cm)


def _table_points():
    pts = []
    for b, row in M19_TABLE.items():
        for f, p in zip(M19_FREQ, row):
            pts.append((f, b, p))
    return np.array(pts)


def fit_bertotti():
    """Least-squares fit (relative error) of kh, a, kc, ke to the M-19 table."""
    from scipy.optimize import least_squares
    pts = _table_points()
    f, b, p = pts[:, 0], pts[:, 1], pts[:, 2]

    def model(x):
        kh, a, kc, ke = x
        return kh * f * b ** a + kc * f ** 2 * b ** 2 + ke * f ** 1.5 * b ** 1.5

    res = least_squares(lambda x: model(x) / p - 1.0, x0=[0.02, 1.8, 5e-5, 1e-4],
                        bounds=([0, 1.0, 0, 0], [1, 3.0, 1e-2, 1e-1]))
    err = model(res.x) / p - 1.0
    kh, a, kc, ke = res.x
    # fit quality in the range that matters here (100-600 Hz, 0.4-1.6 T)
    sel = (f >= 100) & (f <= 600) & (b >= 0.4)
    return dict(kh=kh, a=a, kc=kc, ke=ke, rms_err=float(np.sqrt(np.mean(err ** 2))),
                max_err=float(np.max(np.abs(err))),
                rms_err_100_600Hz=float(np.sqrt(np.mean(err[sel] ** 2))))


COEF = None


def coef():
    global COEF
    if COEF is None:
        COEF = fit_bertotti()
    return COEF


def p_sinusoidal(f, b):
    """W/kg of M-19 for sinusoidal flux of amplitude b [T] at f [Hz]."""
    c = coef()
    return c["kh"] * f * b ** c["a"] + c["kc"] * f ** 2 * b ** 2 + c["ke"] * f ** 1.5 * b ** 1.5


def waveform_loss(bx, by, f1):
    """W/kg for one full period of samples bx[t], by[t] (T) at fundamental f1 [Hz].

    Returns (hysteresis, eddy + excess)."""
    c = coef()
    bx, by = np.asarray(bx, float), np.asarray(by, float)
    n = len(bx)
    fx, fy = np.fft.rfft(bx) / n, np.fft.rfft(by) / n
    amp = 2 * np.sqrt(np.abs(fx[1:]) ** 2 + np.abs(fy[1:]) ** 2)       # harmonic amplitudes
    if n % 2 == 0:
        amp[-1] /= 2                                                    # Nyquist bin
    harm = np.arange(1, len(amp) + 1) * f1
    b_major = 0.5 * math.hypot(bx.max() - bx.min(), by.max() - by.min())
    p_h = c["kh"] * f1 * b_major ** c["a"]
    p_e = float(np.sum(c["kc"] * harm ** 2 * amp ** 2 + c["ke"] * harm ** 1.5 * amp ** 1.5))
    return p_h, p_e


def magnet_eddy_density(by, f1, width_m):
    """W/m^3 eddy loss in a magnet segment of circumferential width width_m,
    for one full period of axial flux density samples by[t] at fundamental f1."""
    by = np.asarray(by, float)
    n = len(by)
    fy = np.fft.rfft(by) / n
    amp = 2 * np.abs(fy[1:])
    if n % 2 == 0:
        amp[-1] /= 2
    w = 2 * math.pi * np.arange(1, len(amp) + 1) * f1
    return float(np.sum(NDFEB_SIGMA * w ** 2 * amp ** 2 * width_m ** 2 / 24.0))


if __name__ == "__main__":
    c = fit_bertotti()
    print("M-19 29 ga Bertotti fit: kh={kh:.4g} a={a:.3f} kc={kc:.4g} ke={ke:.4g}  "
          "rms err {rms_err:.1%} (max {max_err:.1%}), 100-600 Hz / >=0.4 T: {rms_err_100_600Hz:.1%}"
          .format(**c))
    for f, b in ((200, 1.0), (200, 1.5), (400, 1.0), (60, 1.5)):
        print(f"  {f:4d} Hz {b:.1f} T: model {p_sinusoidal(f, b):6.2f} W/kg")


# ---------------------------------------------------------------------------
# FEMM sampling: collectors called after each solve (one per slice)
# ---------------------------------------------------------------------------
class StatorCollector:
    """Stator-frame flux waveforms in the stator teeth (half machine, every
    stator disc) over one electrical period of commutated rotation."""

    def __init__(self, P, femm, nx=3):
        self.P, self.femm, self.nx = P, femm, nx
        self.pts = {}          # slice k -> [(x, y, volume_m3)]
        self.b = {}            # slice k -> list over time of [(bx, by)] per point

    def _points(self, k, s):
        P = self.P
        frac = [(i + 0.5) / self.nx - 0.5 for i in range(self.nx)]
        t = P.T_SHOE_S
        v_shoe = t * s.w_tooth / self.nx                    # mm^2 per shoe point
        v_body = (P.L_STATOR - 2 * t) * s.wb_tooth / (3 * self.nx)
        pts = []
        for _, y0, y1 in P.layers("stator"):
            for tooth in range(P.N_SLOTS // 2):               # half machine
                xc = (tooth + 0.5) * s.tau_s
                cp = s.core_points(xc, y0, y1, s.w_tooth, s.wb_tooth, frac, t)
                for i, (x, y) in enumerate(cp):
                    a = v_shoe if i < 2 * self.nx else v_body
                    pts.append((x, y, 2 * a * s.depth * 1e-9))   # x2: other half
        return pts

    def sample(self, k, s, theta_used):
        if k not in self.pts:
            self.pts[k], self.b[k] = self._points(k, s), []
        self.b[k].append([self.femm.mo_getb(x % s.L, y) for x, y, _ in self.pts[k]])

    def loss(self, f1, rho):
        p_h = p_e = 0.0
        for k, pts in self.pts.items():
            arr = np.array(self.b[k])                         # time x point x 2
            for i, (_, _, vol) in enumerate(pts):
                h, e = waveform_loss(arr[:, i, 0], arr[:, i, 1], f1)
                p_h += h * rho * vol
                p_e += e * rho * vol
        return dict(hysteresis=p_h, eddy_excess=p_e, total=p_h + p_e)


class RotorCollector:
    """Rotor-frame waveforms (rotor poles, back irons, magnets) over the
    machine's symmetry period of 180 deg mechanical."""

    def __init__(self, P, femm, nx=3, n_bi=64):
        self.P, self.femm, self.nx, self.n_bi = P, femm, nx, n_bi
        self.pts = {}          # slice k -> [(x_local, y, volume_m3, kind, extra)]
        self.b = {}
        self.slices = {}

    def _points(self, k, s):
        P = self.P
        frac = [(i + 0.5) / self.nx - 0.5 for i in range(self.nx)]
        t = P.T_SHOE_R
        pts = []
        v_shoe = t * s.w_pole / self.nx
        v_body = (P.L_ROTOR - 2 * t) * s.wb_pole / (3 * self.nx)
        for _, y0, y1 in P.layers("rotor"):
            for j in range(P.N_POLES // 2):
                xc = (j + 0.5) * s.tau_p
                for i, (x, y) in enumerate(s.core_points(xc, y0, y1, s.w_pole, s.wb_pole, frac, t)):
                    a = v_shoe if i < 2 * self.nx else v_body
                    pts.append((x, y, 2 * a * s.depth * 1e-9, "pole", None))
        dx = 0.5 * s.L / self.n_bi
        for name, y0, y1 in P.layers("back_iron"):
            for i in range(self.n_bi):
                for fy in (1 / 6, 0.5, 5 / 6):
                    pts.append(((i + 0.5) * dx, y0 + fy * (y1 - y0),
                                2 * dx * (y1 - y0) / 3 * s.depth * 1e-9, "back_iron", (name, i)))
        w_pm = P.PM_ARC_RATIO * s.tau_p
        for _, y0, y1 in P.layers("pm"):
            for j in range(P.N_POLES // 2):
                xc = (j + 0.5) * s.tau_p
                for f in (-0.4, -0.2, 0.0, 0.2, 0.4):
                    pts.append((xc + f * w_pm, 0.5 * (y0 + y1),
                                2 * w_pm * (y1 - y0) / 5 * s.depth * 1e-9, "pm", w_pm))
        return pts

    def sample(self, k, s, theta_used):
        if k not in self.pts:
            self.pts[k], self.b[k], self.slices[k] = self._points(k, s), [], s
        x_rot = s.x_of_angle(theta_used)
        self.b[k].append([self.femm.mo_getb((x_rot + x) % s.L, y) for x, y, *_ in self.pts[k]])

    def loss(self, f1, rho_steel, solid_back_iron, back_iron_sigma, back_iron_mu_r,
             pm_segments=1):
        """Losses [W].  Back iron is evaluated both ways (laminated / solid)."""
        P = self.P
        out = dict(pole=0.0, back_iron_laminated=0.0, back_iron_solid=0.0, magnets=0.0)
        mu = back_iron_mu_r * 4e-7 * math.pi
        for k, pts in self.pts.items():
            s = self.slices[k]
            arr = np.array(self.b[k])
            n = arr.shape[0]
            flux = {}                                       # (layer, i) -> sum Bx over depth
            for i, (x, y, vol, kind, extra) in enumerate(pts):
                bx, by = arr[:, i, 0], arr[:, i, 1]
                if kind == "pole":
                    h, e = waveform_loss(bx, by, f1)
                    out["pole"] += (h + e) * rho_steel * vol
                elif kind == "back_iron":
                    h, e = waveform_loss(bx, by, f1)
                    out["back_iron_laminated"] += (h + e) * rho_steel * vol
                    flux.setdefault(extra, []).append(bx)
                elif kind == "pm":
                    out["magnets"] += magnet_eddy_density(by, f1, extra * 1e-3 / pm_segments) * vol
            # solid steel: AC tangential flux per unit width forced into a skin
            # layer, flux-driven half-space:  P/A = |Phi'|^2 w^1.5 sqrt(sigma/mu) / 2^1.5
            t_bi = P.BACK_IRON_T * 1e-3
            area = 2 * (0.5 * s.L / self.n_bi) * s.depth * 1e-6           # m^2 per x point
            for key, rows in flux.items():
                bxm = np.mean(np.array(rows), axis=0)                       # depth average
                c = np.fft.rfft(bxm) / n
                amp = 2 * np.abs(c[1:])
                if n % 2 == 0:
                    amp[-1] /= 2
                w = 2 * math.pi * np.arange(1, len(amp) + 1) * f1
                phi = amp * t_bi
                out["back_iron_solid"] += float(np.sum(
                    phi ** 2 * w ** 1.5 * math.sqrt(back_iron_sigma / mu) / 2 ** 1.5)) * area
        out["back_iron"] = out["back_iron_solid"] if solid_back_iron else out["back_iron_laminated"]
        out["total"] = out["pole"] + out["back_iron"] + out["magnets"]
        return out
