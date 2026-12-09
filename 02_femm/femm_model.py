"""
2D FEMM model of the axial Harman motor, built from 01_specs/params.py.

The axial-flux machine is "unrolled" at a chosen radius r:
    x = circumferential arc length (0 .. 2*pi*r, periodic)
    y = axial coordinate z of params.stack()
    depth = radial length of the strip being modelled
The petal span is cut into params.N_FEMM_SLICES radial strips, one 2D
problem is solved per strip and the torques are summed (quasi-3D
multi-slice method).  Stator coils of one phase are wound as
params.PARALLEL_PATHS parallel paths: each coil carries i_phase / paths and
the phase flux linkage is that of one path.

The rotor (PM rings, back irons, wound rotor poles) is group 1, the stator
is group 2.  The rotor can sit at any angle: blocks that cross the periodic
boundary are split automatically.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params as P  # noqa: E402
import femm  # noqa: E402

GROUP_ROTOR = 1
GROUP_STATOR = 2
MIN_PIECE = 0.05          # mm, thinnest wrapped piece we allow
GAP_MESH = 0.3            # mm, max element size in the six running air gaps
GAP_CELL = 20.0           # mm, gaps are split into cells about this long
GAP_CONTOURS = (0.5,)     # stress-tensor line positions, as fractions of each gap
GAP_CONTOUR_STEP = 10.0   # mm; if set, each gap line is drawn as many short
                          # contour segments (FEMM evaluates a fixed number of
                          # points per segment)
ROUND = 6


def back_iron_material():
    """FEMM material of the end-cap back irons (solid steel or tape-wound M-19)."""
    return P.MAT_CORE if P.BACK_IRON_LAMINATED else P.MAT_BACK_IRON


SNAP_TOL = 1e-4           # mm, coordinates closer than this are merged


def _snapper(values):
    """Map each coordinate to the first value of its cluster (gaps < SNAP_TOL)."""
    vs = sorted(set(values))
    rep, table = None, {}
    for v in vs:
        if rep is None or v - prev > SNAP_TOL:
            rep = v
        table[v] = rep
        prev = v
    return lambda v: table[v]


class Sliver(Exception):
    pass


class Slice:
    """One unrolled slice: strip k of params.femm_slices() (0 = innermost)."""

    def __init__(self, k):
        self.k = k
        self.r, self.depth = P.femm_slices()[k]
        self.L = 2 * math.pi * self.r
        self.tau_s = self.L / P.N_SLOTS
        self.tau_p = self.L / P.N_POLES
        self.w_tooth = P.core_arc_width(self.r, P.N_SLOTS, P.SLOT_W_S)     # face (shoe)
        self.w_pole = P.core_arc_width(self.r, P.N_POLES, P.SLOT_W_R)
        self.wb_tooth = self.w_tooth * (1 - P.WAIST_FRAC_S)                # waisted body
        self.wb_pole = self.w_pole * (1 - P.WAIST_FRAC_R)
        self.y_air = 8.0                      # air layer outside each back iron
        self.gaps = P.layers("gap")

    # -- geometry ---------------------------------------------------------
    def x_of_angle(self, theta_deg):
        return math.radians(theta_deg) * self.r

    def regions(self, theta_rotor_deg, pm_on=True):
        """Full rectangular tiling of the slice (unwrapped x intervals)."""
        L = self.L
        reg = []

        def add(x0, x1, y0, y1, mat, mesh, group=0, circ="<None>", turns=0, magdir=0):
            reg.append(dict(x0=x0, x1=x1, y0=y0, y1=y1, mat=mat, mesh=mesh,
                            group=group, circ=circ, turns=turns, magdir=magdir))

        def comb(y0, y1, n, pitch, x_off, w_core, w_body, w_coil, margin, t, group, circ_turns):
            """n waisted cores, each with a coil hugging its body.

            Per core (x across, y along the axis):
              shoe rows   [y0, y0+t], [y1-t, y1]: air | full-width face | air
              margin rows (only if margin > t):    air | body | air
              coil row    [y0+m, y1-m]:            coil+ | body | coil-
            then air out to the next core's coil.
            """
            for k in range(n):
                xc = x_off + (k + 0.5) * pitch
                a, b = xc - 0.5 * w_core, xc + 0.5 * w_core
                ab, bb = xc - 0.5 * w_body, xc + 0.5 * w_body
                lo, hi = ab - w_coil, bb + w_coil
                circ, turns = circ_turns(k)
                for (s0, s1) in ((y0, y0 + t), (y1 - t, y1)):
                    add(lo, a, s0, s1, P.MAT_AIR, 0.5)
                    add(a, b, s0, s1, P.MAT_CORE, 0.5, group)
                    add(b, hi, s0, s1, P.MAT_AIR, 0.5)
                if margin > t + 1e-9:
                    for (s0, s1) in ((y0 + t, y0 + margin), (y1 - margin, y1 - t)):
                        add(lo, ab, s0, s1, P.MAT_AIR, 0.6)
                        add(ab, bb, s0, s1, P.MAT_CORE, 0.8, group)
                        add(bb, hi, s0, s1, P.MAT_AIR, 0.6)
                add(lo, ab, y0 + margin, y1 - margin, P.MAT_COIL, 1.2, group, circ, turns)
                add(ab, bb, y0 + margin, y1 - margin, P.MAT_CORE, 1.2, group)
                add(bb, hi, y0 + margin, y1 - margin, P.MAT_COIL, 1.2, group, circ, -turns)
                add(hi, xc + pitch - 0.5 * w_body - w_coil, y0, y1, P.MAT_AIR, 1.0)

        def stator_ct(k):
            ph = P.WINDING_SEQ[k]
            return ph[0], P.N_TURNS_S * (1 if ph[1] == "+" else -1)

        def rotor_ct(j):
            if not getattr(P, "ROTOR_FIELD", True):        # iron-pole rotor: empty slots
                return "<None>", 0
            return "F", P.N_TURNS_F * (1 if j % 2 == 0 else -1)

        x_rot = self.x_of_angle(theta_rotor_deg)
        ymin = -self.y_air
        ymax = P.L_STACK + self.y_air
        add(0, L, ymin, 0, P.MAT_AIR, 3.0)
        add(0, L, P.L_STACK, ymax, P.MAT_AIR, 3.0)
        for name, kind, y0, y1 in P.stack():
            if kind == "back_iron":
                add(0, L, y0, y1, back_iron_material(), 1.5, GROUP_ROTOR)
            elif kind == "gap":
                n_cell = max(1, round(L / GAP_CELL))      # shorter cells mesh robustly
                for i in range(n_cell):
                    add(L * i / n_cell, L * (i + 1) / n_cell, y0, y1, P.MAT_AIR, GAP_MESH)
            elif kind == "pm" and getattr(P, "PM_HALBACH", False):
                # linear Halbach array: magnetisation turns 180/HALBACH_SEGMENTS deg per
                # piece; pole-centre pieces point along +z for even poles (as the plain
                # rings), the rotation sense puts the strong side towards the stack
                nseg = P.HALBACH_SEGMENTS
                w = self.tau_p / nseg
                side = 1 if y0 < 0.5 * P.L_STACK else -1          # end A below, end B above
                for j in range(P.N_POLES * nseg):
                    u = j / nseg                                  # piece centre, in pole pitches
                    phi = 180.0 * (u - 0.5)                       # electrical deg from pole 0 centre
                    mdir = (90.0 - side * P.HALBACH_SENSE * phi) % 360.0
                    xc = x_rot + u * self.tau_p
                    add(xc - w / 2, xc + w / 2, y0, y1, P.MAT_PM if pm_on else P.MAT_AIR, 0.6,
                        GROUP_ROTOR, magdir=mdir if pm_on else 0)
            elif kind == "pm":
                w = P.PM_ARC_RATIO * self.tau_p
                for j in range(P.N_POLES):
                    xc = x_rot + (j + 0.5) * self.tau_p
                    if pm_on:
                        add(xc - w / 2, xc + w / 2, y0, y1, P.MAT_PM, 0.6,
                            GROUP_ROTOR, magdir=90 if j % 2 == 0 else 270)
                    else:
                        add(xc - w / 2, xc + w / 2, y0, y1, P.MAT_AIR, 0.6)
                    add(xc + w / 2, xc + self.tau_p - w / 2, y0, y1, P.MAT_AIR, 0.6)
            elif kind == "stator":
                comb(y0, y1, P.N_SLOTS, self.tau_s, 0.0, self.w_tooth, self.wb_tooth,
                     P.COIL_W_S, P.COIL_AX_MARGIN_S, P.T_SHOE_S, GROUP_STATOR, stator_ct)
            elif kind == "rotor":
                ty = getattr(P, "ROTOR_YOKE_T", 0.0)
                if ty > 0:
                    # parallel-flux variant: a full iron yoke in the middle of the
                    # rotor disc; each half (pole + coil) closes its flux through
                    # the yoke and only its own neighbouring gap
                    ym = 0.5 * (y0 + y1)
                    add(0, L, ym - ty / 2, ym + ty / 2, P.MAT_CORE, 1.2, GROUP_ROTOR)
                    for (a0, a1) in ((y0, ym - ty / 2), (ym + ty / 2, y1)):
                        comb(a0, a1, P.N_POLES, self.tau_p, x_rot, self.w_pole, self.wb_pole,
                             P.COIL_W_R, P.COIL_AX_MARGIN_R, P.T_SHOE_R, GROUP_ROTOR, rotor_ct)
                else:
                    comb(y0, y1, P.N_POLES, self.tau_p, x_rot, self.w_pole, self.wb_pole,
                         P.COIL_W_R, P.COIL_AX_MARGIN_R, P.T_SHOE_R, GROUP_ROTOR, rotor_ct)
        return reg

    def _wrap(self, x0, x1):
        L = self.L
        if x1 - x0 >= L - 1e-9:
            return [(0.0, L)]
        a, b = x0 % L, x1 % L
        if abs(a - L) < 1e-9:
            a = 0.0
        if abs(b) < 1e-9:
            b = L
        pieces = [(a, b)] if a < b else [(a, L), (0.0, b)]
        for (p, q) in pieces:
            if q - p < MIN_PIECE:
                raise Sliver()
        return pieces

    # -- build ------------------------------------------------------------
    def build(self, theta_rotor_deg, i_abc=(0, 0, 0), i_field=0.0, pm_on=True):
        """Create the FEMM problem in the currently open FEMM instance.

        Returns the rotor angle actually used (nudged slightly if a block edge
        would otherwise land on the periodic boundary).
        """
        theta = theta_rotor_deg
        for _ in range(20):
            try:
                pieces = []
                for g in self.regions(theta, pm_on):
                    for (a, b) in self._wrap(g["x0"], g["x1"]):
                        pieces.append((a, b, g))
                break
            except Sliver:
                theta += math.degrees(0.11 / self.r)
        else:
            raise RuntimeError("could not place rotor without slivers")

        L = self.L
        # The same edge is often computed by two different expressions (end of
        # one block = start of the next); rounding can leave them 1e-6 mm apart,
        # which the mesher cannot triangulate.  Snap every coordinate to one
        # representative per cluster (tolerance SNAP_TOL) before building nodes.
        snap_x = _snapper([v for (a, b, g) in pieces for v in (a, b)] + [0.0, L])
        snap_y = _snapper([v for (a, b, g) in pieces for v in (g["y0"], g["y1"])])
        pieces = [(snap_x(a), snap_x(b), dict(g, y0=snap_y(g["y0"]), y1=snap_y(g["y1"])))
                  for (a, b, g) in pieces]
        rnd = lambda v: round(v, ROUND)
        nodes = set()
        hedges = {}   # y -> list of (xa, xb)
        vedges = {}   # x -> list of (ya, yb)
        for (a, b, g) in pieces:
            a, b, y0, y1 = rnd(a), rnd(b), rnd(g["y0"]), rnd(g["y1"])
            nodes.update([(a, y0), (b, y0), (a, y1), (b, y1)])
            hedges.setdefault(y0, []).append((a, b))
            hedges.setdefault(y1, []).append((a, b))
            vedges.setdefault(a, []).append((y0, y1))
            vedges.setdefault(b, []).append((y0, y1))

        # split every edge at every node lying on it -> elementary segments
        segs = set()
        by_y, by_x = {}, {}
        for (x, y) in nodes:
            by_y.setdefault(y, []).append(x)
            by_x.setdefault(x, []).append(y)
        for y, edges in hedges.items():
            xs = sorted(by_y[y])
            for (a, b) in edges:
                pts = [x for x in xs if a <= x <= b]
                segs.update(((pts[i], y), (pts[i + 1], y)) for i in range(len(pts) - 1))
        for x, edges in vedges.items():
            ys = sorted(by_x[x])
            for (a, b) in edges:
                pts = [y for y in ys if a <= y <= b]
                segs.update(((x, pts[i]), (x, pts[i + 1])) for i in range(len(pts) - 1))

        femm.newdocument(0)
        femm.mi_probdef(0, "millimeters", "planar", getattr(self, "precision", 1e-8), self.depth, 30)
        for m in {P.MAT_AIR, P.MAT_CORE, back_iron_material(), P.MAT_PM, P.MAT_COIL}:
            c = getattr(P, "PM_CUSTOM", {}).get(m)
            if c:                                   # sintered NdFeB grade not in the FEMM library
                hc = c["br"] / (4e-7 * 3.141592653589793 * c["mu"])
                femm.mi_addmaterial(m, c["mu"], c["mu"], hc, 0, 0.667, 0, 0, 1, 0, 0, 0, 0, 0)
            else:
                femm.mi_getmaterial(m)
        for name, cur in zip("ABCUVW", list(i_abc) + [0.0] * (6 - len(i_abc))):   # U-W: 2nd set (6-phase)
            femm.mi_addcircprop(name, cur / P.PARALLEL_PATHS, 1)
        femm.mi_addcircprop("F", i_field, 1)

        for (x, y) in nodes:
            femm.mi_addnode(x, y)
        for (p, q) in segs:
            femm.mi_addsegment(p[0], p[1], q[0], q[1])

        # boundary conditions: A = 0 outside the back irons, periodic in x
        ymin, ymax = rnd(-self.y_air), rnd(P.L_STACK + self.y_air)
        femm.mi_addboundprop("A0", 0, 0, 0, 0, 0, 0, 0, 0, 0)
        for (p, q) in segs:
            if p[1] == q[1] and p[1] in (ymin, ymax):
                femm.mi_selectsegment(0.5 * (p[0] + q[0]), p[1])
        femm.mi_setsegmentprop("A0", 0, 1, 0, 0)
        femm.mi_clearselected()
        xL = rnd(L)
        left = sorted((p[1], q[1]) for (p, q) in segs if p[0] == q[0] == 0.0)
        right = sorted((p[1], q[1]) for (p, q) in segs if p[0] == q[0] == xL)
        assert left == right, "periodic boundary edges do not match"
        for i, (ya, yb) in enumerate(left):
            name = f"pb{i}"
            femm.mi_addboundprop(name, 0, 0, 0, 0, 0, 0, 0, 0, 4)
            femm.mi_selectsegment(0.0, 0.5 * (ya + yb))
            femm.mi_selectsegment(xL, 0.5 * (ya + yb))
            femm.mi_setsegmentprop(name, 0, 1, 0, 0)
            femm.mi_clearselected()

        # A coil block cut in two by the periodic boundary must keep its current
        # density: each piece gets its own series circuit carrying the share of
        # the current equal to its share of the coil width (same turns).  Giving
        # both pieces the full turns would double that coil side's ampere-turns
        # (a v1-p3 bug: spurious net MMF and back-iron flux at some positions).
        self.split = []
        for (a, b, g) in pieces:
            x, y = 0.5 * (a + b), 0.5 * (g["y0"] + g["y1"])
            circ = g["circ"]
            full = g["x1"] - g["x0"]
            if circ != "<None>" and (b - a) < full - 1e-6:
                assert circ == "F", "a stator coil crosses the periodic boundary"
                circ = f"F_split{len(self.split)}"
                frac = (b - a) / full
                femm.mi_addcircprop(circ, i_field * frac, 1)
                self.split.append((circ, frac))
            femm.mi_addblocklabel(x, y)
            femm.mi_selectlabel(x, y)
            femm.mi_setblockprop(g["mat"], 0, g["mesh"], circ, g["magdir"],
                                 g["group"], g["turns"])
            femm.mi_clearselected()
        return theta

    def build_and_solve(self, theta_rotor_deg, i_abc, i_field, pm_on, path, tries=6):
        """build() + solve(); if FEMM's mesher rejects the geometry (rare, at
        some rotor positions), nudge the rotor by ~0.1 mm and retry.
        Returns the rotor angle actually solved."""
        theta = theta_rotor_deg
        self.precision = 1e-8
        for attempt in range(tries):
            if attempt >= 3:                 # stubborn case: looser solver tolerance
                self.precision = 1e-7
            used = self.build(theta, i_abc, i_field, pm_on)
            try:
                self.solve(path)
                return used
            except Exception as e:                       # noqa: BLE001
                msg = str(e)
                retry = ("Mesher failed" in msg or "Solver returned error" in msg
                         or msg.strip().endswith("FEMM returns:"))
                if not retry or attempt == tries - 1:
                    raise
                theta = used + math.degrees((0.1 + 0.15 * attempt) / self.r)
        return used

    def set_currents(self, i_abc, i_field):
        for name, cur in zip("ABCUVW", list(i_abc) + [0.0] * (6 - len(i_abc))):
            femm.mi_modifycircprop(name, 1, cur / P.PARALLEL_PATHS)
        femm.mi_modifycircprop("F", 1, i_field)
        for name, frac in getattr(self, "split", []):
            femm.mi_modifycircprop(name, 1, i_field * frac)

    # -- solve + post-process ----------------------------------------------
    def solve(self, fem_path):
        femm.mi_saveas(fem_path.replace("\\", "/"))
        femm.mi_analyze(1)
        femm.mi_loadsolution()

    def force_wst(self):
        """Tangential force [N] on the rotor, weighted stress tensor."""
        femm.mo_groupselectblock(GROUP_ROTOR)
        fx = femm.mo_blockintegral(18)
        femm.mo_clearblock()
        return fx

    def force_gaplines(self):
        """Same force from Maxwell-stress line integrals along the 6 mid-gaps."""
        total = 0.0
        for i, (_, y0, y1) in enumerate(self.gaps):
            fx = 0.0
            for frac in GAP_CONTOURS:            # averaged over lines across the gap
                ym = y0 + frac * (y1 - y0)
                n_seg = 1 if not GAP_CONTOUR_STEP else max(1, round(self.L / GAP_CONTOUR_STEP))
                for i_seg in range(n_seg + 1):
                    femm.mo_addcontour(self.L * i_seg / n_seg, ym)
                fx += femm.mo_lineintegral(3)[0] / len(GAP_CONTOURS)  # force below the line
                femm.mo_clearcontour()
            total += fx if i % 2 == 0 else -fx  # rotor is below gaps 1,3,5 / above 2,4,6
        return total

    def flux_linkages(self):
        # FEMM puts every coil of the phase in one series circuit; one parallel
        # path links 1 / PARALLEL_PATHS of that flux
        return [femm.mo_getcircuitproperties(c)[2] / P.PARALLEL_PATHS
                for c in ("ABCUVW" if getattr(P, "SIX_PHASE", False) else "ABC")]

    def field_flux_linkage(self):
        return femm.mo_getcircuitproperties("F")[2]

    def _getb(self, x, y):
        """mo_getb with retries: FEMM occasionally returns an empty point record."""
        for k in range(4):
            try:
                return femm.mo_getb((x + 1e-3 * k) % self.L, y)
            except IndexError:
                continue
        return (0.0, 0.0)

    def b_mag(self, x, y):
        return math.hypot(*self._getb(x, y))

    @staticmethod
    def core_points(xc, y0, y1, w_face, w_body, frac, t, body_rows=(0.08, 0.5, 0.92)):
        """Sample points inside one waisted core: mid-plane of each shoe (of
        thickness t) across the full face width, plus body rows across the body."""
        pts = [(xc + f * w_face * 0.96, ym) for ym in (y0 + 0.5 * t, y1 - 0.5 * t) for f in frac]
        yb0, yb1 = y0 + t, y1 - t
        pts += [(xc + f * w_body * 0.96, yb0 + fy * (yb1 - yb0)) for fy in body_rows for f in frac]
        return pts

    def b_report(self, theta_used, nx=7):
        """Peak |B| [T] sampled inside each iron part and in the gaps."""
        out = {}
        x_rot = self.x_of_angle(theta_used)
        frac = [(i + 0.5) / nx - 0.5 for i in range(nx)]
        # faces = shoe mid-plane (0.5 mm from the gap, includes the corner
        # fringing); body = the waisted middle of the core
        for key, kind, n, pitch, x0, w, wb, t in (
                ("stator_tooth", "stator", P.N_SLOTS, self.tau_s, 0.0, self.w_tooth, self.wb_tooth,
                 P.T_SHOE_S),
                ("rotor_pole", "rotor", P.N_POLES, self.tau_p, x_rot, self.w_pole, self.wb_pole,
                 P.T_SHOE_R)):
            face = body = 0.0
            for _, y0, y1 in P.layers(kind):
                for k in range(n):
                    xc = x0 + (k + 0.5) * pitch
                    for i, (x, y) in enumerate(self.core_points(xc, y0, y1, w, wb, frac, t)):
                        b = self.b_mag(x, y)
                        if i < 2 * len(frac):
                            face = max(face, b)
                        else:
                            body = max(body, b)
            out[key + "_face"], out[key + "_body"] = face, body
            out[key] = max(face, body)
        best = 0.0
        n = 360
        for _, y0, y1 in P.layers("back_iron"):
            for i in range(n):
                for fy in (0.1, 0.3, 0.5, 0.7, 0.9):
                    best = max(best, self.b_mag((i + 0.5) * self.L / n, y0 + fy * (y1 - y0)))
        out["back_iron"] = best
        # lowest flux density along the magnetisation inside the end-ring magnets
        # (demagnetisation margin: should stay well above zero)
        worst = 9.0
        # (Halbach: only the pole-centre pieces are magnetised along z)
        w = (0.3 if getattr(P, "PM_HALBACH", False) else P.PM_ARC_RATIO) * self.tau_p
        for _, y0, y1 in P.layers("pm"):
            for j in range(P.N_POLES):
                xc = x_rot + (j + 0.5) * self.tau_p
                pol = 1.0 if j % 2 == 0 else -1.0
                for f in [(i + 0.5) / 15 - 0.5 for i in range(15)]:
                    for fy in (0.2, 0.5, 0.8):
                        by = self._getb(xc + f * w * 0.97, y0 + fy * (y1 - y0))[1]
                        worst = min(worst, pol * by)
        out["pm_min_B_along_M"] = worst
        best, mean_abs = 0.0, 0.0
        _, y0, y1 = self.gaps[0]
        for i in range(n):
            by = abs(self._getb((i + 0.5) * self.L / n, 0.5 * (y0 + y1))[1])
            best = max(best, by)
            mean_abs += by / n
        out["gap1_peak_By"] = best
        out["gap1_mean_absBy"] = mean_abs
        return out


def open_femm():
    femm.openfemm(1)      # headless


def close_femm():
    femm.closefemm()
