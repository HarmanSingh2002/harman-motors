"""
2D FEMM model of the radial Harman motor (sketch 1), full 360 deg r-theta
cross-section, built from 01_specs/params_radial.py (planar, depth = active
length).  The geometry is a stack of annuli; each annulus is cut into polar
sectors (teeth, coils, magnets, air).  Rotor parts (group 1) are drawn at the
rotor angle, so every rotor position is a fresh build.

Rotor (group 1): Halbach ring, rotor poles + field coils, outer magnets,
outer back iron.  Stator (group 2): teeth + coils.
"""
import cmath
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
import params_radial as R  # noqa: E402
import femm  # noqa: E402

ROTOR, STATOR = 1, 2
ANG_TOL = 1e-6        # deg, angles closer than this are the same node
MIN_ARC = 0.02        # deg, smallest arc we accept (else nudge the rotor)
ARC_SEG = 1.0         # deg, FEMM arc discretisation


def r_out_air():
    """Outer boundary radius (follows the current design)."""
    return R.R_BI_O + 12.0


class TinyArc(Exception):
    pass


def _norm(a):
    a = a % 360.0
    return 0.0 if abs(a - 360.0) < ANG_TOL else a


class Model:
    """Annulus/sector description of the machine at one rotor angle."""

    def __init__(self):
        p = R.N_POLES
        self.pole_pitch = 360.0 / p
        self.slot_pitch = 360.0 / R.N_SLOTS

    # -- sector lists: (a0, a1, mat, mesh, group, circ, turns, magdir) -------
    @staticmethod
    def _fill(items, start):
        """Sort sectors and fill the gaps with air so they cover 360 deg."""
        items = sorted(items, key=lambda t: t[0])
        out, a = [], start
        for it in items:
            if it[0] > a + ANG_TOL:
                out.append((a, it[0], R.MAT_AIR, 1.0, 0, "<None>", 0, 0))
            out.append(it)
            a = it[1]
        if start + 360.0 > a + ANG_TOL:
            out.append((a, start + 360.0, R.MAT_AIR, 1.0, 0, "<None>", 0, 0))
        return out

    def annuli(self, theta, pm_on=True):
        """[(r0, r1, sectors | None, mat, mesh, group, magdir_full)] for the whole machine."""
        pp = R.POLE_PAIRS
        pole, slot = self.pole_pitch, self.slot_pitch
        out = []
        # inner disk: hub + shaft (non-magnetic)
        out.append((0.0, R.R_HAL_I, None, R.MAT_AIR, 3.0, 0))
        # item 4: Halbach ring, 4 segments per pole, external-field pattern
        nseg = R.N_POLES * R.HALBACH_SEGMENTS
        w = 360.0 / nseg
        items = []
        for k in range(nseg):
            c = theta + k * w
            mdir = theta + (1 - pp) * (c - theta)     # external Halbach: (1 - p) phi
            items.append((c - w / 2, c + w / 2, R.MAT_PM if pm_on else R.MAT_AIR, 0.6, ROTOR,
                          "<None>", 0, mdir % 360.0))
        out.append((R.R_HAL_I, R.R_HAL_O, items, None, None, None))
        out.append((R.R_HAL_O, R.R_ST_I, None, R.MAT_AIR, 0.25, 0))           # gap 1
        # items 3/5: stator teeth with shoes and coils
        tooth, shoe, coil = R.slot_angles_s()
        t = R.T_SHOE_S
        rows = [(R.R_ST_I, R.R_ST_I + t, "shoe"), (R.R_ST_I + t, R.R_ST_O - t, "coil"),
                (R.R_ST_O - t, R.R_ST_O, "shoe")]
        for r0, r1, kind in rows:
            items = []
            for k in range(R.N_SLOTS):
                c = (k + 0.5) * slot
                if kind == "shoe":
                    items.append((c - shoe / 2, c + shoe / 2, R.MAT_CORE, 0.4, STATOR, "<None>", 0, 0))
                else:
                    ph, sg = R.WINDING_SEQ[k][0], (1 if R.WINDING_SEQ[k][1] == "+" else -1)
                    items += [(c - tooth / 2 - coil, c - tooth / 2, R.MAT_COIL, 1.0, STATOR, ph,
                               sg * R.N_TURNS_S, 0),
                              (c - tooth / 2, c + tooth / 2, R.MAT_CORE, 0.9, STATOR, "<None>", 0, 0),
                              (c + tooth / 2, c + tooth / 2 + coil, R.MAT_COIL, 1.0, STATOR, ph,
                               -sg * R.N_TURNS_S, 0)]
            out.append((r0, r1, items, None, None, None))
        out.append((R.R_ST_O, R.R_RE_I, None, R.MAT_AIR, 0.25, 0))           # gap 2
        # items 2/6: rotor poles with field coils
        pole_w, shoe_r, coil_r = R.slot_angles_r()
        t = R.T_SHOE_R
        rows = [(R.R_RE_I, R.R_RE_I + t, "shoe"), (R.R_RE_I + t, R.R_RE_O - t, "coil"),
                (R.R_RE_O - t, R.R_RE_O, "shoe")]
        for r0, r1, kind in rows:
            items = []
            for j in range(R.N_POLES):
                c = theta + j * pole
                # field-coil polarity chosen so a positive field current AIDS the
                # magnets of pole j (checked: + field raises the flux linkage)
                sg = -1 if j % 2 == 0 else 1
                if kind == "shoe":
                    items.append((c - shoe_r / 2, c + shoe_r / 2, R.MAT_CORE, 0.4, ROTOR, "<None>", 0, 0))
                else:
                    items += [(c - pole_w / 2 - coil_r, c - pole_w / 2, R.MAT_COIL, 1.0, ROTOR, "F",
                               sg * R.N_TURNS_F, 0),
                              (c - pole_w / 2, c + pole_w / 2, R.MAT_CORE, 0.9, ROTOR, "<None>", 0, 0),
                              (c + pole_w / 2, c + pole_w / 2 + coil_r, R.MAT_COIL, 1.0, ROTOR, "F",
                               -sg * R.N_TURNS_F, 0)]
            out.append((r0, r1, items, None, None, None))
        # items 1/7: outer magnets, radially magnetised, PM_SEGMENTS pieces per pole
        items = []
        arc = R.PM_ARC_RATIO * pole
        n = R.PM_SEGMENTS
        for j in range(R.N_POLES):
            c = theta + j * pole
            for s in range(n):
                a0 = c - arc / 2 + s * arc / n
                cc = a0 + arc / (2 * n)
                mdir = cc if j % 2 == 0 else cc + 180.0
                items.append((a0, a0 + arc / n, R.MAT_PM if pm_on else R.MAT_AIR, 0.6, ROTOR,
                              "<None>", 0, mdir % 360.0))
        if getattr(R, "OUTER_HALBACH", False):
            # internal-field Halbach ring ((1 + p) phi): strong side faces the rotor
            # poles, flux returns inside the ring -> no outer back iron needed
            nseg = R.N_POLES * R.HALBACH_SEGMENTS
            w = 360.0 / nseg
            items = []
            for k in range(nseg):
                c = theta + k * w
                mdir = theta + (1 + pp) * (c - theta)
                items.append((c - w / 2, c + w / 2, R.MAT_PM if pm_on else R.MAT_AIR, 0.6, ROTOR,
                              "<None>", 0, mdir % 360.0))
        if R.T_PM_OUT > 0:                       # (0: no outer magnets -- poles sit on the back iron)
            out.append((R.R_PM_I, R.R_PM_O, items, None, None, None))
        if R.T_BACK_IRON > 0:
            out.append((R.R_BI_I, R.R_BI_O, None, R.MAT_CORE, 1.2, ROTOR))        # back iron
        out.append((R.R_BI_O, r_out_air(), None, R.MAT_AIR, 3.0, 0))
        return out

    # -- FEMM build ---------------------------------------------------------
    def build(self, theta, i_abc, i_field, pm_on=True):
        ann = self.annuli(theta, pm_on)
        circles = {}                       # radius -> set of node angles

        def add_angle(r, a):
            if r <= 0:
                return
            circles.setdefault(r, set()).add(round(_norm(a), 6))

        sectors = []                       # (r0, r1, a0, a1, props)
        for (r0, r1, items, mat, mesh, group) in ann:
            if items is None:
                add_angle(r0, 0.0) if r0 > 0 else None
                add_angle(r1, 0.0)
                sectors.append((r0, r1, None, None, (mat, mesh, group, "<None>", 0, 0)))
                continue
            for (a0, a1, m, ms, g, circ, turns, mdir) in self._fill(items, items[0][0] if items else 0.0):
                for rr in (r0, r1):
                    add_angle(rr, a0)
                    add_angle(rr, a1)
                sectors.append((r0, r1, a0, a1, (m, ms, g, circ, turns, mdir)))
        # every circle needs >= 2 nodes for arcs; check tiny arcs
        for r, angs in circles.items():
            if len(angs) < 2:
                angs.add(round(_norm(min(angs) + 180.0), 6))
            sa = sorted(angs)
            gaps = [b - a for a, b in zip(sa, sa[1:])] + [sa[0] + 360.0 - sa[-1]]
            if min(gaps) < MIN_ARC:
                raise TinyArc()

        femm.newdocument(0)
        femm.mi_probdef(0, "millimeters", "planar", 1e-8, R.L_ACTIVE, 30)
        for m in (R.MAT_AIR, R.MAT_CORE, R.MAT_PM, R.MAT_COIL):
            femm.mi_getmaterial(m)
        for name, cur in zip("ABC", i_abc):
            femm.mi_addcircprop(name, cur / R.PARALLEL_PATHS, 1)
        femm.mi_addcircprop("F", i_field, 1)

        pt = lambda r, a: (r * math.cos(math.radians(a)), r * math.sin(math.radians(a)))
        for r, angs in circles.items():
            for a in angs:
                femm.mi_addnode(*pt(r, a))
        for r, angs in circles.items():
            sa = sorted(angs)
            for i, a in enumerate(sa):
                b = sa[(i + 1) % len(sa)]
                span = (b - a) % 360.0 or 360.0
                femm.mi_addarc(*pt(r, a), *pt(r, b), span, min(ARC_SEG, span / 2))
        # radial segments at sector edges
        done = set()
        for (r0, r1, a0, a1, _) in sectors:
            if a0 is None:
                continue
            for a in (a0, a1):
                key = (r0, r1, round(_norm(a), 6))
                if key in done:
                    continue
                done.add(key)
                femm.mi_addsegment(*pt(r0, a), *pt(r1, a))
        # outer boundary A = 0
        femm.mi_addboundprop("A0", 0, 0, 0, 0, 0, 0, 0, 0, 0)
        r_out = r_out_air()
        for a in sorted(circles[r_out]):
            femm.mi_selectarcsegment(*pt(r_out, a + 1.0))
        femm.mi_setarcsegmentprop(ARC_SEG, "A0", 0, 0)
        femm.mi_clearselected()
        # block labels
        for (r0, r1, a0, a1, (m, ms, g, circ, turns, mdir)) in sectors:
            rm = 0.5 * (r0 + r1) if r0 > 0 else 0.5 * r1
            am = 0.5 * (a0 + a1) if a0 is not None else 0.5
            x, y = pt(rm, am)
            femm.mi_addblocklabel(x, y)
            femm.mi_selectlabel(x, y)
            femm.mi_setblockprop(m, 0, ms, circ, mdir, g, turns)
            femm.mi_clearselected()
        return theta

    def build_and_solve(self, theta, i_abc, i_field, pm_on, path, tries=8):
        """Build + solve; nudge the rotor (~0.05 deg) on tiny arcs or mesher failure."""
        th = theta
        for attempt in range(tries):
            try:
                self.build(th, i_abc, i_field, pm_on)
                femm.mi_saveas(path.replace("\\", "/"))
                femm.mi_analyze(1)
                femm.mi_loadsolution()
                return th
            except TinyArc:
                pass
            except Exception as e:                       # noqa: BLE001
                retry = "Mesher failed" in str(e) or "Solver returned error" in str(e)
                if not retry or attempt == tries - 1:
                    raise
            th += 0.05
        raise RuntimeError("could not build a meshable model")

    # -- post-processing ----------------------------------------------------
    @staticmethod
    def torque():
        femm.mo_groupselectblock(ROTOR)
        t = femm.mo_blockintegral(22)          # weighted stress tensor torque [N*m]
        femm.mo_clearblock()
        return t

    @staticmethod
    def flux_linkages():
        return [femm.mo_getcircuitproperties(c)[2] / R.PARALLEL_PATHS for c in "ABC"]

    @staticmethod
    def b_at(r, a):
        x, y = r * math.cos(math.radians(a)), r * math.sin(math.radians(a))
        bx, by = femm.mo_getb(x, y)
        return bx, by

    def b_report(self, theta):
        """Peak |B| in each iron part (faces / bodies), min B along M in magnets."""
        out = {}
        tooth, shoe, coil = R.slot_angles_s()
        best = dict(stator_face=0.0, stator_body=0.0, rotor_face=0.0, rotor_body=0.0,
                    back_iron=0.0)
        fr = [(i + 0.5) / 7 - 0.5 for i in range(7)]
        for k in range(R.N_SLOTS):
            c = (k + 0.5) * self.slot_pitch
            for r in (R.R_ST_I + 0.5 * R.T_SHOE_S, R.R_ST_O - 0.5 * R.T_SHOE_S):
                for f in fr:
                    best["stator_face"] = max(best["stator_face"], abs(complex(*self.b_at(r, c + f * shoe * 0.96))))
            for q in (0.1, 0.5, 0.9):
                r = R.R_ST_I + R.T_SHOE_S + q * (R.T_STATOR - 2 * R.T_SHOE_S)
                for f in fr:
                    best["stator_body"] = max(best["stator_body"], abs(complex(*self.b_at(r, c + f * tooth * 0.96))))
        pole_w, shoe_r, _ = R.slot_angles_r()
        for j in range(R.N_POLES):
            c = theta + j * self.pole_pitch
            for r in (R.R_RE_I + 0.5 * R.T_SHOE_R, R.R_RE_O - 0.5 * R.T_SHOE_R):
                for f in fr:
                    best["rotor_face"] = max(best["rotor_face"], abs(complex(*self.b_at(r, c + f * shoe_r * 0.96))))
            for q in (0.2, 0.5, 0.8):
                r = R.R_RE_I + R.T_SHOE_R + q * (R.T_ROTOR_EM - 2 * R.T_SHOE_R)
                for f in fr:
                    best["rotor_body"] = max(best["rotor_body"], abs(complex(*self.b_at(r, c + f * pole_w * 0.96))))
        for i in range(360 if R.T_BACK_IRON > 0 else 0):
            for q in (0.15, 0.5, 0.85):
                r = R.R_BI_I + q * R.T_BACK_IRON
                best["back_iron"] = max(best["back_iron"], abs(complex(*self.b_at(r, i + 0.5))))
        out.update(best)
        # demagnetisation margin: lowest B component along M
        worst = 9.0
        nseg = R.N_POLES * R.HALBACH_SEGMENTS
        w = 360.0 / nseg
        for k in range(nseg):
            c = theta + k * w
            mdir = math.radians(theta + (1 - R.POLE_PAIRS) * (c - theta))
            for q in (0.2, 0.5, 0.8):
                bx, by = self.b_at(R.R_HAL_I + q * R.T_HALBACH, c)
                worst = min(worst, bx * math.cos(mdir) + by * math.sin(mdir))
        out["halbach_min_B_along_M"] = worst
        worst = 9.0 if R.T_PM_OUT > 0 else 0.0
        for j in range(R.N_POLES if R.T_PM_OUT > 0 else 0):
            c = theta + j * self.pole_pitch
            sg = 1 if j % 2 == 0 else -1
            for f in ((0.0,) if getattr(R, "OUTER_HALBACH", False) else (-0.35, 0.0, 0.35)):
                a = c + f * R.PM_ARC_RATIO * self.pole_pitch
                bx, by = self.b_at(0.5 * (R.R_PM_I + R.R_PM_O), a)
                br = bx * math.cos(math.radians(a)) + by * math.sin(math.radians(a))
                worst = min(worst, sg * br)
        out["outer_pm_min_B_along_M"] = worst
        g = 0.0
        for i in range(720):
            bx, by = self.b_at(0.5 * (R.R_HAL_O + R.R_ST_I), i * 0.5)
            g = max(g, abs(complex(bx, by)))
        out["gap1_peak"] = g
        return out


def open_femm():
    femm.openfemm(1)


def close_femm():
    femm.closefemm()
