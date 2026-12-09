"""
Slow-motion pole-switching / flux animations for the lineup videos (PIL, 1920x1080).
Every function returns a visual f(t, dur) -> image for vidlib.

Colour code (all videos): coil current making a NORTH pole facing the gap = red,
SOUTH = blue, intensity = |current|; magnets N red / S blue (solid); iron grey;
energised flux = orange arrows / lines.  The text "slow motion" states the factor.
"""
import math

from PIL import Image, ImageDraw

from vidlib import BG, H, INK, INK2, W, font

RED, BLUE = (214, 56, 48), (40, 98, 214)
IRON, IRON_D = (150, 156, 166), (95, 100, 110)
COPPER = (196, 128, 60)
FLUX = (240, 140, 20)
PH = {"A": (232, 158, 20), "B": (26, 158, 82), "C": (128, 76, 216)}


def mix(c, a):
    """Blend colour c with white by intensity a (0..1)."""
    a = max(0.0, min(1.0, a))
    return tuple(int(255 - (255 - x) * a) for x in c)


def pole_col(v):
    return mix(RED if v > 0 else BLUE, 0.25 + 0.75 * min(1.0, abs(v)))


def label(d, x, y, text, size=28, col=INK, anchor="la", bold=False):
    d.text((x, y), text, font=font(size, bold), fill=col, anchor=anchor)


def slow_note(d, factor):
    label(d, W - 60, 118, f"slow motion  ×1/{factor:,.0f}", 30, INK2, "ra", True)


# ------------------------------------------------------------------ axial, unrolled
A2S_WINDING = ["C-", "U-", "A+", "V+", "B-", "W-", "C+", "U+", "A-", "V-", "B+", "W+"] * 2
PHASE_ANG = {"A": 0.0, "B": -120.0, "C": -240.0, "U": -30.0, "V": -150.0, "W": -270.0}


def axial_unrolled(n_stator=2, face_magnets=False, field_coils=False, cycle_s=6.0, rpm=1500, title="",
                   pole_pairs=10, show_stages=True):
    """Circumferential direction unrolled left->right, axial direction top->bottom.
    Layers: back iron | end magnets | stator | rotor (| stator | rotor ...) | stator | end magnets | back iron.
    Stator coils carry the 6-phase currents (A2-S winding); rotor poles move right."""
    n_rot = n_stator - 1
    x0, x1 = 120, W - 120
    span = x1 - x0
    n_poles_vis = 6
    pp = span / n_poles_vis                       # rotor pole pitch [px]
    tp = pp * 20 / 24                             # stator tooth pitch [px]
    real_cycle = 60.0 / (rpm * pole_pairs)        # s per electrical cycle
    factor = cycle_s / real_cycle

    def f(t, dur):
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        th_e = 2 * math.pi * t / cycle_s                 # electrical angle
        shift = (th_e / (2 * math.pi)) * 2 * pp          # rotor moves 2 pole pitches per electrical cycle
        layers = [("bi", 22), ("pm", 16)]
        for k in range(n_stator):
            layers.append(("gap", 8))
            layers.append(("st", 96))
            if k < n_rot:
                layers.append(("gap", 8))
                layers.append(("rot", 64))
        layers += [("gap", 8), ("pm", 16), ("bi", 22)]
        total = sum(h for _, h in layers)
        y = 140 + max(0, (720 - total) // 2)
        pole_ys = []
        st_i = 0
        for kind, h in layers:
            if kind == "bi":
                d.rectangle([x0, y, x1, y + h], fill=IRON_D)
            elif kind == "pm":
                for j in range(-1, n_poles_vis + 2):
                    xa = x0 + j * pp + shift % (2 * pp) - 2 * pp + pp * 0.125
                    xb = xa + pp * 0.75
                    xa, xb = max(x0, xa), min(x1, xb)
                    if xb > xa:
                        pol = 1 if (j % 2 == 0) else -1
                        d.rectangle([xa, y, xb, y + h], fill=RED if pol > 0 else BLUE)
            elif kind == "st":
                for k in range(-1, int(span / tp) + 2):
                    xc = x0 + (k + 0.5) * tp
                    w_t = tp * 0.55
                    xa, xb = xc - w_t / 2, xc + w_t / 2
                    if xb < x0 or xa > x1:
                        continue
                    wd = A2S_WINDING[k % 24]
                    ph, sg = wd[0], (1 if wd[1] == "+" else -1)
                    i = math.cos(th_e + math.radians(PHASE_ANG[ph])) * sg
                    d.rectangle([max(x0, xa - tp * 0.16), y + 14, min(x1, xb + tp * 0.16), y + h - 14],
                                fill=pole_col(i))
                    d.rectangle([max(x0, xa), y, min(x1, xb), y + h], fill=IRON)
                    if k >= 0 and xc < x1 - 20:
                        label(d, xc, y + h / 2 - 12, ph, 22, (255, 255, 255), "ma", True)
                st_i += 1
                label(d, x0 - 20, y + h / 2 - 14, f"S{st_i}", 26, INK2, "ra", True)
            elif kind == "rot":
                for j in range(-1, n_poles_vis + 2):
                    xa = x0 + j * pp + shift % (2 * pp) - 2 * pp + pp * 0.15
                    xb = xa + pp * 0.7
                    pol = 1 if (j % 2 == 0) else -1
                    xa_c, xb_c = max(x0, xa), min(x1, xb)
                    if xb_c <= xa_c:
                        continue
                    if field_coils:
                        d.rectangle([max(x0, xa - pp * 0.12), y + 10, min(x1, xb + pp * 0.12), y + h - 10],
                                    fill=COPPER)
                    d.rectangle([xa_c, y, xb_c, y + h], fill=IRON)
                    if face_magnets:
                        col = RED if pol > 0 else BLUE
                        d.rectangle([xa_c, y, xb_c, y + 9], fill=col)
                        d.rectangle([xa_c, y + h - 9, xb_c, y + h], fill=col)
                    pole_ys.append(((xa + xb) / 2, pol))
                label(d, x0 - 20, y + h / 2 - 14, "R", 26, INK2, "ra", True)
            y += h
        y_end = y
        # flux arrows straight through the whole stack at every magnet pole (series path)
        for j in range(-1, n_poles_vis + 2):
            xc = x0 + j * pp + shift % (2 * pp) - 2 * pp + pp * 0.5
            if x0 + 20 < xc < x1 - 20:
                pol = 1 if (j % 2 == 0) else -1
                ya, yb = (140 + max(0, (720 - total) // 2) + 10, y_end - 10)
                if pol < 0:
                    ya, yb = yb, ya
                d.line([xc, ya, xc, yb], fill=FLUX, width=5)
                s = 1 if yb > ya else -1
                d.polygon([(xc - 13, yb - s * 22), (xc + 13, yb - s * 22), (xc, yb)], fill=FLUX)
        # legend
        ly = y_end + 30
        d.rectangle([x0, ly, x0 + 34, ly + 26], fill=RED)
        label(d, x0 + 46, ly - 2, "N (coil current / magnet)", 26)
        d.rectangle([x0 + 420, ly, x0 + 454, ly + 26], fill=BLUE)
        label(d, x0 + 466, ly - 2, "S", 26)
        d.line([x0 + 560, ly + 13, x0 + 620, ly + 13], fill=FLUX, width=5)
        label(d, x0 + 634, ly - 2, "flux, straight through every stage", 26)
        label(d, x0, ly + 44, title or f"{n_stator} stators + {n_rot} rotor disc(s), unrolled: "
              "coil colours rotate with the rotor (6-phase switching)", 26, INK2)
        slow_note(d, factor)
        return im
    return f


# ------------------------------------------------------------------ radial SRM 12/8
def srm_radial(cycle_s=6.0, rpm=1500):
    cx, cy = W // 2 - 260, 560
    R_so, R_si, R_ro, R_rc = 400, 225, 219, 165
    real = 60.0 / (rpm * 8)            # one stroke-cycle (rotor pitch 45 deg) = 3 strokes
    factor = cycle_s / real

    def f(t, dur):
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        th = 45.0 * t / cycle_s                       # rotor advances one rotor pitch per cycle
        # phase sequence: phase A poles at 0/90/180/270; energise the phase whose rotor pole is approaching
        stroke = (th % 45.0) / 15.0
        order = ["A", "C", "B"]                       # rotor turning +: next phase to align
        active = order[int(stroke) % 3]
        d.ellipse([cx - R_so, cy - R_so, cx + R_so, cy + R_so], fill=IRON_D)
        d.ellipse([cx - R_si - 90, cy - R_si - 90, cx + R_si + 90, cy + R_si + 90], fill=BG)
        for k in range(12):
            a = k * 30.0
            ph = "ABC"[k % 3]
            pol = 1 if (k // 3) % 2 == 0 else -1
            on = ph == active
            pts = [(cx + r * math.cos(math.radians(a + s * 7.5)), cy - r * math.sin(math.radians(a + s * 7.5)))
                   for r, s in ((R_si, -1), (R_si + 95, -1), (R_si + 95, 1), (R_si, 1))]
            # coil around the pole
            cpts = [(cx + r * math.cos(math.radians(a + s * 13)), cy - r * math.sin(math.radians(a + s * 13)))
                    for r, s in ((R_si + 15, -1), (R_si + 80, -1), (R_si + 80, 1), (R_si + 15, 1))]
            d.polygon(cpts, fill=pole_col(pol) if on else mix(PH[ph], 0.35))
            d.polygon(pts, fill=IRON)
            tx, ty = cx + (R_si + 125) * math.cos(math.radians(a)), cy - (R_si + 125) * math.sin(math.radians(a))
            label(d, tx, ty - 14, ph, 26, (255, 255, 255), "ma", True)
        d.ellipse([cx - R_rc, cy - R_rc, cx + R_rc, cy + R_rc], fill=IRON)
        for j in range(8):
            a = th + j * 45.0
            pts = [(cx + r * math.cos(math.radians(a + s * 8.25)), cy - r * math.sin(math.radians(a + s * 8.25)))
                   for r, s in ((R_rc - 5, -1), (R_ro, -1), (R_ro, 1), (R_rc - 5, 1))]
            d.polygon(pts, fill=IRON)
        d.ellipse([cx - 60, cy - 60, cx + 60, cy + 60], fill=(200, 203, 208))
        # flux loops of the active phase: pole -> rotor -> neighbouring pole of the same phase
        base = {"A": 0.0, "B": 30.0, "C": 60.0}[active]
        for q in range(4):
            a0 = base + q * 90.0
            a1 = a0 + 90.0
            pts = []
            for s in range(21):
                u = s / 20
                a = a0 + (a1 - a0) * u
                r = (R_si + 60) - (R_si + 60 - 110) * math.sin(math.pi * u)
                pts.append((cx + r * math.cos(math.radians(a)), cy - r * math.sin(math.radians(a))))
            d.line(pts, fill=FLUX, width=6)
        x = cx + R_so + 90
        label(d, x, 250, "Switched reluctance: no magnets", 40, INK, bold=True)
        for i, ln in enumerate(["One phase at a time pulls the nearest rotor",
                                "teeth into line (minimum reluctance).",
                                "Before alignment it switches off and the",
                                "next phase takes over: A → C → B …",
                                f"Now energised: phase {active}"]):
            label(d, x, 320 + 46 * i, ln, 32, PH[active] if i == 4 else INK, bold=i == 4)
        slow_note(d, factor)
        return im
    return f


# ------------------------------------------------------------------ radial SynRM
def synrm_radial(cycle_s=6.0, rpm=1500, gamma=60.0):
    cx, cy = W // 2 - 260, 560
    R_so, R_si, R_ro = 400, 255, 248
    real = 60.0 / (rpm * 2)
    factor = cycle_s / real
    bar = [((100, 125), 34.0, 4.0), ((150, 172), 24.0, 3.5), ((198, 218), 14.0, 3.0)]

    def sector(r0, r1, a0, a1, n=12):
        pts = [(cx + r1 * math.cos(math.radians(a0 + (a1 - a0) * s / n)),
                cy - r1 * math.sin(math.radians(a0 + (a1 - a0) * s / n))) for s in range(n + 1)]
        pts += [(cx + r0 * math.cos(math.radians(a1 - (a1 - a0) * s / n)),
                 cy - r0 * math.sin(math.radians(a1 - (a1 - a0) * s / n))) for s in range(n + 1)]
        return pts

    def f(t, dur):
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        th_e = 360.0 * t / cycle_s
        th_m = th_e / 2
        d.ellipse([cx - R_so, cy - R_so, cx + R_so, cy + R_so], fill=IRON_D)
        d.ellipse([cx - R_si - 110, cy - R_si - 110, cx + R_si + 110, cy + R_si + 110], fill=IRON)
        for s in range(36):
            a = s * 10.0 + 5.0
            # stator current distribution (sinusoidal, rotating): leads the rotor d axis by gamma
            i = math.sin(math.radians(2 * (a - th_m) - gamma))
            d.polygon(sector(R_si + 12, R_si + 95, a - 3.0, a + 3.0, 3), fill=pole_col(i))
        d.ellipse([cx - R_si, cy - R_si, cx + R_si, cy + R_si], fill=BG)
        d.ellipse([cx - R_ro, cy - R_ro, cx + R_ro, cy + R_ro], fill=IRON)
        for k in range(4):
            q = th_m + 45.0 + k * 90.0
            for (rb, half, leg) in bar:
                d.polygon(sector(rb[0], rb[1], q - half - leg, q + half + leg), fill=BG)
                d.polygon(sector(rb[1] - 1, R_ro - 6, q - half - leg, q - half, 4), fill=BG)
                d.polygon(sector(rb[1] - 1, R_ro - 6, q + half, q + half + leg, 4), fill=BG)
        d.ellipse([cx - 60, cy - 60, cx + 60, cy + 60], fill=(200, 203, 208))
        for k, (a, col, txt) in enumerate(((th_m, INK, "d"), (th_m + gamma / 2, FLUX, "field"))):
            ex, ey = cx + 330 * math.cos(math.radians(a)), cy - 330 * math.sin(math.radians(a))
            d.line([cx, cy, ex, ey], fill=col, width=7)
            label(d, ex + 12, ey - 16, txt, 28, col, bold=True)
        x = cx + R_so + 90
        label(d, x, 250, "Synchronous reluctance: no magnets", 40, INK, bold=True)
        for i, ln in enumerate(["A sine-wave rotating field (same 3-phase",
                                "FOC inverter as A2-S) pulls the rotor's",
                                "easy iron path (d axis) along with it.",
                                "Air barriers block the cross path (q axis),",
                                "so the rotor follows the field without slip."]):
            label(d, x, 320 + 46 * i, ln, 32)
        slow_note(d, factor)
        return im
    return f


# ------------------------------------------------------------------ 3E: one layer of C-cores
def layer_3e(ns, nr, cycle_s=6.0, rpm=1500, cx=None, cy=560, R=300, name=""):
    real = 60.0 / (rpm * nr)
    factor = cycle_s / real

    def draw(d, t):
        c = cx if cx is not None else W // 2
        th = (360.0 / nr) * t / cycle_s
        stroke = ((th % (360.0 / nr)) / (360.0 / nr)) * 3
        active = ["A", "C", "B"][int(stroke) % 3]
        for j in range(nr):
            a = th + j * 360.0 / nr
            w = 0.42 * 360.0 / nr / 2
            pts = [(c + r * math.cos(math.radians(a + s * w)), cy - r * math.sin(math.radians(a + s * w)))
                   for r, s in ((R + 34, -1), (R + 58, -1), (R + 58, 1), (R + 34, 1))]
            d.polygon(pts, fill=IRON_D)
        for k in range(ns):
            a = k * 360.0 / ns
            ph = "BAC"[k % 3]
            w = 0.5 * 360.0 / ns / 2
            on = ph == active
            pts = [(c + r * math.cos(math.radians(a + s * w)), cy - r * math.sin(math.radians(a + s * w)))
                   for r, s in ((R - 40, -1), (R + 28, -1), (R + 28, 1), (R - 40, 1))]
            d.polygon(pts, fill=IRON)
            cp = [(c + r * math.cos(math.radians(a + s * w * 0.8)), cy - r * math.sin(math.radians(a + s * w * 0.8)))
                  for r, s in ((R - 30, -1), (R + 10, -1), (R + 10, 1), (R - 30, 1))]
            d.polygon(cp, fill=pole_col(1) if on else mix(PH[ph], 0.35))
        label(d, c, cy - 30, name, 34, INK, "ma", True)
        label(d, c, cy + 14, f"phase {active} on", 28, PH[active], "ma", True)
        return factor

    def f(t, dur):
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        fac = draw(d, t)
        slow_note(d, fac)
        return im
    f.draw = draw
    return f


def two_layers_3e(cycle_s=6.0):
    a = layer_3e(12, 8, cycle_s, cx=W // 4 + 40, R=270, name="FEW 12/8")
    b = layer_3e(24, 16, cycle_s, cx=3 * W // 4 - 40, R=270, name="MANY 24/16")

    def f(t, dur):
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        a.draw(d, t)
        fac = b.draw(d, t)
        label(d, W // 2, 130, "one layer: separate C-core electromagnets (own coils), iron flaps wrap each core",
              30, INK2, "ma")
        slow_note(d, fac)
        return im
    return f


# ------------------------------------------------------------------ 3R: three rings
def rings_3r(cycle_s=6.0, rpm=1500, nf=24):
    real = 60.0 / (rpm * nf)
    factor = cycle_s / real

    def f(t, dur):
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        th = (360.0 / nf) * t / cycle_s
        stroke = ((th % (360.0 / nf)) / (360.0 / nf)) * 3
        active = "ABC"[int(stroke) % 3]
        for k, ph in enumerate("ABC"):
            c, cy, R = 360 + k * 600, 520, 210
            on = ph == active
            d.ellipse([c - R - 14, cy - R - 14, c + R + 14, cy + R + 14], outline=pole_col(1) if on else mix(PH[ph], 0.4),
                      width=22)
            for j in range(nf):
                a = th + j * 360.0 / nf + k * (360.0 / nf / 3)
                w = 0.4 * 360.0 / nf / 2
                pts = [(c + r * math.cos(math.radians(a + s * w)), cy - r * math.sin(math.radians(a + s * w)))
                       for r, s in ((R + 30, -1), (R + 56, -1), (R + 56, 1), (R + 30, 1))]
                d.polygon(pts, fill=IRON_D)
            for j in range(nf):
                a = j * 360.0 / nf
                w = 0.45 * 360.0 / nf / 2
                pts = [(c + r * math.cos(math.radians(a + s * w)), cy - r * math.sin(math.radians(a + s * w)))
                       for r, s in ((R - 30, -1), (R + 26, -1), (R + 26, 1), (R - 30, 1))]
                d.polygon(pts, fill=IRON)
            if on:                                     # leakage: flux circling the ring coil outside the cores
                for rr in (R - 60, R - 85):
                    d.ellipse([c - rr, cy - rr, c + rr, cy + rr], outline=mix(FLUX, 0.5), width=3)
            label(d, c, cy - 20, f"ring {ph}", 34, INK, "ma", True)
            label(d, c, cy + 22, "ON" if on else "off", 28, PH[ph] if on else INK2, "ma", True)
        label(d, W // 2, 130, "3R: one ring coil per phase, three rings in a row; iron flaps wrap the cores; "
              "faint rings = leakage flux", 30, INK2, "ma")
        slow_note(d, factor)
        return im
    return f


# ------------------------------------------------------------------ leakage explainer
def leakage(ratio_bad=(1.2, 1.5), ratio_good=(5.0, 8.0)):
    def f(t, dur):
        im = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(im)
        a = min(1.0, t / 3.0)
        label(d, W // 2, 140, "Torque comes from the CHANGE of flux between unaligned and aligned", 38, INK, "ma", True)
        for k, (name, (lo, hi), col) in enumerate((("3R / 3E (ring & C-core leakage)", ratio_bad, RED),
                                                   ("radial 12/8 SRM, 0.3 mm gap", ratio_good, (26, 150, 80)))):
            y = 300 + k * 260
            label(d, 140, y, name, 34, INK, bold=True)
            un = 300
            al = un * (0.5 * (lo + hi)) * a if k == 1 else un * (0.5 * (lo + hi))
            al = min(al, 1500)
            d.rectangle([140, y + 60, 140 + un, y + 110], fill=mix(INK2, 0.6))
            label(d, 150, y + 70, "unaligned", 26, (255, 255, 255))
            d.rectangle([140, y + 125, 140 + al, y + 175], fill=col)
            label(d, 150, y + 135, f"aligned  (ratio {lo:.1f}–{hi:.1f})" if hi - lo > 0.05 else f"aligned  (ratio {lo:.1f})",
                  26, (255, 255, 255))
        label(d, 140, 790, "Low ratio -> small useful flux swing per stroke, big leakage current -> lower torque per kg,",
              30, INK2)
        label(d, 140, 830, "pulsing torque (the swing comes in short bursts) and more copper loss per N·m.", 30, INK2)
        return im
    return f
