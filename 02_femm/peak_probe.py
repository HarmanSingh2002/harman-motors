"""Fast check of the peak-case flux density (3 slices, 3 rotor positions, as in
axial_v1_check step 5) plus rated torque at 3 positions, for a design and
parameter variants.  Used to fix the rotor-shoe saturation found in the full
a2t check.
Run: MOTOR_DESIGN=a2t python 02_femm/peak_probe.py"""
import cmath
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import femm_model as M  # noqa: E402
import axial_v1_check as AC  # noqa: E402

P = M.P
M.GAP_CONTOUR_STEP = 10.0
BASE = {k: getattr(P, k) for k in dir(P) if k.isupper()}
VARIANTS = [
    ("design as is", {}),
    ("rotor shoes 2.0", dict(T_SHOE_R=2.0, COIL_AX_MARGIN_R=2.0)),
    ("rotor waist 10 %", dict(WAIST_FRAC_R=0.10)),
    ("rotor shoes 2.0 + waist 15 %", dict(T_SHOE_R=2.0, COIL_AX_MARGIN_R=2.0, WAIST_FRAC_R=0.15)),
    ("waist 10 % + magnets 1.40", dict(WAIST_FRAC_R=0.10, PM_T=1.40)),
    ("waist 10 % + stator shoes 1.2", dict(WAIST_FRAC_R=0.10, T_SHOE_S=1.2, COIL_AX_MARGIN_S=1.2)),
]
if len(sys.argv) > 1:
    VARIANTS = [v for v in VARIANTS if v[0] in sys.argv[1:]] or VARIANTS


def main():
    M.open_femm()
    for label, over in VARIANTS:
        for k, v in BASE.items():
            setattr(P, k, v)
        for k, v in over.items():
            setattr(P, k, v)
        P.rederive()
        mach = AC.Machine()
        p = P.POLE_PAIRS
        period = 360.0 / p
        i_f = P.I_FIELD_RATED
        thetas = [period * k / 6 for k in range(6)]
        sv = [AC.space_vector(mach.run(th, (0, 0, 0), i_f, only=[1])["psi"]) for th in thetas[:2]]
        sgn = 1.0 if cmath.phase(sv[1] / sv[0]) > 0 else -1.0
        d0 = cmath.phase(sv[0])

        def cur(th, amp):
            return AC.abc(amp, d0 + sgn * p * math.radians(th) + sgn * math.pi / 2)

        rot = [period * k / 24 for k in (1, 4, 8)]           # = the full check's peak positions
        i_pk = P.I_RATED_RMS * math.sqrt(2)
        t = sum(mach.run(th, cur(th, i_pk), i_f)["torque"] for th in rot) / 3
        worst = {}
        for th in rot:
            r = mach.run(th, cur(th, 2 * i_pk), P.I_FIELD_BOOST, want_b=True)
            for b in r["b"]:
                for k in ("stator_tooth_face", "stator_tooth_body", "rotor_pole_face", "rotor_pole_body",
                          "back_iron"):
                    worst[k] = max(worst.get(k, 0.0), b[k])
        mach.cleanup()
        print(f"{P.DESIGN_TAG} {label:30s} T_rated {t:5.2f} N*m | peak B "
              + " ".join(f"{k.replace('_tooth', '').replace('_pole', '')}={v:.2f}" for k, v in worst.items())
              + f" | max {max(worst.values()):.2f} {'OK' if max(worst.values()) < 1.65 else 'EXCEEDED'}",
              flush=True)
    M.close_femm()


if __name__ == "__main__":
    main()
