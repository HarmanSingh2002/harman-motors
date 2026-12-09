"""
Pass 7: "wing" findings from the air-core coil study applied to the 5 Pass 6
designs (01_specs/designs.py).

Air-core study findings (14/12 > 8/6 > 7/9 > 10/8-gapped per watt; "fewer,
fatter" 12/10 best in its finger trade-off; copper weighted outward) mapped to
the iron-core Harman machines:
  W0 base       design as built (re-evaluated with this sweep's method)
  W1 more/thin  more, thinner wings: 27 slots / 24 poles, thinner coils
  W2 fewer/fat  fewer, fatter wings: 18 slots / 16 poles, fatter coils
  W3 outward    copper weighted outward: active band moved 4 mm out (inner)
                / 3 mm out (outer), same slot/pole count
(finger-shaped teeth are already built in: parallel-sided slots make every
tooth narrow at the shaft and wider outward; finger-shaped coil BUNDLES are
not possible with a constant wire count, and gapped wings lower the fill.)

For every variant the inner radius is raised until the teeth / poles are
buildable (stator tooth >= 3.5 mm, rotor pole face >= 5 mm, body >= 3.5 mm).
3 radial slices (the 2-slice sweep missed the inner edge in Pass 6).
Reports N*m/kg and N*m per W of copper heat (stator + field), the air-core
study's metric.
Run: python 02_femm/sweep/wing_sweep.py [ids...]
"""
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402
import gen_axial  # noqa: E402
import gen_radial  # noqa: E402
import femm  # noqa: E402

_spec = importlib.util.spec_from_file_location("designs", os.path.join(HERE, "..", "..", "01_specs", "designs.py"))
D = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(D)
P = gen_axial.P
OUT = os.path.join(os.path.dirname(HERE), "wing_sweep.json")

WINGS = {   # variant -> (slots, poles, stator coil, rotor coil)
    "W1": (27, 24, 3.5, 3.5),
    "W2": (18, 16, 5.0, 5.5),
}


def buildable_r_in(over):
    """Smallest R_CORE_I (0.5 mm steps, >= the design's) with buildable cores."""
    n_s, n_p = over["N_SLOTS"], over["N_POLES"]
    sw_s, sw_r = 2 * over["COIL_W_S"] + P.SLOT_WEB, 2 * over["COIL_W_R"] + P.SLOT_WEB
    waist = over.get("WAIST_FRAC_R", 0.10)
    r = over.get("R_CORE_I", P.R_CORE_I)
    while True:
        w_t, w_p = P.core_arc_width(r, n_s, sw_s), P.core_arc_width(r, n_p, sw_r)
        if w_t > 3.5 and w_p > 5.0 and w_p * (1 - waist) > 3.5:
            return r
        r += 0.5


def axial_cases():
    out = []
    for tag, d in D.DESIGNS.items():
        base = dict(d["params"], N_FEMM_SLICES=3)
        base.setdefault("N_SLOTS", 24)
        base.setdefault("N_POLES", 20)
        base.setdefault("COIL_W_S", P.COIL_W_S)
        base.setdefault("COIL_W_R", P.COIL_W_R)
        base.setdefault("R_CORE_O", P.R_CORE_O)
        out.append((f"{tag}-W0", tag, "W0 base (24/20)", dict(base)))
        for w, (ns, npl, cs, cr) in WINGS.items():
            o = dict(base, N_SLOTS=ns, N_POLES=npl, COIL_W_S=cs, COIL_W_R=cr)
            o["R_CORE_I"] = buildable_r_in(o)
            o["R_BACK_IRON_I"] = o["R_CORE_I"] - 1.0
            lab = {"W1": "W1 more, thinner wings (27/24)", "W2": "W2 fewer, fatter wings (18/16)"}[w]
            out.append((f"{tag}-{w}", tag, lab, o))
        if tag in ("a2f", "a2c"):         # W1 failed only on stator-face B -> thinner magnets
            o = dict(out[-2][3], PM_T=1.35)
            out.append((f"{tag}-W1m", tag, "W1 + magnets 1.35", o))
        o = dict(base, R_CORE_I=base["R_CORE_I"] + 4.0, R_CORE_O=base["R_CORE_O"] + 3.0)
        o["R_BACK_IRON_I"] = o["R_CORE_I"] - 1.0
        out.append((f"{tag}-W3", tag, "W3 copper weighted outward", o))
    return out


def radial_cases():
    out = []
    for tag, d in D.RADIAL.items():
        base = dict(d["params"])
        out.append((f"{tag}-W0", tag, "W0 base (18/16)", base))
        out.append((f"{tag}-W1", tag, "W1 more, thinner wings (24/20)", dict(base, N_SLOTS=24, N_POLES=20)))
        out.append((f"{tag}-W2", tag, "W2 fewer, fatter wings (12/10)", dict(base, N_SLOTS=12, N_POLES=10)))
    return out


def main():
    want = set(sys.argv[1:])
    done = {r["id"] for r in C.read_rows()}
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    femm.openfemm(1)
    for kind, cases in (("axial", axial_cases()), ("radial", radial_cases())):
        for cid, tag, label, over in cases:
            if cid in done or (want and cid not in want):
                continue
            if kind == "axial":
                row = gen_axial.evaluate(cid, over, f"{tag} {label}")
                bal = all(sum(s[0] == ph for s in P.WINDING_SEQ) == P.N_SLOTS // 3 for ph in "ABC")
                row["notes"] += (f"; R {P.R_CORE_I:g}-{P.R_CORE_O:g}; coils {P.COIL_W_S:g}/{P.COIL_W_R:g}; "
                                 f"{P.PARALLEL_PATHS} path(s){'' if bal else '; UNBALANCED winding'}")
            else:
                row = gen_radial.evaluate(cid, over, f"{tag} {label}")
            heat = row["P_cu_W"] + row["field_W"]
            row["mNm_per_W"] = 1e3 * row["torque_Nm"] / heat
            C.log(row)
            res[cid] = dict(design=tag, variant=label, torque=row["torque_Nm"], mass=row["mass_kg"],
                            Nm_per_kg=row["Nm_per_kg"], mNm_per_W=row["mNm_per_W"], b_peak=row["b_peak_T"],
                            efficiency=row["efficiency"], em_share=row["em_share"],
                            field=min(row["field_boost_pct"], row["field_weaken_pct"]),
                            pass_basic=row["pass_basic"], notes=row["notes"])
            with open(OUT, "w") as f:
                json.dump(res, f, indent=1)
            print(f"{cid:8s} {label:34s} T {row['torque_Nm']:5.1f} m {row['mass_kg']:5.2f} -> "
                  f"{row['Nm_per_kg']:.2f} N*m/kg, {row['mNm_per_W']:.0f} mN*m/W | B {row['b_peak_T']:.2f} | "
                  f"eff {100 * row['efficiency']:.1f} % | EM {100 * row['em_share']:.1f} % | "
                  f"{'ok' if row['pass_basic'] else 'FAILS'} | {row['notes']}", flush=True)
    femm.closefemm()


if __name__ == "__main__":
    main()
