"""Pick ROTOR_PM_T per S design from the s_series.py sweeps (same rule as s_series.choose)
and write it into 01_specs/designs.py (_S_PM / _S_GRADE)."""
import json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
HK_120 = 0.9 * 1592e3 * (1 - 0.0055 * 100)


def grade_for(m):
    h = HK_120 / m
    hcj20 = 1.1 * h / (0.9 * (1 - 0.0055 * 100))
    g = ("N42SH" if hcj20 <= 1592e3 else "N42UH" if hcj20 <= 1990e3 else "N40EH" if hcj20 <= 2388e3 else "N35AH")
    return g, hcj20 / 1e3


sw = json.load(open(os.path.join(HERE, "s_series.json")))
pm, gr = {}, {}
for tag in ("s1", "s2", "s3"):
    rows = sw[tag]["sweep"]["rows"]
    ok = [r for r in rows if r["tooth_face_peak_T"] <= 1.65]
    best = max(r["T_rated_est"] for r in ok)
    c = dict(min((r for r in ok if r["T_rated_est"] >= 0.99 * best), key=lambda r: r["ROTOR_PM_T"]))
    m = min(c["demag_end"]["margin_120C"], (c["demag_face"] or {"margin_120C": 9})["margin_120C"])
    g, hcj = grade_for(m) if m < 1.1 else ("N42SH", 1592.0)
    c["magnet_grade"] = dict(grade=g, Hcj20_required_kA_m=hcj, margin_n42sh=m)
    sw[tag]["sweep"]["choice"] = c
    pm[tag], gr[tag] = c["ROTOR_PM_T"], g
    print(f"{tag}: ROTOR_PM_T {c['ROTOR_PM_T']} mm, T ~{c['T_rated_est']:.2f} N*m, tooth {c['tooth_face_peak_T']:.2f} T, "
          f"N42SH margin {m:.2f} -> {g} (Hcj20 >= {hcj:.0f} kA/m)")
json.dump(sw, open(os.path.join(HERE, "s_series.json"), "w"), indent=1, default=float)
p = os.path.join(HERE, "..", "01_specs", "designs.py")
s = open(p).read()
s = re.sub(r'_S_PM = \{[^}]*\}', "_S_PM = " + json.dumps(pm), s)
s = re.sub(r'_S_GRADE = \{[^}]*\}', "_S_GRADE = " + json.dumps(gr), s)
open(p, "w").write(s)
