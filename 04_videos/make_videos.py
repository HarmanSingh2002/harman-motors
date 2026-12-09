"""
Build the two lineup videos (1080p60, narration via macOS `say`, burned-in captions +
captions.srt, script.md, chapters.txt):

  04_videos/video1_useful_motors/video1_useful_motors.mp4        A2-S, S1/S2/S3, R4
  04_videos/video2_reluctance_journey/video2_reluctance_journey.mp4   A2-T & H3, 3R, 3E

Every number is read from the result files (02_femm/*.json, CAD assembly reports).
Run:  python 04_videos/make_videos.py [1|2]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import anims as A  # noqa: E402
import vidlib as V  # noqa: E402

ROOT = os.path.dirname(HERE)
FEMM = os.path.join(ROOT, "02_femm")
CAD = os.path.join(ROOT, "03_cad_renders")
CLIPS = os.path.join(HERE, "clips")


def j(*p):
    return json.load(open(os.path.join(*p)))


def cad_mass(path):
    return j(CAD, path, "export", "assembly_report.json")["mass_total_kg"]


def params_of(tag):
    """Resolved design parameters for an axial tag (01_specs/params.py with MOTOR_DESIGN set), in a subprocess."""
    import subprocess
    code = ("import json, params as P; print(json.dumps(dict(pm_mass_kg=P.pm_mass_kg(), N_SLOTS=P.N_SLOTS, "
            "N_POLES=P.N_POLES, COIL_AX_MARGIN_S=P.COIL_AX_MARGIN_S, CARRIER_WEB_GAP=P.CARRIER_WEB_GAP, "
            "ROTOR_PM_T=P.ROTOR_PM_T, PM_GRADE=P.PM_GRADE, HS_N_FINS=P.HS_N_FINS, T_SHOE_S=P.T_SHOE_S, "
            "WAIST_FRAC_S=P.WAIST_FRAC_S, CARRIER_WEBS=P.CARRIER_WEBS)))")
    out = subprocess.run([sys.executable, "-B", "-c", code], cwd=os.path.join(ROOT, "01_specs"), check=True,
                         env=dict(os.environ, MOTOR_DESIGN=tag), capture_output=True, text=True).stdout
    return json.loads(out.strip().splitlines()[-1])


def cad_drum(tag):
    """Drum construction from the CAD export: one plain shell ring and no tie-bolt / bolt parts -> plain cylinder."""
    names = []
    for f in ("parts_housing.json", "parts_rotor.json", "parts_stator.json", "parts_windings.json"):
        d = j(CAD, "designs", tag, "export", f)
        names += [x["name"] for x in d["parts"]]
    shells = [n for n in names if n == "drum_shell"]
    bolts = [n for n in names if "bolt" in n or "tie" in n]
    return dict(plain_cylinder=len(shells) == 1 and not bolts, shells=shells, bolts=bolts, n_parts=len(names))


# Values the v1.0.0 script was briefed with; check_expected() lists any file value that differs (files win).
EXPECTED = dict(a2s_mass_kg=11.24, a2s_teeth=24, a2s_iron_poles=20, a2s_rim_gap_mm=1.0, a2s_tip_mm=1.0,
                a2s_drum="plain cylindrical drum", a2s_preload_N=106,
                s_T={"s1": 27.2, "s2": 40.4, "s3": 53.6}, s_kW={"s1": 4.28, "s2": 6.35, "s3": 8.42}, s_eff=96.1)


def check_expected(D):
    a, g, s = D["a2s"], D["geo"]["a2s"], D["s"]
    got = dict(a2s_mass_kg=round(a["mass"], 2), a2s_teeth=g["N_SLOTS"], a2s_iron_poles=g["N_POLES"],
               a2s_rim_gap_mm=g["CARRIER_WEB_GAP"], a2s_tip_mm=g["COIL_AX_MARGIN_S"],
               a2s_drum="plain cylindrical drum" if D["drum"]["plain_cylinder"] else f"drum parts {D['drum']}",
               a2s_preload_N=round(a["preload"]),
               s_T={t: round(s[t]["T_rated"], 1) for t in s}, s_kW={t: round(s[t]["P_rated_kW"], 2) for t in s})
    out = [f"{k}: expected {v}, file {got[k]}" for k, v in EXPECTED.items() if k in got and got[k] != v]
    out += [f"s_eff {t}: expected {EXPECTED['s_eff']}, file {100 * s[t]['eff_motor']:.1f}" for t in s
            if round(100 * s[t]["eff_motor"], 1) != EXPECTED["s_eff"]]
    if g["WAIST_FRAC_S"] != 0:
        out.append(f"tooth shape: expected straight-sided (WAIST_FRAC_S 0), file {g['WAIST_FRAC_S']}")
    if g["CARRIER_WEBS"] != "hub_only":
        out.append(f"carrier webs: expected hub_only, file {g['CARRIER_WEBS']}")
    return out


def data():
    D = {}
    a2s = j(FEMM, "results_a2s.json")
    hv = j(FEMM, "results_a2s_hvac.json")
    rf = a2s["ripple_fine"]["torque"]
    th = j(FEMM, "thermal.json")["a2s"]["improved"]
    D["a2s"] = dict(T=a2s["rotation"]["mean"], mass=cad_mass("designs/a2s"), eff_m=hv["SKUs"]["A2-S-400V"]["eta_motor"],
                    eff_s=hv["SKUs"]["A2-S-400V"]["eta_system"], ripple=(max(rf) - min(rf)) / (sum(rf) / len(rf)),
                    peak=a2s["peak"]["torque"], ie5=hv["references"]["IE5"], ie4=hv["references"]["IE4"],
                    full=hv["life"]["400V full speed"], vav=hv["life"]["400V VAV"], sku=hv["SKUs"],
                    pm=params_of("a2s")["pm_mass_kg"], preload=hv["life_assumptions"]["preload_N"],
                    cont=th["continuous_current_scale"], peak_s=th["peak_seconds_to_limit"],
                    fan=hv["fan_curve"], energy=hv["annual_energy"])
    D["a2s"]["Nmkg"] = D["a2s"]["T"] / D["a2s"]["mass"]
    D["geo"] = {t: params_of(t) for t in ("a2s", "s1")}
    D["drum"] = cad_drum("a2s")
    S = j(FEMM, "results_s_series.json")
    D["s"] = {t: S[t] for t in ("s1", "s2", "s3")}
    R4 = j(FEMM, "r4_results.json")
    D["r4"] = R4
    D["r4_win"] = R4.get("winner", "R4-SynRM")
    ref = j(FEMM, "results_trf.json")["reference"]
    a2t, h3 = j(FEMM, "results_a2t.json"), j(FEMM, "results_h3.json")
    rip = lambda d: (max(d["ripple_fine"]["torque"]) - min(d["ripple_fine"]["torque"])) / (
        sum(d["ripple_fine"]["torque"]) / len(d["ripple_fine"]["torque"]))
    D["a2t"] = dict(T=a2t["rotation"]["mean"], mass=ref["a2t"]["mass"], eff=a2t["electrical"]["efficiency_total"],
                    ripple=rip(a2t), peak=a2t["peak"]["torque"])
    D["h3"] = dict(T=h3["rotation"]["mean"], mass=ref["h3"]["mass"], eff=h3["electrical"]["efficiency_total"],
                   ripple=rip(h3), peak=h3["peak"]["torque"])
    for k in ("a2t", "h3"):
        D[k]["Nmkg"] = D[k]["T"] / D[k]["mass"]
    f = j(FEMM, "results_trf.json")["finalists"][0]
    D["3r"] = dict(T=f["rated"]["T"], mass=f["mass"], Nmkg=f["Nm_per_kg"], eff=f["rated"]["eff"],
                   eff_d=f["rated"]["eff_with_drive"], ripple=f["rated"]["ripple"], P_fe=f["rated"]["P_fe"])
    te = j(FEMM, "results_te.json")
    for d in te["designs"]:
        k = "3e_" + d["role"]
        D[k] = dict(T=d["rated"]["T"], mass=d["mass"], cad=cad_mass(f"sketch3e/{d['role']}"), eff=d["rated"]["eff"],
                    eff_d=d["rated"]["eff_with_drive"], ripple=d["rated"]["ripple"], NS=d["geometry"]["NS"],
                    NR=d["geometry"]["NR"], part=d["part_load"])
        D[k]["Nmkg"], D[k]["Nmkg_cad"] = D[k]["T"] / D[k]["mass"], D[k]["T"] / D[k]["cad"]
    sw = j(FEMM, "te_sweep.json")
    for d in te["designs"]:
        c = next(r for r in sw["stageC"] if r["over"]["NS"] == d["geometry"]["NS"] and r["over"]["NR"] == d["geometry"]["NR"])
        D["3e_" + d["role"]]["ratio"] = c["ratio"]
    D["srm_ratio"] = R4.get("R4-SRM", {}).get("aligned_unaligned_ratio")
    return D


def pct(x, n=1):
    return f"{100 * x:.{n}f}%"


def chart(rows, path, title):
    """Three small-multiple bar charts (one measure each, one axis each)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink2, grid, bar = "#666666", "#e6e6e6", "#2370cd"
    plt.rcParams.update({"font.size": 15, "axes.edgecolor": ink2, "axes.labelcolor": ink2, "xtick.color": ink2,
                         "ytick.color": ink2, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlesize": 18, "axes.titleweight": "bold", "axes.titlelocation": "left"})
    names = [r[0] for r in rows]
    fig, ax = plt.subplots(1, 3, figsize=(19.2, 7.0))
    for a, (k, lab, fmt) in zip(ax, ((1, "Torque per kg (N·m/kg)", "{:.2f}"), (2, "Efficiency (%)", "{:.0f}"),
                                       (3, "Torque ripple (%)", "{:.0f}"))):
        vals = [r[k] for r in rows]
        a.barh(names[::-1], [v or 0 for v in vals[::-1]], color=bar, height=0.6)
        for i, v in enumerate(vals[::-1]):
            a.text(v or 0, i, " " + (fmt.format(v) if v is not None else "not computed"), va="center", fontsize=14,
                   color="#191919" if v is not None else "#666666")
        a.set_title(lab)
        a.grid(axis="x", color=grid)
        a.set_axisbelow(True)
        a.set_xlim(0, max(v for v in vals if v is not None) * 1.22)
    fig.suptitle(title, x=0.01, ha="left", fontsize=20, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(path, dpi=100, facecolor="#f7f8fa")
    plt.close(fig)


def clip_or_still(name, still_path):
    d = os.path.join(CLIPS, name)
    if os.path.isdir(d) and len(os.listdir(d)) > 30:
        return V.clip(d)
    return V.still(still_path)


# ====================================================================== video 1
# v1.0.0 script (Pass 16 geometry). Placeholders for the end card: set these after publishing v1.0.0.
GITHUB_URL = "github.com/HarmanSingh2002/harman-motors"
ZENODO_DOI = "doi.org/10.5281/zenodo.25025705"
HERO = os.path.join(ROOT, "release_v1.0.0", "hero_renders")
P16 = "_p16"                                   # Blender clips rendered from the Pass 16 CAD (clips/<name>_p16)


def end_card(lines):
    """Release end card: heading, link lines (placeholders until publishing), licence and simulation notes."""
    from PIL import ImageDraw

    def f(t, dur):
        c = V.canvas()
        d = ImageDraw.Draw(c)
        d.text((V.W / 2, 190), "Open hardware release v1.0.0", font=V.font(64, True), fill=V.INK, anchor="ma")
        y = 330
        for k, (label, value, big) in enumerate(lines):
            if t < 0.4 + 0.6 * k:
                break
            d.text((V.W / 2, y), label, font=V.font(30), fill=V.INK2, anchor="ma")
            d.text((V.W / 2, y + 42), value, font=V.font(50 if big else 34, big), fill=V.ACCENT if big else V.INK,
                   anchor="ma")
            y += 150 if big else 120
        return c
    return f


def video1(D, out_dir):
    a, s, r4, g = D["a2s"], D["s"], D["r4"], D["geo"]["a2s"]
    win = D["r4_win"]
    W4 = r4[win]
    s_T = {t: s[t]["T_rated"] for t in s}
    s_kw = {t: s[t]["P_rated_kW"] for t in s}
    s_m = {t: cad_mass(f"designs/{t}") for t in s}          # CAD assembly report (Pass 16)
    s_pre = {t: s[t]["axial"]["required_preload_N"] for t in s}
    r = lambda p: os.path.join(CAD, p)
    r4dir = "synrm" if win == "R4-SynRM" else "srm"
    seg = []
    seg.append(V.Segment(
        "Overview", "Three motors, open hardware v1.0.0",
        f"This video covers the three motors from our programme that are ready for real work, as published in "
        f"open hardware release v1.0.0. First, A2-S: a single-stage axial-flux magnet motor for 24/7 HVAC and "
        f"industrial fan drives. Second, the S-series: the same discs stacked two, three or four deep, S1, S2 and "
        f"S3, from {s_kw['s1']:.2f} to {s_kw['s3']:.2f} kilowatts. Third, R4: a magnet-free reluctance motor for "
        f"hot, harsh or rare-earth-free duty. One thing first: all performance values in this video are simulated. "
        f"No prototype has been built or measured yet.",
        V.overview([(os.path.join(HERO, "a2s_hero.png"), "A2-S", "single-stage axial PM: 24/7 HVAC & industrial"),
                    (os.path.join(HERO, "s2_hero.png"), "S1 / S2 / S3", "stacked axial PM: scalable power"),
                    (os.path.join(HERO, f"r4_{'synrm_v2' if win == 'R4-SynRM' else 'srm'}_hero.png"), "R4",
                     "magnet-free reluctance: harsh duty")])))
    # ---- A2-S
    seg.append(V.Segment(
        "A2-S", "How it works",
        f"A2-S is an axial-flux motor with an outer drum rotor. Two stator discs sit on a fixed hollow axle. Each "
        f"disc has {g['N_SLOTS']} {'straight-sided' if g['WAIST_FRAC_S'] == 0 else 'waisted'} teeth of laminated "
        f"steel with one coil per tooth, and each tooth extends {g['COIL_AX_MARGIN_S']:.1f} millimetre past its coil "
        f"at both faces, with no overhanging shoe, so the air-gap faces carry no "
        f"copper. Between the two stators turns one rotor disc of {g['N_POLES']} plain iron poles. The only magnets "
        f"are on the two end caps, backed by iron, and "
        f"{'a plain cylindrical drum' if D['drum']['plain_cylinder'] else 'the drum'} joins the end caps. So the magnet "
        f"flux runs straight through the whole stack: magnet, stator, rotor, stator, magnet.",
        clip_or_still("a2s_xray" + P16, os.path.join(HERO, "a2s_hero.png"))))
    seg.append(V.Segment(
        "A2-S", "Inside a stator disc",
        f"Each stator disc is a single casting of mineral-filled epoxy. Its webs grow from the hub ring and stop "
        f"{g['CARRIER_WEB_GAP']:.1f} millimetre short of the outer rim; the potting fills that gap and bonds rim, "
        f"webs, teeth and coils into one rigid disc, cured at room temperature. An aluminium hub spider carries the "
        f"coil heat into the axle, and a heat pipe in the axle bore takes it on to a finned heatsink at the mount end.",
        clip_or_still("a2s_cut" + P16, r("designs/a2s/renders/axial_section.png"))))
    seg.append(V.Segment(
        "A2-S", "Pole switching, slow motion",
        "Here the stack is unrolled and slowed down fifteen hundred times. Red coils are making a north pole, blue "
        "ones a south pole, and the colour strength is the current. A six-phase inverter feeds two three-phase sets "
        "thirty electrical degrees apart, so the north and south pattern slides along at exactly the rotor's speed. "
        "Each iron pole is always pulled towards the next opposite pole ahead of it. Nothing touches and nothing "
        "switches mechanically: only the currents change.",
        A.axial_unrolled(2, title="A2-S: 2 stators + 1 iron-pole rotor, magnets on the end caps only")))
    seg.append(V.Segment(
        "A2-S", "Advantages and disadvantages",
        f"The numbers, all simulated. {a['T']:.1f} newton metres from {a['mass']:.2f} kilograms is {a['Nmkg']:.2f} "
        f"newton metres per kilogram. The motor is {100 * a['eff_m']:.1f} percent efficient, and "
        f"{100 * a['eff_s']:.1f} percent with its 400 volt drive, above the IE5 level of {a['ie5']:.1f} percent for "
        f"this power. Torque ripple is only {100 * a['ripple']:.1f} percent, so it should run quietly. The weak "
        f"points: it needs about {a['pm']:.2f} kilograms of rare-earth magnets, a two-bridge six-phase inverter, and "
        f"air cooling limits continuous torque to about {a['cont']:.1f} times rated.",
        V.split(clip_or_still("a2s_xray" + P16, os.path.join(HERO, "a2s_hero.png")),
                V.bullets("A2-S in numbers (simulated)", [
                    ("+", f"{a['Nmkg']:.2f} N·m/kg  ({a['T']:.1f} N·m, {a['mass']:.2f} kg)"),
                    ("+", f"{100 * a['eff_m']:.1f}% motor / {100 * a['eff_s']:.1f}% system at 400 V (IE5 {a['ie5']:.1f}%)"),
                    ("+", f"torque ripple {100 * a['ripple']:.1f}%"),
                    ("+", f"life: L10 {a['full']['L10_h'] / 1e3:.0f}k h, grease {a['full']['grease_longlife_h'] / 1e3:.0f}k h at full speed"),
                    ("-", f"~{a['pm']:.2f} kg NdFeB magnets"),
                    ("-", "6-phase drive: 2 bridges, 12 switches"),
                    ("-", f"air-cooled continuous ≈ {a['cont']:.1f}× rated; 2× peak ≈ {a['peak_s'] / 60:.0f} min")],
                    width=int(V.W * 0.42)), 0.58)))
    sku = a["sku"]
    seg.append(V.Segment(
        "A2-S", "Proper use case and why",
        f"Its job: commercial HVAC fans and pumps running around the clock. A fan's torque falls with the square of "
        f"speed, so the motor lives at part load, and A2-S stays above 93 percent system efficiency from 60 to 100 "
        f"percent speed. Its outer drum carries the impeller directly and the flat stack fits in the fan inlet. The "
        f"magnet pull would push the rotor to one side, so the two 6006 bearings are preloaded to {a['preload']:.0f} "
        f"newtons, and with long-life grease and airflow cooling the simulated life check passes 50,000 hours even "
        f"at constant full speed. Two versions: three-phase 400 volts at {sku['A2-S-400V']['rated_kW']:.2f} "
        f"kilowatts, and single-phase 230 volts, capped at 15 amps for a 16 amp breaker, giving "
        f"{sku['A2-S-230V']['capped_kW']:.2f} kilowatts at {sku['A2-S-230V']['capped_rpm']:.0f} rpm.",
        V.still(os.path.join(FEMM, "a2s_hvac.png"), box=(40, 130, V.W - 40, V.H - 150), zoom=0.03)))
    # ---- S-series
    seg.append(V.Segment(
        "S-series", "How it works",
        f"The S-series reuses the A2-S teeth, coils, carriers, rotor poles, end caps and bearings, and simply stacks "
        f"more of them: two plus one, three plus two, or four plus three discs. Only the axle, the drum length and "
        f"the number of discs change. Every rotor disc now carries a {D['geo']['s1']['ROTOR_PM_T']:.1f} millimetre "
        f"{D['geo']['s1']['PM_GRADE']} magnet on both faces of each iron pole and has no back iron of its own, so "
        f"each stage brings its own magnet strength. Back iron stays only in the two end caps.",
        clip_or_still("s3_cut" + P16, r("designs/s3/renders/axial_section.png"))))
    seg.append(V.Segment(
        "S-series", "Pole switching through the stack",
        "In the unrolled four-plus-three stack you can see the same six-phase switching running in every stator at "
        "once. The flux goes straight through all the discs in series, and the face magnets on each rotor disc "
        "top it up at every stage, so torque grows almost in step with the number of stages.",
        A.axial_unrolled(4, face_magnets=True, title="S3: 4 stators + 3 rotor discs with face magnets on both sides")))
    rows = []
    for t in ("s1", "s2", "s3"):
        x = s[t]
        rows.append(("+", f"{t.upper()}: {x['T_rated']:.1f} N·m, {x['P_rated_kW']:.2f} kW, {x['Nm_per_kg']:.2f} N·m/kg, "
                          f"{100 * x['eff_motor']:.1f}%, ripple {100 * x['ripple_fine']['ripple_pk_pk']:.1f}%"))
    grade = D["geo"]["s1"]["PM_GRADE"]
    eff_s = sorted({round(100 * s[t]["eff_motor"], 1) for t in s})
    s_rip = {t: 100 * s[t]["ripple_fine"]["ripple_pk_pk"] for t in s}
    seg.append(V.Segment(
        "S-series", "Advantages and disadvantages",
        f"At 1500 rpm, S1 gives {s_T['s1']:.1f} newton metres and {s_kw['s1']:.2f} kilowatts, S2 {s_T['s2']:.1f} and "
        f"{s_kw['s2']:.2f}, and S3 {s_T['s3']:.1f} and {s_kw['s3']:.2f}, from {s_m['s1']:.2f}, {s_m['s2']:.2f} and "
        f"{s_m['s3']:.2f} kilograms, all from one tooling set. That is {s['s1']['Nm_per_kg']:.2f}, "
        f"{s['s2']['Nm_per_kg']:.2f} and {s['s3']['Nm_per_kg']:.2f} newton metres per kilogram, at "
        f"{' to '.join(f'{e:.1f}' for e in eff_s)} percent simulated motor efficiency, with torque ripple of "
        f"{s_rip['s1']:.1f}, {s_rip['s2']:.1f} and {s_rip['s3']:.1f} percent against {100 * a['ripple']:.1f} for A2-S. "
        f"The costs: more magnet, up to "
        f"{max(s[t]['pm_mass_kg'] for t in s):.2f} kilograms, and the thin face magnets need a high-coercivity grade, "
        f"{grade}, to survive twice rated current at 120 degrees. And the middle stators are buried, so heat must "
        f"leave through the aluminium hub spider.",
        V.split(clip_or_still("s3_xray" + P16, r("designs/s3/renders/exploded.png")),
                V.bullets("S-series in numbers (simulated)", rows + [
                    ("-", f"magnets up to {max(s[t]['pm_mass_kg'] for t in s):.2f} kg; face magnets need {grade}"),
                    ("-", "buried middle stators: heat out via the hub spider")], width=int(V.W * 0.42)), 0.58)))
    seg.append(V.Segment(
        "S-series", "Proper use case and why",
        f"The thermal check with fan airflow decides the roles, and the limit is bearing temperature. To keep the "
        f"bearings at 60 degrees around the clock, S1 needs a {s['s1']['axle_heatsink_for_60C_W_per_K']:.1f} watt per "
        f"kelvin finned axle heatsink and S2 needs {s['s2']['axle_heatsink_for_60C_W_per_K']:.1f}, both met by their "
        f"fin packs, so S1 and S2 are 24/7 HVAC and industrial drives. S3 would need "
        f"{s['s3']['axle_heatsink_for_60C_W_per_K']:.1f}, so it is built without a fin pack and goes to intermittent "
        f"or liquid-cooled jobs: marine propulsion, light EVs and traction, where its {s['s3']['T_peak']:.0f} newton "
        f"metre peak matters. Bearing preload rises with the stack, to {s_pre['s1']:.0f}, {s_pre['s2']:.0f} and "
        f"{s_pre['s3']:.0f} newtons. The same discs can be wound for 48 volts with parallel paths, or for 400 volts "
        f"with all coils in series.",
        V.table(["Model", "Torque", "Power", "Mass", "Axle heatsink", "Role"],
                [(t.upper(), f"{s[t]['T_rated']:.1f} N·m", f"{s[t]['P_rated_kW']:.2f} kW", f"{s_m[t]:.2f} kg",
                  f"≥ {s[t]['axle_heatsink_for_60C_W_per_K']:.1f} W/K" + (" (none fitted)" if t == "s3" else ""),
                  "24/7 HVAC / industrial" if t != "s3" else "marine / EV / traction") for t in ("s1", "s2", "s3")],
                title="S-series roles (simulated; bearings ≤ 60 °C, 40 °C ambient, fan airflow)",
                col_w=[160, 220, 200, 200, 360, 620])))
    # ---- R4
    if win == "R4-SynRM":
        how = ("R4 is a synchronous reluctance motor with no magnets at all. Its four-pole rotor is a stack of "
               "electrical steel with three air barriers per pole. Iron is easy for flux, air is hard, so the rotor "
               "has an easy direction and a hard direction, and it turns to keep its easy direction lined up with "
               "the stator field. Because the stator is fed with smooth sine-wave currents from the same kind of "
               "field-oriented inverter as A2-S, the field rotates smoothly and the torque is smooth too.")
        anim = A.synrm_radial()
    else:
        how = ("R4 is a twelve-eight switched reluctance motor with no magnets. Twelve stator poles each carry a "
               "simple coil, and the eight-pole rotor is plain laminated steel. Each phase in turn pulls the nearest "
               "rotor poles into line, then switches off just before alignment while the next phase takes over. "
               "The radial air gap is only 0.3 millimetres and the poles are short, so very little flux leaks: the "
               "aligned flux is several times the unaligned flux.")
        anim = A.srm_radial()
    seg.append(V.Segment("R4", "How it works", how, clip_or_still("r4_cut", r(f"sketch_r4/{r4dir}/renders/axial_section.png"))))
    seg.append(V.Segment("R4", "Pole switching, slow motion",
                         "Here it is slowed down. Watch the field and the rotor's easy axis travel together. "
                         if win == "R4-SynRM" else
                         "Slowed down: one phase at a time lights up, its flux loops through the rotor, and the "
                         "rotor steps from phase A to C to B.", anim))
    sm = W4["summary"]
    W4m, T4, e4, r4r = sm["mass_cad"], sm["T"], sm["eff_motor"], sm["ripple"]
    other = "R4-SRM" if win == "R4-SynRM" else "R4-SynRM"
    oT = r4.get(other, {}).get("summary", {}).get("T")
    lr = sm.get("low_ripple", {})
    seg.append(V.Segment(
        "R4", "Advantages and disadvantages",
        f"In the same 210 millimetre envelope as our earlier reluctance motors, R4 makes {T4:.1f} newton metres from "
        f"{W4m:.1f} kilograms, {T4 / W4m:.2f} newton metres per kilogram, at {100 * e4:.1f} percent simulated motor "
        f"efficiency, and {100 * sm.get('eff_with_SiC_drive', e4):.0f} percent with its silicon-carbide drive. Its "
        f"aligned to unaligned flux ratio is {sm.get('ratio', 0):.1f}, three times better than the flap motors. It "
        f"beat the synchronous reluctance candidate, which made {oT or 0:.1f} newton metres. Strengths: no magnets, so "
        f"no rare earths, no demagnetisation and no voltage when it is spun unpowered, and an all-steel rotor that "
        f"tolerates heat and speed. Weaknesses: {T4 / W4m / a['Nmkg']:.0%} of A2-S's torque per kilogram, and torque "
        f"ripple of {100 * r4r:.0f} percent, or {100 * lr.get('ripple', r4r):.0f} percent at a smoother setting. "
        f"Phase-overlap current shaping can cancel the ripple, but on a 540 volt bus only up to about 60 rpm.",
        V.split(clip_or_still("r4_xray", r(f"sketch_r4/{r4dir}/renders/isometric.png")),
                V.bullets("R4 in numbers (simulated)", [
                    ("+", f"{T4:.1f} N·m, {T4 / W4m:.2f} N·m/kg, {100 * e4:.1f}% motor efficiency"),
                    ("+", f"flux ratio {sm.get('ratio', 0):.1f} (flap motors 1.2–1.9)"),
                    ("+", "zero magnets: no rare earths, no demag, no drag when unpowered"),
                    ("+", "all-steel rotor: hot, fast, harsh duty"),
                    ("-", f"torque per kg ≈ {T4 / W4m / a['Nmkg']:.0%} of A2-S"),
                    ("-", f"torque ripple {100 * r4r:.0f}% ({100 * lr.get('ripple', r4r):.0f}% smoother setting); noisy")],
                    width=int(V.W * 0.42)), 0.58)))
    seg.append(V.Segment(
        "R4", "Proper use case and why",
        "R4 fits where magnets are a liability and some vibration is acceptable: hot process fans and pumps, kiln and "
        "oven drives, high-speed blowers, mining and oil-and-gas pumps, and buyers who need a rare-earth-free supply "
        "chain. An all-steel rotor cannot demagnetise, and with class-220 insulation the machine can run well above "
        "150 degrees. With no magnets there is no voltage at the terminals if the load drives it, which keeps faults "
        "simple. It is not the choice for quiet HVAC: that remains A2-S.",
        V.still(r(f"sketch_r4/{r4dir}/renders/exploded.png"))))
    # ---- comparison
    rows = [("A2-S", a["Nmkg"], 100 * a["eff_m"], 100 * a["ripple"])]
    for t in ("s1", "s2", "s3"):
        rows.append((t.upper(), s[t]["Nm_per_kg"], 100 * s[t]["eff_motor"], 100 * s[t]["ripple_fine"]["ripple_pk_pk"]))
    rows.append(("R4", T4 / W4m, 100 * e4, 100 * r4r))
    cpath = os.path.join(out_dir, "comparison_chart.png")
    chart(rows, cpath, "Useful motors, side by side (simulated values)")
    seg.append(V.Segment(
        "Comparison", "Side by side",
        f"Side by side. A2-S is the efficient, quiet {sku['A2-S-400V']['rated_kW']:.1f} kilowatt workhorse. The "
        f"S-series scales the same parts up to {s_kw['s3']:.2f} kilowatts. R4 gives up torque per kilogram to drop "
        f"the magnets entirely and survive heat. Pick by the job: around-the-clock fans, A2-S; more power from the "
        f"same tooling, the S-series; hot, harsh or rare-earth-free, R4.",
        V.table(["Motor", "Torque", "Mass", "N·m/kg", "Efficiency", "Ripple", "Magnets", "Best role"],
                [("A2-S", f"{a['T']:.1f}", f"{a['mass']:.2f}", f"{a['Nmkg']:.2f}", pct(a['eff_m']), pct(a['ripple']),
                  f"{a['pm']:.2f} kg", "24/7 HVAC & industrial")] +
                [(t.upper(), f"{s[t]['T_rated']:.1f}", f"{s_m[t]:.2f}", f"{s[t]['Nm_per_kg']:.2f}",
                  pct(s[t]['eff_motor']), pct(s[t]['ripple_fine']['ripple_pk_pk']), f"{s[t]['pm_mass_kg']:.2f} kg",
                  ("HVAC / industrial" if t != "s3" else "marine / EV / traction")) for t in ("s1", "s2", "s3")] +
                [("R4", f"{T4:.1f}", f"{W4m:.1f}", f"{T4 / W4m:.2f}", pct(e4), pct(r4r, 0), "none",
                  "hot / harsh / RE-free")],
                title="Simulated: torque in N·m at 1500 rpm, CAD mass in kg, motor efficiency, torque ripple pk-pk",
                col_w=[150, 160, 140, 160, 190, 160, 170, 620])))
    seg.append(V.Segment("Comparison", "In numbers", "The same comparison as charts: torque per kilogram, "
                         "efficiency, and torque ripple, one measure per panel.",
                         V.still(cpath, box=(30, 120, V.W - 30, V.H - 150), zoom=0.02)))
    # ---- end card (placeholders until v1.0.0 is published)
    end = V.Segment(
        "Release v1.0.0", "Files and links",
        "Everything in this video is open hardware: CAD, lamination drawings, bills of materials, the winding guide, "
        "and the simulation scripts and results. Hardware files are under the CERN Open Hardware Licence, weakly "
        "reciprocal, version 2; code under the MIT licence; and documents and videos under Creative Commons "
        "Attribution 4.0. The repository and the archived release are linked on screen. And once more: all "
        "performance values are simulated, and no prototype has been built yet.",
        end_card([("Repository", GITHUB_URL, True), ("Archived release (DOI)", ZENODO_DOI, True),
                  ("Licences", "Hardware CERN-OHL-W v2 · Code MIT · Docs & video CC-BY 4.0", False),
                  ("Status", "All performance values are simulated; no prototype has been built.", False)]))
    end.hold = 4.0                             # seconds the end card stays up after the narration
    seg.append(end)
    return seg


# ====================================================================== video 2
def video2(D, out_dir):
    r = lambda p: os.path.join(CAD, p)
    t, h, r3, ef, em = D["a2t"], D["h3"], D["3r"], D["3e_few"], D["3e_many"]
    seg = []
    seg.append(V.Segment(
        "Overview", "The R&D prototypes, honestly",
        "This video is the research side: the prototypes that taught us what works, with their real simulated "
        "results. A2-T and H3, the wound-field and hybrid axial machines that were stepping stones to A2-S and the "
        "S-series. 3R, a magnet-free transverse-flux motor where iron flaps wrap ring-coil electromagnets. And 3E, "
        "a single layer of separate C-core electromagnets with iron flaps, built in a twelve-eight version with few "
        "electromagnets and a twenty-four-sixteen version with many. At the end we explain the one problem that held "
        "both magnet-free sketches back.",
        V.overview([(r("designs/a2t/renders/isometric.png"), "A2-T & H3", "wound-field / hybrid axial stepping stones"),
                    (r("sketch3r/renders/isometric.png"), "3R", "transverse-flux reluctance flaps"),
                    (r("sketch3e/few/renders/isometric.png"), "3E", "one-layer axial flaps, 12/8 and 24/16")])))
    seg.append(V.Segment(
        "A2-T & H3", "How they work",
        "A2-T has the same stator discs as A2-S, but its rotor poles carry DC field coils, fed without contact "
        "through an inductive power link. Turning the field current up or down changes the magnet strength by "
        "roughly five to eleven percent. H3 stacks three stators and two rotors, and adds magnets on both faces of "
        "each rotor disc on top of the field coils.",
        clip_or_still("a2t_cut", r("designs/a2t/renders/axial_section.png"))))
    seg.append(V.Segment(
        "A2-T & H3", "Pole switching, slow motion",
        "The stator switching is the same six-phase sliding pattern. The difference is in the rotor: the copper "
        "around each rotor pole makes its own north or south with DC current, so the rotor's strength can be tuned "
        "while it runs.",
        A.axial_unrolled(2, field_coils=True, title="A2-T: rotor poles carry DC field coils (copper), fed by an inductive link")))
    seg.append(V.Segment(
        "A2-T & H3", "Advantages and disadvantages",
        f"A2-T makes {t['T']:.1f} newton metres from {t['mass']:.1f} kilograms, {t['Nmkg']:.2f} newton metres per "
        f"kilogram, at {100 * t['eff']:.1f} percent, with {100 * t['ripple']:.1f} percent ripple. H3 makes "
        f"{h['T']:.1f} newton metres from {h['mass']:.1f} kilograms, {h['Nmkg']:.2f} per kilogram, at "
        f"{100 * h['eff']:.1f} percent and {100 * h['ripple']:.1f} percent ripple. Their price is complexity: a "
        f"rotating power link, rotor electronics, and field-coil heat inside the rotor. Dropping the field coils "
        f"gave A2-S more torque per kilogram for less hardware.",
        V.split(clip_or_still("h3_cut", r("designs/h3/renders/axial_section.png")),
                V.bullets("A2-T & H3 in numbers", [
                    ("+", f"A2-T {t['Nmkg']:.2f} N·m/kg, {100 * t['eff']:.1f}%, ripple {100 * t['ripple']:.1f}%"),
                    ("+", f"H3 {h['Nmkg']:.2f} N·m/kg, {100 * h['eff']:.1f}%, ripple {100 * h['ripple']:.1f}%"),
                    ("+", "field control ±5–11% (A2-T)"),
                    ("-", "inductive power link + rotor electronics"),
                    ("-", "field-coil heat in the rotor; more parts")], width=int(V.W * 0.42)), 0.58)))
    seg.append(V.Segment(
        "A2-T & H3", "Where they fit and why",
        "A2-T stays our prototype master for research into field control, which could suit generators that must "
        "hold voltage over a wide speed range. H3 proved that face magnets let stages add up almost linearly, and "
        "that is exactly the idea the S-series uses, without the field coils.",
        V.still(r("designs/h3/renders/exploded.png"))))
    # ---- 3R
    seg.append(V.Segment(
        "3R", "How it works",
        "3R removes the magnets. Each phase is one ring coil inside a row of laminated C-cores, and iron flaps on the "
        "rotor wrap around each core. When a ring is energised it pulls its flaps into line with the cores, then the "
        "next ring takes over. Three rings in a row make three phases.",
        clip_or_still("r3_xray", r("sketch3r/renders/isometric.png"))))
    seg.append(V.Segment("3R", "Pole switching, slow motion",
                         "Slowed down, the rings fire in turn, A, B, C. The faint circles are leakage: flux that "
                         "circles the ring coil without ever crossing a flap.", A.rings_3r()))
    seg.append(V.Segment(
        "3R", "Advantages and disadvantages",
        f"The best 3R makes {r3['T']:.1f} newton metres from {r3['mass']:.1f} kilograms, {r3['Nmkg']:.2f} newton "
        f"metres per kilogram, at {100 * r3['eff']:.0f} percent motor efficiency, and the torque ripples by "
        f"{100 * r3['ripple']:.0f} percent. Iron loss alone is {r3['P_fe']:.0f} watts, because the flaps switch at "
        f"600 hertz. It is simple and has no magnets, but it is far behind A2-S.",
        V.bullets("3R in numbers", [("+", "no magnets; simple ring coils"),
                                    ("-", f"{r3['Nmkg']:.2f} N·m/kg ({r3['T']:.1f} N·m, {r3['mass']:.1f} kg)"),
                                    ("-", f"{100 * r3['eff']:.0f}% motor efficiency; iron loss {r3['P_fe']:.0f} W at 600 Hz"),
                                    ("-", f"torque ripple {100 * r3['ripple']:.0f}%")])))
    seg.append(V.Segment("3R", "Where it fits and why",
                         "There is no commercial job where 3R beats existing motors. Its value is what it taught us: "
                         "ring coils leak too much flux.", V.still(r("sketch3r/renders/exploded.png"))))
    # ---- 3E
    seg.append(V.Segment(
        "3E", "How it works",
        f"3E puts everything in one layer: a circle of separate C-core electromagnets, each with its own coil, and "
        f"iron flaps that wrap each core. The few version has {ef['NS']} electromagnets and {ef['NR']} flaps; the "
        f"many version has {em['NS']} and {em['NR']}.",
        clip_or_still("e3few_xray", r("sketch3e/few/renders/isometric.png"))))
    seg.append(V.Segment("3E", "Pole switching, slow motion",
                         "In slow motion, the phases fire around the circle in turn, and each burst pulls the "
                         "nearest flaps into line. The many version takes smaller, faster steps.", A.two_layers_3e()))
    seg.append(V.Segment(
        "3E", "Advantages and disadvantages",
        f"Few, twelve-eight: {ef['T']:.1f} newton metres, {ef['Nmkg_cad']:.2f} newton metres per kilogram on the CAD "
        f"mass, {100 * ef['eff_d']:.0f} percent efficient with its drive, and {100 * ef['ripple']:.0f} percent "
        f"ripple. Many, twenty-four-sixteen: {em['T']:.1f} newton metres, {em['Nmkg_cad']:.2f} per kilogram, "
        f"{100 * em['eff_d']:.0f} percent and {100 * em['ripple']:.0f} percent ripple. Better than 3R, still well "
        f"behind A2-S. To reduce torque at the same speed, the few version works best by rewiring its coils from "
        f"parallel to series, and the many version by switching opposite pairs off.",
        V.table(["Version", "Torque", "N·m/kg (CAD)", "Eff. with drive", "Ripple", "Part-load trick"],
                [(f"Few {ef['NS']}/{ef['NR']}", f"{ef['T']:.1f} N·m", f"{ef['Nmkg_cad']:.2f}", pct(ef['eff_d'], 0),
                  pct(ef['ripple'], 0), "rewire parallel→series"),
                 (f"Many {em['NS']}/{em['NR']}", f"{em['T']:.1f} N·m", f"{em['Nmkg_cad']:.2f}", pct(em['eff_d'], 0),
                  pct(em['ripple'], 0), "switch pairs off")],
                title="3E one-layer axial flaps", col_w=[260, 220, 260, 280, 200, 500])))
    seg.append(V.Segment("3E", "Where it fits and why",
                         "Like 3R, 3E has no job where it beats an existing motor, but it narrowed the problem down "
                         "to a single number.", V.still(r("sketch3e/many/renders/isometric.png"))))
    # ---- leakage
    seg.append(V.Segment(
        "Why they pulse", "The aligned-to-unaligned flux ratio",
        f"Here is that number. A reluctance motor makes torque from the change in flux between the unaligned and "
        f"aligned positions. In 3R the aligned flux was only 1.2 to 1.5 times the unaligned flux, and in 3E "
        f"{min(ef['ratio'], em['ratio']):.1f} to {max(ef['ratio'], em['ratio']):.1f} times, because so much flux "
        f"leaks around the coils whatever the rotor does. So each stroke yields only a small useful swing, and it "
        f"arrives in short bursts. That gives pulsing torque of {100 * r3['ripple']:.0f} to "
        f"{100 * max(ef['ripple'], em['ripple']):.0f} percent, needs more current for each newton metre, and lowers "
        f"efficiency. " + (f"Our radial twelve-eight switched reluctance design with a 0.3 millimetre air gap reaches "
                           f"{D['srm_ratio']:.1f}, which is why R4 went radial." if D.get("srm_ratio") else ""),
        A.leakage((1.2, max(ef["ratio"], em["ratio"])), (D.get("srm_ratio") or 5.0, D.get("srm_ratio") or 8.0))))
    rows = [("A2-T", t["Nmkg"], 100 * t["eff"], 100 * t["ripple"]), ("H3", h["Nmkg"], 100 * h["eff"], 100 * h["ripple"]),
            ("3R", r3["Nmkg"], 100 * r3["eff"], 100 * r3["ripple"]),
            (f"3E few {ef['NS']}/{ef['NR']}", ef["Nmkg_cad"], 100 * ef["eff_d"], 100 * ef["ripple"]),
            (f"3E many {em['NS']}/{em['NR']}", em["Nmkg_cad"], 100 * em["eff_d"], 100 * em["ripple"])]
    cpath = os.path.join(out_dir, "comparison_chart.png")
    chart(rows, cpath, "R&D prototypes, side by side (3E: CAD mass, efficiency with drive)")
    seg.append(V.Segment(
        "Comparison", "All R&D prototypes",
        "All the prototypes side by side. The magnet machines A2-T and H3 sit near two newton metres per kilogram and "
        "95 percent. The magnet-free ring and flap sketches stay below one newton metre per kilogram, with ripple near "
        "or above 100 percent. Each one was a useful step, and their lessons became A2-S, the S-series and R4.",
        V.table(["Prototype", "Torque", "Mass", "N·m/kg", "Efficiency", "Ripple", "Lesson"],
                [("A2-T", f"{t['T']:.1f}", f"{t['mass']:.1f}", f"{t['Nmkg']:.2f}", pct(t['eff']), pct(t['ripple']),
                  "field control works, costs complexity"),
                 ("H3", f"{h['T']:.1f}", f"{h['mass']:.1f}", f"{h['Nmkg']:.2f}", pct(h['eff']), pct(h['ripple']),
                  "face magnets make stages add up"),
                 ("3R", f"{r3['T']:.1f}", f"{r3['mass']:.1f}", f"{r3['Nmkg']:.2f}", pct(r3['eff'], 0), pct(r3['ripple'], 0),
                  "ring coils leak (ratio 1.2–1.5)"),
                 (f"3E {ef['NS']}/{ef['NR']}", f"{ef['T']:.1f}", f"{ef['cad']:.1f}", f"{ef['Nmkg_cad']:.2f}",
                  pct(ef['eff_d'], 0), pct(ef['ripple'], 0), "one layer helps, leakage remains"),
                 (f"3E {em['NS']}/{em['NR']}", f"{em['T']:.1f}", f"{em['cad']:.1f}", f"{em['Nmkg_cad']:.2f}",
                  pct(em['eff_d'], 0), pct(em['ripple'], 0), "more poles: smoother, not stronger")],
                title="Torque in N·m at 1500 rpm, mass in kg", col_w=[200, 150, 130, 150, 180, 150, 800])))
    seg.append(V.Segment("Comparison", "In numbers", "And as charts: torque per kilogram, efficiency and ripple.",
                         V.still(cpath, box=(30, 120, V.W - 30, V.H - 150), zoom=0.02)))
    return seg


def main():
    which = sys.argv[1:] or ["1", "2"]
    D = data()
    for k, (name, title, fn) in {"1": ("video1_useful_motors", "Useful motors: A2-S · S-series · R4 (v1.0.0)", video1),
                                 "2": ("video2_reluctance_journey", "R&D journey: A2-T · H3 · 3R · 3E", video2)}.items():
        if k not in which:
            continue
        out = os.path.join(HERE, name)
        os.makedirs(out, exist_ok=True)
        segs = fn(D, out)
        total = V.render(segs, os.path.join(out, name + ".mp4"), title, os.path.join(out, "build"),
                         os.path.join(out, "captions.srt"), os.path.join(out, "script.md"),
                         os.path.join(out, "chapters.txt"))
        print(f"{name}: {total:.0f} s, {len(segs)} segments", flush=True)


if __name__ == "__main__":
    main()
