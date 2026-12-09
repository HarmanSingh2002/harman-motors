"""
Lumped-parameter thermal network of the axial Harman motors (a2t / h3 / ev1):
steady state at rated load, peak-load transient, allowed continuous current.

Nodes (full stack, axial order): every stator disc (coil, iron+face),
every rotor EM disc (field coil, iron + rotor-face magnets), both end caps
(back iron + end magnets + aluminium plate), drum shell, axle/hub, ambient,
optional coolant.  Losses: FEMM results_<tag>.json (copper at temperature,
iron, magnet eddy), field copper.  Heat capacities from the CAD part volumes.

Configurations
  "as drawn":  G10 carriers (k 0.3 W/mK) everywhere, air-cooled drum
  "improved":  aluminium stator hub spider + aluminium rotor flange ring
               (outside the active band, slotted against eddy currents),
               copper end turns potted onto the hub with filled epoxy;
               ev1 additionally a water-glycol channel in the stator hub
               (50 C inlet), a2t / h3 conduct to the axle / mount.

Run:  python 02_femm/thermal_network.py [tags...]   -> thermal.json (default a2t h3 ev1; other entries kept)
"""
import json
import math
import os
import sys
import importlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "01_specs"))
CAD = os.path.join(HERE, "..", "03_cad_renders", "designs")

T_AMB = 40.0
T_COOL = 50.0
LIMIT_COIL = 180.0          # class H insulation, hotspot
LIMIT_COIL_AVG = 155.0      # average-winding design target (hotspot margin ~25 K)
LIMIT_PM = 150.0            # NdFeB SH grade (N42SH) max operating
K_AIR = 0.031               # W/mK at ~100 C
NU_AIR = 2.2e-5
K = dict(g10=0.3, potting=0.8, liner=0.25, bundle=1.0, alu=160.0, steel_ss=16.0, lam_inplane=25.0)
C = dict(copper=385.0, steel=460.0, ndfeb=440.0, alu=900.0, g10=1000.0)
RHO = dict(copper=8960.0, steel=7650.0, ndfeb=7500.0, alu=2700.0, g10=1900.0)
EPS = 0.85                  # painted / anodised surfaces
SIGMA = 5.67e-8


def load_params(tag):
    os.environ["MOTOR_DESIGN"] = tag
    import params as P
    importlib.reload(P)
    return P


def cad_volumes(tag):
    vol = {}
    for f in ("parts_stator.json", "parts_rotor.json", "parts_windings.json", "parts_housing.json"):
        for p in json.load(open(os.path.join(CAD, tag, "export", f)))["parts"]:
            vol[p["name"]] = p["volume_mm3"] * 1e-9
    return vol


def h_rot_cylinder(rpm, d):
    w = rpm * 2 * math.pi / 60
    re = w * d * d / NU_AIR
    return 0.133 * re ** (2 / 3) * 0.7 ** (1 / 3) * K_AIR / d


def h_rot_disc(rpm, r):
    w = rpm * 2 * math.pi / 60
    re = max(w * r * r / NU_AIR, 1.0)
    nu = 0.35 * re ** 0.5 if re < 2.5e5 else 0.0151 * re ** 0.8
    return nu * K_AIR / r


def h_rad(t=90.0):
    tk = t + 273.15
    return 4 * EPS * SIGMA * tk ** 3


def build(tag, config, P, res):
    vol = cad_volumes(tag)
    rpm = P.SPEED_RATED_RPM
    ns, nr = P.N_STATOR_DISCS, P.N_ROTOR_EM_DISCS
    m = lambda key, rho: sum(v for k, v in vol.items() if key(k)) * rho
    nodes, cap = [], []

    def node(name, c):
        nodes.append(name)
        cap.append(c)
        return len(nodes) - 1

    # ---- geometry helpers
    ri, ro = P.R_CORE_I * 1e-3, P.R_CORE_O * 1e-3
    cw_s, cw_r = P.COIL_W_S * 1e-3, P.COIL_W_R * 1e-3
    a_face = math.pi * ((ro + cw_s) ** 2 - (ri - cw_s) ** 2)
    h_gap = K_AIR / (P.AIRGAP * 1e-3) + h_rad(110) / (2 / EPS - 1) / EPS   # conduction + radiation (two grey plates)
    G_gap = h_gap * a_face

    def coil_to_iron(n, l_coil, cw, margin, waist):
        rm = 0.5 * (ri + ro)
        w_body = 2 * rm * (math.pi / n - math.asin(0.5 * (2 * cw + P.SLOT_WEB * 1e-3) / rm)) * (1 - waist)
        perim = 2 * (ro - ri) + 2 * w_body
        a_side = perim * l_coil                      # inner bundle face against the body
        g_side = n * a_side / (0.25e-3 / K["liner"] + (cw / 3) / K["bundle"])
        perim_mid = perim + 4 * cw
        a_end = 2 * perim_mid * cw                   # both axial ends
        g_end = n * a_end / (margin / K["potting"] + (l_coil / 6) / K["bundle"])
        return g_side + g_end

    G_sc = coil_to_iron(P.N_SLOTS, P.L_COIL_S * 1e-3, cw_s, P.COIL_AX_MARGIN_S * 1e-3, P.WAIST_FRAC_S)
    G_rc = coil_to_iron(P.N_POLES, P.L_COIL_R * 1e-3, cw_r, P.COIL_AX_MARGIN_R * 1e-3, P.WAIST_FRAC_R)

    improved = config == "improved"
    # stator -> hub / axle path
    r_in_coil = ri - cw_s
    if improved:
        # end turns potted onto an aluminium hub: copper along the turns (half
        # the active length) + 0.5 mm filled epoxy + aluminium spider to the axle
        a_cu = 2 * cw_s * P.L_COIL_S * 1e-3 * P.FILL_S
        g_along = P.N_SLOTS * 400.0 * a_cu / (0.5 * (ro - ri)) * 2       # uniform generation
        a_et = P.N_SLOTS * (2 * cw_s + 0.012) * P.L_COIL_S * 1e-3
        g_pot = a_et * K["potting"] / 0.5e-3
        r_hub_o = r_in_coil - 0.5e-3
        g_spider = 2 * math.pi * K["alu"] * P.L_STATOR * 1e-3 * 0.6 / math.log(r_hub_o / (P.R_AXLE_O * 1e-3))
        G_s_hub = 1 / (1 / g_along + 1 / g_pot + 1 / g_spider)
    else:
        G_s_hub = 2 * math.pi * K["g10"] * P.L_STATOR * 1e-3 / math.log(r_in_coil / (P.R_SHUB_O * 1e-3))
    # rotor -> drum path (carrier flange outside the field coils)
    r_c_o = ro + cw_r
    G_r_drum = 2 * math.pi * K["g10"] * P.L_ROTOR * 1e-3 / math.log(P.R_DRUM_I / (r_c_o * 1e3))
    G_r_flange = 0.0
    if improved:
        # field-coil outer end turns potted onto an aluminium flange ring bolted to the drum
        a_cu = 2 * cw_r * P.L_COIL_R * 1e-3 * P.FILL_F
        g_along = P.N_POLES * 400.0 * a_cu / (0.5 * (ro - ri)) * 2
        a_et = P.N_POLES * (2 * cw_r + 0.010) * P.L_COIL_R * 1e-3
        g_pot = a_et * K["potting"] / 0.5e-3
        g_ring = 2 * math.pi * K["alu"] * P.L_ROTOR * 1e-3 * 0.6 / math.log(P.R_DRUM_I / (r_c_o * 1e3 + 0.5))
        G_r_flange = 1 / (1 / g_along + 1 / g_pot + 1 / g_ring)
    # end cap: back iron bonded to the aluminium plate (epoxy 0.1 mm) -> drum
    a_bi = math.pi * ((P.R_BACK_IRON_O * 1e-3) ** 2 - (P.R_BACK_IRON_I * 1e-3) ** 2)
    G_end_plate = a_bi * K["potting"] / 0.1e-3
    G_plate_drum = 2 * math.pi * K["alu"] * P.END_CAP_T * 1e-3 / math.log(P.R_DRUM_I / (0.5 * (P.R_BACK_IRON_I + P.R_BACK_IRON_O)))
    G_end = 1 / (1 / G_end_plate + 1 / G_plate_drum)
    # exterior convection + radiation
    d_drum = 2 * P.R_DRUM_O * 1e-3
    L_drum = (P.L_STACK + 2 * P.END_CAP_T) * 1e-3
    h_cyl = h_rot_cylinder(rpm, d_drum) + h_rad(80)
    if tag == "ev1":                                # in-wheel: vehicle air flow, rim shading
        h_cyl = 0.7 * (h_cyl + 20.0)
    G_drum_amb = h_cyl * math.pi * d_drum * L_drum
    h_cap = h_rot_disc(rpm, P.R_DRUM_O * 1e-3) + h_rad(80)
    G_cap_amb = h_cap * math.pi * ((P.R_DRUM_O * 1e-3) ** 2 - (P.BRG_OD / 2e3) ** 2)
    # axle: conduction out through the mount (stainless) ; coolant if ev1 improved
    G_axle_amb = 1.0
    cooled = improved and tag == "ev1"
    # coolant grooves in each stator hub bore (params.coolant_layout), h 3000:
    # wetted hub area = groove bottom + both side walls
    r_a, r_b, w_c = P.R_AXLE_O * 1e-3, (P.R_AXLE_O + P.COOLANT_GROOVE_D) * 1e-3, P.COOLANT_GROOVE_W * 1e-3
    a_wet = P.COOLANT_GROOVES * (2 * math.pi * r_b * w_c + 2 * math.pi * (r_b ** 2 - r_a ** 2))
    G_hub_cool = 3000.0 * a_wet if cooled else 0.0

    # ---- nodes with heat capacity
    for i, (n, z0, z1) in enumerate(P.layers("stator")):
        node(f"{n}_coil", C["copper"] * RHO["copper"] * P.FILL_S * sum(vol[k] for k in vol if k.startswith(n + "_coils"))
             + C["g10"] * RHO["g10"] * (1 - P.FILL_S) * sum(vol[k] for k in vol if k.startswith(n + "_coils")))
        node(f"{n}_iron", C["steel"] * RHO["steel"] * vol[n + "_cores"] + C["g10"] * RHO["g10"] * vol[n + "_carrier"])
    for n, z0, z1 in P.layers("rotor"):
        pmv = sum(v for k, v in vol.items() if k.startswith("pm_r" + n.split("_")[1]))
        # A2-S (no field coils): an idle node (tiny capacity, no loss) tied to the iron
        node(f"{n}_coil", C["copper"] * RHO["copper"] * P.FILL_F * vol[n + "_field_coils"] * 1.3
             if n + "_field_coils" in vol else 1.0)
        node(f"{n}_iron", C["steel"] * RHO["steel"] * vol[n + "_cores"] + C["g10"] * RHO["g10"] * vol[n + "_carrier"]
             + C["ndfeb"] * RHO["ndfeb"] * pmv)
    for e in "AB":
        node(f"end_{e}", C["steel"] * RHO["steel"] * vol[f"back_iron_{e}"] + C["ndfeb"] * RHO["ndfeb"] *
             (vol[f"pm_{e}_north"] + vol[f"pm_{e}_south"]) + C["alu"] * RHO["alu"] * vol[f"end_cap_{e}"])
    node("drum", C["alu"] * RHO["alu"] * vol["drum_shell"])
    node("axle", C["steel"] * RHO["steel"] * vol["axle"] + C["alu"] * RHO["alu"] * vol.get("mount_flange", 0))
    idx = {n: i for i, n in enumerate(nodes)}
    G = {}

    def link(a, b, g):
        G[(a, b)] = G.get((a, b), 0.0) + g

    # axial chain through the gaps
    seq = [n for n, k, _, _ in P.stack() if k in ("stator", "rotor")]
    chain = ["end_A"] + [f"{n}_iron" for n in seq] + ["end_B"]
    for a, b in zip(chain[:-1], chain[1:]):
        link(a, b, G_gap)
    for n in seq:
        if n.startswith("stator"):
            link(f"{n}_coil", f"{n}_iron", G_sc)
            # improved: the hub path starts at the copper (heat runs along the turns)
            link(f"{n}_coil" if improved else f"{n}_iron", "axle", G_s_hub)
            link(f"{n}_iron", "drum", 0.2)                     # tip balls / PEEK rail
        else:
            link(f"{n}_coil", f"{n}_iron", G_rc)
            link(f"{n}_iron", "drum", G_r_drum)
            if improved:
                link(f"{n}_coil", "drum", G_r_flange)
    for e in "AB":
        link(f"end_{e}", "drum", G_end)
    link("drum", "axle", 0.5)                                  # bearings
    amb = {"drum": G_drum_amb, "end_A": G_cap_amb, "end_B": G_cap_amb, "axle": G_axle_amb}
    cool = {}
    if cooled:
        # the coolant channel sits in the hub, in series with the spider half
        for n in seq:
            if n.startswith("stator"):
                cool[f"{n}_coil"] = 1 / (1 / G_s_hub + 1 / G_hub_cool)
        G = {k: v for k, v in G.items() if not (k[1] == "axle" and k[0].startswith("stator"))}
    info = dict(G_gap=G_gap, h_gap=h_gap, G_stator_coil_iron=G_sc, G_rotor_coil_iron=G_rc,
                G_stator_hub=G_s_hub, G_rotor_drum=G_r_drum + G_r_flange, G_end_drum=G_end,
                G_drum_amb=G_drum_amb, G_cap_amb_each=G_cap_amb, h_drum=h_cyl, h_cap=h_cap,
                G_coolant_per_stator=G_hub_cool if cooled else 0.0)
    return nodes, np.array(cap), idx, G, amb, cool, info


def losses(tag, P, res, temps, idx, i_scale=1.0, f_scale=1.0):
    """Loss vector [W] at the given node temperatures."""
    e = res["electrical"]
    il = res["iron_loss"]
    ns, nr = P.N_STATOR_DISCS, P.N_ROTOR_EM_DISCS
    q = np.zeros(len(idx))
    for n, _, _ in P.layers("stator"):
        t = temps[idx[f"{n}_coil"]]
        q[idx[f"{n}_coil"]] += e["P_cu_stator_W"] / ns * i_scale ** 2 * (1 + 0.0039 * (t - 85)) / 1.0
        q[idx[f"{n}_iron"]] += il["stator_teeth_W"]["total"] / ns * (1 + 0.2 * (i_scale ** 2 - 1))   # armature-field share
    rw = il["rotor_W"]
    pm_total = rw["magnets"]
    rot_pm_t = getattr(P, "ROTOR_PM_T", 0.0)
    v_end = 2 * P.PM_T
    v_rot = 2 * nr * rot_pm_t
    for n, _, _ in P.layers("rotor"):
        t = temps[idx[f"{n}_coil"]]
        q[idx[f"{n}_coil"]] += e["P_field_W"] / nr * f_scale ** 2 * (1 + 0.0039 * (t - 85))
        q[idx[f"{n}_iron"]] += rw["pole"] / nr + pm_total * (2 * rot_pm_t) / (v_end + v_rot) * i_scale ** 2
    for end in "AB":
        q[idx[f"end_{end}"]] += rw["back_iron"] / 2 + pm_total * P.PM_T / (v_end + v_rot) * i_scale ** 2
    return q


def steady(nodes, idx, G, amb, cool, qfun, iters=30):
    n = len(nodes)
    T = np.full(n, 80.0)
    for _ in range(iters):
        A = np.zeros((n, n))
        b = qfun(T).copy()
        for (a, c), g in G.items():
            i, j = idx[a], idx[c]
            A[i, i] += g
            A[j, j] += g
            A[i, j] -= g
            A[j, i] -= g
        for k, g in amb.items():
            A[idx[k], idx[k]] += g
            b[idx[k]] += g * T_AMB
        for k, g in cool.items():
            A[idx[k], idx[k]] += g
            b[idx[k]] += g * T_COOL
        Tn = np.linalg.solve(A, b)
        if np.max(np.abs(Tn - T)) < 0.01:
            T = Tn
            break
        T = Tn
    return T


def transient(nodes, cap, idx, G, amb, cool, qfun, T0, t_end=600.0, dt=0.5):
    n = len(nodes)
    T = T0.copy()
    A = np.zeros((n, n))
    for (a, c), g in G.items():
        i, j = idx[a], idx[c]
        A[i, i] += g
        A[j, j] += g
        A[i, j] -= g
        A[j, i] -= g
    bext = np.zeros(n)
    for k, g in amb.items():
        A[idx[k], idx[k]] += g
        bext[idx[k]] += g * T_AMB
    for k, g in cool.items():
        A[idx[k], idx[k]] += g
        bext[idx[k]] += g * T_COOL
    Cm = np.diag(cap)
    M = Cm / dt + A                                   # implicit Euler
    hist = []
    t = 0.0
    while t < t_end:
        b = Cm @ T / dt + qfun(T) + bext
        T = np.linalg.solve(M, b)
        t += dt
        hist.append((t, T.copy()))
    return hist


def main():
    tags = sys.argv[1:] or ["a2t", "h3", "ev1"]           # other designs: keep their entries
    path = os.path.join(HERE, "thermal.json")
    out = json.load(open(path)) if os.path.exists(path) else {}
    for tag in tags:
        P = load_params(tag)
        res = json.load(open(os.path.join(HERE, f"results_{tag}.json")))
        out[tag] = {}
        for config in ("as drawn", "improved"):
            nodes, cap, idx, G, amb, cool, info = build(tag, config, P, res)
            coil_nodes = [i for i, n in enumerate(nodes) if n.endswith("_coil")]
            s_coils = [idx[f"{n}_coil"] for n, *_ in P.layers("stator")]
            r_coils = [idx[f"{n}_coil"] for n, *_ in P.layers("rotor")]
            pm_nodes = [idx[f"{n}_iron"] for n, *_ in P.layers("rotor")] + [idx["end_A"], idx["end_B"]]
            hot = 1.15                                  # hotspot / average winding ratio
            # 1) rated
            T = steady(nodes, idx, G, amb, cool, lambda T: losses(tag, P, res, T, idx))
            rated = {n: float(T[i]) for i, n in enumerate(nodes)}
            # 2) allowed continuous current (avg winding <= 155 C and magnets <= 150 C)
            lo, hi = 0.3, 3.0
            for _ in range(30):
                s = 0.5 * (lo + hi)
                Ts = steady(nodes, idx, G, amb, cool, lambda T: losses(tag, P, res, T, idx, s, 1.0))
                ok = max(Ts[s_coils]) <= LIMIT_COIL_AVG and max(Ts[pm_nodes]) <= LIMIT_PM
                lo, hi = (s, hi) if ok else (lo, s)
            s_cont = lo
            # 3) peak (2x current, boost field) from the rated steady state
            pk = transient(nodes, cap, idx, G, amb, cool,
                           lambda T: losses(tag, P, res, T, idx, 2.0, 2.0), T, t_end=900.0)
            t_lim = None
            for t, Tt in pk:
                if max(Tt[coil_nodes]) * 1.0 >= LIMIT_COIL / hot + 0 or max(Tt[pm_nodes]) >= LIMIT_PM:
                    t_lim = t
                    break
            q = losses(tag, P, res, T, idx)
            out[tag][config] = dict(
                info=info, rated_temps_C=rated, rated_loss_W=float(q.sum()),
                stator_coil_max_C=float(max(T[s_coils])),
                rotor_coil_max_C=float(max(T[r_coils])) if getattr(P, "ROTOR_FIELD", True) else None,
                magnet_max_C=float(max(T[pm_nodes])), drum_C=rated["drum"],
                continuous_current_scale=s_cont,
                J_continuous_A_mm2=P.J_S_RATED * 1e-6 * s_cont,
                peak_seconds_to_limit=t_lim)
            r = out[tag][config]
            print(f"{tag:4s} {config:9s}: rated loss {r['rated_loss_W']:5.0f} W | stator coil {r['stator_coil_max_C']:5.1f} C, "
                  f"rotor coil {r['rotor_coil_max_C'] or float('nan'):5.1f} C, magnets {r['magnet_max_C']:5.1f} C, drum {r['drum_C']:5.1f} C "
                  f"| continuous J {r['J_continuous_A_mm2']:4.1f} A/mm2 ({100 * s_cont:3.0f} % of rated I) | "
                  f"peak (2x I, boost) {'> 900' if t_lim is None else f'{t_lim:5.0f}'} s", flush=True)
            print(f"      G gap {info['G_gap']:.2f} W/K per gap, stator->hub {info['G_stator_hub']:.2f}, "
                  f"rotor->drum {info['G_rotor_drum']:.2f}, drum->amb {info['G_drum_amb']:.2f} "
                  f"(h {info['h_drum']:.0f}), caps {2 * info['G_cap_amb_each']:.2f}, coolant {info['G_coolant_per_stator']:.1f} W/K")
    json.dump(out, open(path, "w"), indent=1)
    print("wrote thermal.json")


if __name__ == "__main__":
    main()
