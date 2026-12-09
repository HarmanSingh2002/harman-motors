"""
Finned axle heatsink sizing (A2-S, S1, S2): the thermal studies (a2s_hvac.py,
s_series_report.py) need a conductance G_HS from the axle node to the fan air of
>= 2.1 / 1.4 / 3.6 W/K for 60 C bearings at continuous full speed (40 C ambient).

A stainless (17-4PH, k 18 W/mK) axle cannot deliver that by conduction alone
(~0.2-0.5 W/K along the axle), so the chain is:
  stator hub -> axle wall radially into the bore  (2 pi k L / ln(r_o / r_pipe), per stator disc)
  -> Ø14 copper-water heat pipe in the axle bore  (R 0.05 K/W, typical sintered-wick, 150-250 mm)
  -> soldered aluminium heatsink base sleeve        (~30 W/K)
  -> annular disc fins, 6063 aluminium, 1.5 mm, Ø170, in the fan inlet air
     (h ~40 W/m^2K at 6 m/s, fin efficiency 0.70)
Leads leave in a 3 x 4 mm keyway along the axle OD under the hub (also keys the hub).
Writes 02_femm/axle_heatsink.json and prints the fin count per design.
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
K_SS, R_O, R_PIPE, L_DISC = 18.0, 15.0e-3, 7.0e-3, 20.0e-3
G_PIPE, G_BASE = 1 / 0.05, 30.0
H, ETA, T_FIN = 40.0, 0.70, 1.5e-3
D_FIN, R_FIN_I = 0.170, 0.021
PITCH = 7.0e-3
TARGETS = {"a2s": (2.1, 2), "s1": (1.4, 2), "s2": (3.6, 3)}


def chain(n_discs, n_fins):
    g_rad = n_discs * 2 * math.pi * K_SS * L_DISC / math.log(R_O / R_PIPE)
    a_fin = 2 * math.pi / 4 * (D_FIN ** 2 - (2 * R_FIN_I) ** 2)
    g_fin = ETA * H * a_fin * n_fins
    g = 1 / (1 / g_rad + 1 / G_PIPE + 1 / G_BASE + 1 / g_fin)
    return dict(G_total=g, G_radial=g_rad, G_pipe=G_PIPE, G_base=G_BASE, G_fins=g_fin, fin_area_m2=a_fin * n_fins)


def main():
    out = {}
    for tag, (target, nd) in TARGETS.items():
        n = 1
        while chain(nd, n)["G_total"] < 1.1 * target and n < 40:     # 10 % margin
            n += 1
        c = chain(nd, n)
        m_fin = math.pi / 4 * (D_FIN ** 2 - (2 * R_FIN_I) ** 2) * T_FIN * 2700 * n
        out[tag] = dict(target_W_per_K=target, n_fins=n, fin_D_mm=D_FIN * 1e3, fin_t_mm=T_FIN * 1e3,
                        pitch_mm=PITCH * 1e3, length_mm=n * PITCH * 1e3 + 6.0, fin_mass_kg=m_fin, **c,
                        heat_pipe="Ø14 sintered copper-water, R 0.05 K/W", meets=c["G_total"] >= target)
        print(f"{tag}: {n} fins Ø{D_FIN * 1e3:.0f} x {T_FIN * 1e3:.1f} mm @ {PITCH * 1e3:.0f} mm -> G {c['G_total']:.2f} W/K "
              f"(target {target}; radial {c['G_radial']:.1f}, pipe {G_PIPE:.0f}, base {G_BASE:.0f}, fins {c['G_fins']:.1f}), "
              f"fins {m_fin:.2f} kg")
    json.dump(out, open(os.path.join(HERE, "axle_heatsink.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
