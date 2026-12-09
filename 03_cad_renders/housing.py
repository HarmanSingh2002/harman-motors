"""
Housing and mechanical parts of the axial Harman motor.  The housing is the
rotating drum (outer rotor): shell, two end caps, output flange.  Also here:
main bearings, the non-magnetic tip balls that run in the railings
(sketch items 13-17), the fixed mount flange and the rotor rectifier board.

Run:  python 03_cad_renders/housing.py
"""
import cadquery as cq

from cad_common import compound, P, Part, ball_ring, export_parts, revolve, ring, val

L = P.L_STACK


def end_cap(mirror=False):
    """End cap A (z < 0 side); mirror=True gives end cap B."""
    r_bore = P.BRG_OD / 2
    z_lip = P.Z_BRG_A[0]                       # bearing outer race seats against the lip
    z_rim = P.BACK_IRON_T + P.PM_T             # rim spacer reaches the first drum rail
    z_out = min(P.Z_DRUM_0, z_lip - 1.5)       # a bearing wider than the cap sits in a boss
    boss = [(r_bore + P.BRG_BOSS_WALL, z_out), (r_bore + P.BRG_BOSS_WALL, P.Z_DRUM_0)] \
        if z_out < P.Z_DRUM_0 - 1e-9 else []
    prof = [(r_bore - 2.5, z_out)] + boss + [(P.R_DRUM_O, P.Z_DRUM_0), (P.R_DRUM_O, 0.0),
            (P.R_DRUM_I, 0.0), (P.R_DRUM_I, z_rim), (P.R_BACK_IRON_O, z_rim),
            (P.R_BACK_IRON_O, 0.0), (P.R_BACK_IRON_I, 0.0),
            (P.R_BACK_IRON_I, P.BACK_IRON_T), (r_bore, P.BACK_IRON_T),
            (r_bore, z_lip), (r_bore - 2.5, z_lip)]
    if mirror:
        prof = [(r, L - z) for r, z in prof]
    return revolve(prof)


def bearing(z0, z1):
    r_i, r_o = P.BRG_ID / 2, P.BRG_OD / 2
    t = P.BRG_RACE_T
    races = cq.Compound.makeCompound([ring(r_i, r_i + t, z0, z1), ring(r_o - t, r_o, z0, z1)])
    balls = ball_ring(0.5 * (r_i + r_o), P.BRG_BALL_D, P.BRG_N_BALLS, 0.5 * (z0 + z1))
    return races, balls


def mount_flange(z_face):
    """Fixed flange clamped on the axle; z_face is the face carrying the IPT transmitter."""
    plate = ring(P.R_AXLE_O, P.R_FLANGE_O, z_face - P.FLANGE_T, z_face)
    hub = ring(P.R_AXLE_O, P.R_FLANGE_HUB, z_face - P.FLANGE_T - P.FLANGE_HUB_L,
               z_face - P.FLANGE_T)
    return plate.fuse(hub).clean()


def output_flange():
    z0 = P.Z_DRUM_1
    r_mid = 0.5 * sum(P.R_OUT_FLANGE)
    return val(cq.Workplane("XY").workplane(offset=z0)
               .circle(P.R_OUT_FLANGE[1]).circle(P.R_OUT_FLANGE[0]).extrude(P.OUT_FLANGE_T)
               .faces(">Z").workplane().polygon(6, 2 * r_mid, forConstruction=True)
               .vertices().hole(5.5))


def build():
    parts = []
    parts.append(Part("drum_shell", ring(P.R_DRUM_I, P.R_DRUM_O, 0.0, L), "alu", "rotor", "shell"))
    parts.append(Part("end_cap_A", end_cap(False), "alu", "rotor", "cap_A"))
    parts.append(Part("end_cap_B", end_cap(True), "alu", "rotor", "cap_B"))
    parts.append(Part("output_flange", output_flange(), "alu", "rotor", "cap_B"))
    for end, (z0, z1) in (("A", P.Z_BRG_A), ("B", P.Z_BRG_B)):
        races, balls = bearing(z0, z1)
        parts.append(Part(f"bearing_{end}_races", races, "race", "rotor", f"cap_{end}"))
        parts.append(Part(f"bearing_{end}_balls", balls, "ball", "rotor", f"cap_{end}"))
        if P.BRG_ID / 2 > P.R_AXLE_O + 1e-6:       # bearing seat sleeve on a thinner axle tube
            parts.append(Part(f"bearing_{end}_sleeve", ring(P.R_AXLE_O, P.BRG_ID / 2, z0, z1),
                              "axle", "stator", f"cap_{end}"))
    # tip balls: outer rings around the stator discs, inner rings inside the rotor discs
    for name, z0, z1 in (P.layers("stator") if P.TIP_BALLS else []):
        parts.append(Part(f"{name}_tip_balls",
                          ball_ring(P.R_BALL_O, P.BALL_D, P.N_BALLS_O, 0.5 * (z0 + z1)),
                          "ball", "rotor", name))
    for name, z0, z1 in (P.layers("rotor") if P.TIP_BALLS else []):
        parts.append(Part(f"{name}_tip_balls",
                          ball_ring(P.R_BALL_I, P.BALL_D, P.N_BALLS_I, 0.5 * (z0 + z1)),
                          "ball", "rotor", name))
    # fixed side: mount flange behind the IPT transmitter, spacer to bearing A, lock nut
    if P.ROTOR_FIELD:
        z_tx_back = (P.Z_DRUM_0 - P.IPT_FERRITE_T - P.IPT_COIL_T - P.IPT_GAP
                     - P.IPT_COIL_T - P.IPT_FERRITE_T)
    else:                              # A2-S: no IPT -- flange 3 mm clear of the rotating cap
        z_tx_back = min(P.Z_DRUM_0, P.Z_BRG_A[0] - 1.5) - 3.0
    parts.append(Part("mount_flange", mount_flange(z_tx_back), "alu_fixed", "stator", "mount"))
    parts.append(Part("axle_spacer_mount",
                      ring(P.R_AXLE_O, P.BRG_ID / 2 + 2.5, z_tx_back, P.Z_BRG_A[0]),
                      "axle", "stator", "mount"))
    if P.HS_N_FINS > 0:                # finned axle heatsink outboard of the mount-flange hub
        z1 = z_tx_back - P.FLANGE_T - P.FLANGE_HUB_L - 1.0
        z0 = z1 - P.HS_N_FINS * P.HS_PITCH - 2.0
        r_b = P.R_AXLE_O + P.HS_BASE_T
        parts.append(Part("axle_heatsink_base", ring(P.R_AXLE_O, r_b, z0, z1), "alu_fixed", "stator", "mount"))
        fins = [ring(r_b, P.HS_FIN_D / 2, z0 + 1.0 + k * P.HS_PITCH, z0 + 1.0 + k * P.HS_PITCH + P.HS_FIN_T)
                for k in range(P.HS_N_FINS)]
        parts.append(Part("axle_heatsink_fins", compound(fins), "alu_fixed", "stator", "mount"))
        z_far = P.layers("stator")[-1][2]
        parts.append(Part("axle_heat_pipe", ring(P.HS_PIPE_D / 2 - 1.0, P.HS_PIPE_D / 2, z0 + 1.0, z_far),
                          "heat_pipe", "stator", "mount"))
    parts.append(Part("axle_locknut",
                      ring(P.R_AXLE_O, P.BRG_ID / 2 + 5.0, P.Z_BRG_B[1], P.Z_BRG_B[1] + 6.0),
                      "axle", "stator", "cap_B"))
    if not P.ROTOR_FIELD:              # A2-S: no rotor electronics
        return parts + optical_link()
    # rotor-side rectifier board for the IPT receiver
    parts.append(Part("rectifier_pcb",
                      ring(P.R_RECT_PCB[0], P.R_RECT_PCB[1], P.Z_DRUM_0 - 1.6, P.Z_DRUM_0),
                      "pcb", "rotor", "cap_A"))
    # rotor H-bridge board for switched rotor coils (Pass 4), under the rectifier
    z_drv1 = P.Z_DRUM_0 - 1.6 - 0.2
    parts.append(Part("rotor_driver_pcb",
                      ring(P.R_ROTOR_DRIVER_PCB[0], P.R_ROTOR_DRIVER_PCB[1],
                           z_drv1 - P.ROTOR_PCB_T, z_drv1),
                      "pcb", "rotor", "cap_A"))
    parts += optical_link()
    return parts


def optical_link():
    """On-axis IR sync link at the free axle end (side B): stationary
    transceiver in the axle bore, rotating transceiver in a cup on the
    output flange.  A2-S (no rotor electronics): the same place holds an
    absolute magnetic encoder -- diametral magnet in the cup, sensor chip in
    the axle bore."""
    z_axle = P.Z_AXLE_1
    z_pcb0 = z_axle + P.OPT_GAP
    z_pcb1 = z_pcb0 + P.ROTOR_PCB_T
    z_cap1 = z_pcb1 + P.OPT_CAP_T
    z_flange = P.Z_DRUM_1 + P.OUT_FLANGE_T
    cup = ring(P.OPT_CAP_R[0], P.OPT_CAP_R[1], z_flange, z_pcb1).fuse(
        ring(0.0, P.OPT_CAP_R[1], z_pcb1, z_cap1)).clean()
    stator_tx = val(cq.Workplane("XY").workplane(offset=z_axle - P.OPT_STATOR_TX_L - 1.0)
                    .circle(P.OPT_STATOR_TX_R).extrude(P.OPT_STATOR_TX_L))
    rotor_tx = val(cq.Workplane("XY").workplane(offset=z_pcb0)
                   .circle(P.OPT_ROTOR_PCB_R).extrude(P.ROTOR_PCB_T))
    if not P.ROTOR_FIELD:
        magnet = val(cq.Workplane("XY").workplane(offset=z_pcb0).circle(4.0).extrude(P.ROTOR_PCB_T))
        return [Part("encoder_cap", cup, "alu", "rotor", "cap_B"),
                Part("encoder_magnet", magnet, "pm_n", "rotor", "cap_B"),
                Part("encoder_sensor", stator_tx, "pcb", "stator", "cap_B")]
    return [Part("optical_cap", cup, "alu", "rotor", "cap_B"),
            Part("optical_rotor_transceiver", rotor_tx, "optic", "rotor", "cap_B"),
            Part("optical_stator_transceiver", stator_tx, "optic", "stator", "cap_B")]


if __name__ == "__main__":
    export_parts("housing", build())
