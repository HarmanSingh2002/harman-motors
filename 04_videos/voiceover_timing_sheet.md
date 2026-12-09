# Voice-over timing sheet: video 1, v1.0.0

Scratch voice: macOS `say -v Daniel -r 170` (no Premium/Enhanced voice or Alex is installed; Daniel, en_GB, matches the script's British spelling). Clips: `scratch_audio/cue_NN_*.aiff`; joined track: `scratch_audio/full_apple_vo.aiff` (579.163 s, layout total 579.163 s). Durations measured with ffprobe.

**Start / End** are the scene boundaries in `video1_apple_timing_preview.mp4`. Each scene's speech starts at **Start**; the Apple voice needs **Apple duration**, then the picture holds for the pause (0.55 s; the end card 4.0 s). Your take should fit within **Start → End**; a slower take means the picture has to be re-timed to your recording.

All performance values are simulated; no prototype has been built. The end card shows github.com/HarmanSingh2002/harman-motors and doi.org/10.5281/zenodo.25025705 (`GITHUB_URL` / `ZENODO_DOI` in `make_videos.py`).

Every number in the narration is read from `01_specs/designs.py` (via `params.py`), the result JSONs in `02_femm/` and the CAD export in `03_cad_renders/designs/<tag>/export/`. Check against the briefed values: all match.

| Cue | Chapter | Scene | Start | End | Scene length | Apple duration | Words | Clip |
|---|---|---|---|---|---|---|---|---|
| 1 | Overview | Three motors, open hardware v1.0.0 | 00:00.000 | 00:42.141 | 42.141 s | 41.591 s | 88 | `cue_01_overview_three_motors_open_hardware_v1_0.aiff` |
| 2 | A2-S | How it works | 00:42.141 | 01:21.681 | 39.540 s | 38.990 s | 105 | `cue_02_a2_s_how_it_works.aiff` |
| 3 | A2-S | Inside a stator disc | 01:21.681 | 01:46.353 | 24.672 s | 24.122 s | 76 | `cue_03_a2_s_inside_a_stator_disc.aiff` |
| 4 | A2-S | Pole switching, slow motion | 01:46.353 | 02:14.656 | 28.304 s | 27.754 s | 78 | `cue_04_a2_s_pole_switching_slow_motion.aiff` |
| 5 | A2-S | Advantages and disadvantages | 02:14.656 | 02:52.043 | 37.387 s | 36.837 s | 77 | `cue_05_a2_s_advantages_and_disadvantages.aiff` |
| 6 | A2-S | Proper use case and why | 02:52.043 | 03:44.573 | 52.530 s | 51.980 s | 123 | `cue_06_a2_s_proper_use_case_and_why.aiff` |
| 7 | S-series | How it works | 03:44.573 | 04:16.552 | 31.979 s | 31.429 s | 85 | `cue_07_s_series_how_it_works.aiff` |
| 8 | S-series | Pole switching through the stack | 04:16.552 | 04:33.845 | 17.292 s | 16.742 s | 53 | `cue_08_s_series_pole_switching_through_the_stac.aiff` |
| 9 | S-series | Advantages and disadvantages | 04:33.845 | 05:30.904 | 57.060 s | 56.510 s | 101 | `cue_09_s_series_advantages_and_disadvantages.aiff` |
| 10 | S-series | Proper use case and why | 05:30.904 | 06:20.676 | 49.772 s | 49.222 s | 120 | `cue_10_s_series_proper_use_case_and_why.aiff` |
| 11 | R4 | How it works | 06:20.676 | 06:48.480 | 27.804 s | 27.254 s | 76 | `cue_11_r4_how_it_works.aiff` |
| 12 | R4 | Pole switching, slow motion | 06:48.480 | 06:56.566 | 8.086 s | 7.536 s | 26 | `cue_12_r4_pole_switching_slow_motion.aiff` |
| 13 | R4 | Advantages and disadvantages | 06:56.566 | 07:55.560 | 58.995 s | 58.445 s | 128 | `cue_13_r4_advantages_and_disadvantages.aiff` |
| 14 | R4 | Proper use case and why | 07:55.560 | 08:29.282 | 33.722 s | 33.172 s | 82 | `cue_14_r4_proper_use_case_and_why.aiff` |
| 15 | Comparison | Side by side | 08:29.282 | 08:54.936 | 25.654 s | 25.104 s | 55 | `cue_15_comparison_side_by_side.aiff` |
| 16 | Comparison | In numbers | 08:54.936 | 09:02.591 | 7.655 s | 7.105 s | 16 | `cue_16_comparison_in_numbers.aiff` |
| 17 | Release v1.0.0 | Files and links | 09:02.591 | 09:39.163 | 36.572 s | 32.572 s | 74 | `cue_17_release_v1_0_0_files_and_links.aiff` |

## Teleprompter

### Cue 1: Overview: Three motors, open hardware v1.0.0

00:00.000 → 00:42.141  ·  Apple voice 41.59 s

This video covers the three motors from our programme that are ready for real work, as published in open hardware release v1.0.0. First, A2-S: a single-stage axial-flux magnet motor for 24/7 HVAC and industrial fan drives. Second, the S-series: the same discs stacked two, three or four deep, S1, S2 and S3, from 4.28 to 8.42 kilowatts. Third, R4: a magnet-free reluctance motor for hot, harsh or rare-earth-free duty. One thing first: all performance values in this video are simulated. No prototype has been built or measured yet.

### Cue 2: A2-S: How it works

00:42.141 → 01:21.681  ·  Apple voice 38.99 s

A2-S is an axial-flux motor with an outer drum rotor. Two stator discs sit on a fixed hollow axle. Each disc has 24 straight-sided teeth of laminated steel with one coil per tooth, and each tooth extends 1.0 millimetre past its coil at both faces, with no overhanging shoe, so the air-gap faces carry no copper. Between the two stators turns one rotor disc of 20 plain iron poles. The only magnets are on the two end caps, backed by iron, and a plain cylindrical drum joins the end caps. So the magnet flux runs straight through the whole stack: magnet, stator, rotor, stator, magnet.

### Cue 3: A2-S: Inside a stator disc

01:21.681 → 01:46.353  ·  Apple voice 24.12 s

Each stator disc is a single casting of mineral-filled epoxy. Its webs grow from the hub ring and stop 1.0 millimetre short of the outer rim; the potting fills that gap and bonds rim, webs, teeth and coils into one rigid disc, cured at room temperature. An aluminium hub spider carries the coil heat into the axle, and a heat pipe in the axle bore takes it on to a finned heatsink at the mount end.

### Cue 4: A2-S: Pole switching, slow motion

01:46.353 → 02:14.656  ·  Apple voice 27.75 s

Here the stack is unrolled and slowed down fifteen hundred times. Red coils are making a north pole, blue ones a south pole, and the colour strength is the current. A six-phase inverter feeds two three-phase sets thirty electrical degrees apart, so the north and south pattern slides along at exactly the rotor's speed. Each iron pole is always pulled towards the next opposite pole ahead of it. Nothing touches and nothing switches mechanically: only the currents change.

### Cue 5: A2-S: Advantages and disadvantages

02:14.656 → 02:52.043  ·  Apple voice 36.84 s

The numbers, all simulated. 22.4 newton metres from 11.24 kilograms is 1.99 newton metres per kilogram. The motor is 94.8 percent efficient, and 93.4 percent with its 400 volt drive, above the IE5 level of 92.6 percent for this power. Torque ripple is only 7.5 percent, so it should run quietly. The weak points: it needs about 0.28 kilograms of rare-earth magnets, a two-bridge six-phase inverter, and air cooling limits continuous torque to about 1.5 times rated.

### Cue 6: A2-S: Proper use case and why

02:52.043 → 03:44.573  ·  Apple voice 51.98 s

Its job: commercial HVAC fans and pumps running around the clock. A fan's torque falls with the square of speed, so the motor lives at part load, and A2-S stays above 93 percent system efficiency from 60 to 100 percent speed. Its outer drum carries the impeller directly and the flat stack fits in the fan inlet. The magnet pull would push the rotor to one side, so the two 6006 bearings are preloaded to 106 newtons, and with long-life grease and airflow cooling the simulated life check passes 50,000 hours even at constant full speed. Two versions: three-phase 400 volts at 3.51 kilowatts, and single-phase 230 volts, capped at 15 amps for a 16 amp breaker, giving 3.16 kilowatts at 1447 rpm.

### Cue 7: S-series: How it works

03:44.573 → 04:16.552  ·  Apple voice 31.43 s

The S-series reuses the A2-S teeth, coils, carriers, rotor poles, end caps and bearings, and simply stacks more of them: two plus one, three plus two, or four plus three discs. Only the axle, the drum length and the number of discs change. Every rotor disc now carries a 1.0 millimetre N40EH magnet on both faces of each iron pole and has no back iron of its own, so each stage brings its own magnet strength. Back iron stays only in the two end caps.

### Cue 8: S-series: Pole switching through the stack

04:16.552 → 04:33.845  ·  Apple voice 16.74 s

In the unrolled four-plus-three stack you can see the same six-phase switching running in every stator at once. The flux goes straight through all the discs in series, and the face magnets on each rotor disc top it up at every stage, so torque grows almost in step with the number of stages.

### Cue 9: S-series: Advantages and disadvantages

04:33.845 → 05:30.904  ·  Apple voice 56.51 s

At 1500 rpm, S1 gives 27.2 newton metres and 4.28 kilowatts, S2 40.4 and 6.35, and S3 53.6 and 8.42, from 11.09, 16.54 and 18.42 kilograms, all from one tooling set. That is 2.45, 2.44 and 2.91 newton metres per kilogram, at 96.1 percent simulated motor efficiency, with torque ripple of 4.6, 4.6 and 4.7 percent against 7.5 for A2-S. The costs: more magnet, up to 0.79 kilograms, and the thin face magnets need a high-coercivity grade, N40EH, to survive twice rated current at 120 degrees. And the middle stators are buried, so heat must leave through the aluminium hub spider.

### Cue 10: S-series: Proper use case and why

05:30.904 → 06:20.676  ·  Apple voice 49.22 s

The thermal check with fan airflow decides the roles, and the limit is bearing temperature. To keep the bearings at 60 degrees around the clock, S1 needs a 1.4 watt per kelvin finned axle heatsink and S2 needs 3.6, both met by their fin packs, so S1 and S2 are 24/7 HVAC and industrial drives. S3 would need 5.8, so it is built without a fin pack and goes to intermittent or liquid-cooled jobs: marine propulsion, light EVs and traction, where its 107 newton metre peak matters. Bearing preload rises with the stack, to 126, 163 and 197 newtons. The same discs can be wound for 48 volts with parallel paths, or for 400 volts with all coils in series.

### Cue 11: R4: How it works

06:20.676 → 06:48.480  ·  Apple voice 27.25 s

R4 is a twelve-eight switched reluctance motor with no magnets. Twelve stator poles each carry a simple coil, and the eight-pole rotor is plain laminated steel. Each phase in turn pulls the nearest rotor poles into line, then switches off just before alignment while the next phase takes over. The radial air gap is only 0.3 millimetres and the poles are short, so very little flux leaks: the aligned flux is several times the unaligned flux.

### Cue 12: R4: Pole switching, slow motion

06:48.480 → 06:56.566  ·  Apple voice 7.54 s

Slowed down: one phase at a time lights up, its flux loops through the rotor, and the rotor steps from phase A to C to B.

### Cue 13: R4: Advantages and disadvantages

06:56.566 → 07:55.560  ·  Apple voice 58.44 s

In the same 210 millimetre envelope as our earlier reluctance motors, R4 makes 18.2 newton metres from 17.4 kilograms, 1.05 newton metres per kilogram, at 92.6 percent simulated motor efficiency, and 91 percent with its silicon-carbide drive. Its aligned to unaligned flux ratio is 4.8, three times better than the flap motors. It beat the synchronous reluctance candidate, which made 12.9 newton metres. Strengths: no magnets, so no rare earths, no demagnetisation and no voltage when it is spun unpowered, and an all-steel rotor that tolerates heat and speed. Weaknesses: 53% of A2-S's torque per kilogram, and torque ripple of 90 percent, or 69 percent at a smoother setting. Phase-overlap current shaping can cancel the ripple, but on a 540 volt bus only up to about 60 rpm.

### Cue 14: R4: Proper use case and why

07:55.560 → 08:29.282  ·  Apple voice 33.17 s

R4 fits where magnets are a liability and some vibration is acceptable: hot process fans and pumps, kiln and oven drives, high-speed blowers, mining and oil-and-gas pumps, and buyers who need a rare-earth-free supply chain. An all-steel rotor cannot demagnetise, and with class-220 insulation the machine can run well above 150 degrees. With no magnets there is no voltage at the terminals if the load drives it, which keeps faults simple. It is not the choice for quiet HVAC: that remains A2-S.

### Cue 15: Comparison: Side by side

08:29.282 → 08:54.936  ·  Apple voice 25.10 s

Side by side. A2-S is the efficient, quiet 3.5 kilowatt workhorse. The S-series scales the same parts up to 8.42 kilowatts. R4 gives up torque per kilogram to drop the magnets entirely and survive heat. Pick by the job: around-the-clock fans, A2-S; more power from the same tooling, the S-series; hot, harsh or rare-earth-free, R4.

### Cue 16: Comparison: In numbers

08:54.936 → 09:02.591  ·  Apple voice 7.11 s

The same comparison as charts: torque per kilogram, efficiency, and torque ripple, one measure per panel.

### Cue 17: Release v1.0.0: Files and links

09:02.591 → 09:39.163  ·  Apple voice 32.57 s

Everything in this video is open hardware: CAD, lamination drawings, bills of materials, the winding guide, and the simulation scripts and results. Hardware files are under the CERN Open Hardware Licence, weakly reciprocal, version 2; code under the MIT licence; and documents and videos under Creative Commons Attribution 4.0. The repository and the archived release are linked on screen. And once more: all performance values are simulated, and no prototype has been built yet.
