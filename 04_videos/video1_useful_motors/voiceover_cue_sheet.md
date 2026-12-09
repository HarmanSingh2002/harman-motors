# Voice-over cue sheet: video1_useful_motors (v1.0.0)

Picture: `../video1_apple_timing_preview.mp4`, 1920×1080, 60 fps, 09:39.163 long (579.163 s), with the Apple scratch voice (Daniel, 170 wpm) muxed in for timing. The captions are burned in and follow this script. Exact per-cue Apple durations and a teleprompter view are in `../voiceover_timing_sheet.md`.

All performance values are simulated; no prototype has been built. The end card carries the placeholders `[GITHUB_URL]` and `[ZENODO_DOI]`; set them in `make_videos.py` after publishing v1.0.0 and re-render.

Each scene runs from **Start** to **End**. The scratch voice fills **Start → Speech end**, then the picture holds. Your take for a scene must fit before its **End**.

| # | Chapter | Scene | Start | End | Length | Speech end (Apple) |
|---|---|---|---|---|---|---|
| 1 | Overview | Three motors, open hardware v1.0.0 | 00:00.000 | 00:42.141 | 42.14 s | 00:41.591 |
| 2 | A2-S | How it works | 00:42.141 | 01:21.681 | 39.54 s | 01:21.131 |
| 3 | A2-S | Inside a stator disc | 01:21.681 | 01:46.353 | 24.67 s | 01:45.803 |
| 4 | A2-S | Pole switching, slow motion | 01:46.353 | 02:14.656 | 28.30 s | 02:14.106 |
| 5 | A2-S | Advantages and disadvantages | 02:14.656 | 02:52.043 | 37.39 s | 02:51.493 |
| 6 | A2-S | Proper use case and why | 02:52.043 | 03:44.573 | 52.53 s | 03:44.023 |
| 7 | S-series | How it works | 03:44.573 | 04:16.552 | 31.98 s | 04:16.002 |
| 8 | S-series | Pole switching through the stack | 04:16.552 | 04:33.845 | 17.29 s | 04:33.295 |
| 9 | S-series | Advantages and disadvantages | 04:33.845 | 05:30.904 | 57.06 s | 05:30.354 |
| 10 | S-series | Proper use case and why | 05:30.904 | 06:20.676 | 49.77 s | 06:20.126 |
| 11 | R4 | How it works | 06:20.676 | 06:48.480 | 27.80 s | 06:47.930 |
| 12 | R4 | Pole switching, slow motion | 06:48.480 | 06:56.566 | 8.09 s | 06:56.016 |
| 13 | R4 | Advantages and disadvantages | 06:56.566 | 07:55.560 | 58.99 s | 07:55.010 |
| 14 | R4 | Proper use case and why | 07:55.560 | 08:29.282 | 33.72 s | 08:28.732 |
| 15 | Comparison | Side by side | 08:29.282 | 08:54.936 | 25.65 s | 08:54.386 |
| 16 | Comparison | In numbers | 08:54.936 | 09:02.591 | 7.66 s | 09:02.041 |
| 17 | Release v1.0.0 | Files and links | 09:02.591 | 09:39.163 | 36.57 s | 09:35.163 |

## Script by scene

### 1. Overview: Three motors, open hardware v1.0.0  (00:00.000 – 00:42.141)

This video covers the three motors from our programme that are ready for real work, as published in open hardware release v1.0.0. First, A2-S: a single-stage axial-flux magnet motor for 24/7 HVAC and industrial fan drives. Second, the S-series: the same discs stacked two, three or four deep, S1, S2 and S3, from 4.28 to 8.42 kilowatts. Third, R4: a magnet-free reluctance motor for hot, harsh or rare-earth-free duty. One thing first: all performance values in this video are simulated. No prototype has been built or measured yet.

### 2. A2-S: How it works  (00:42.141 – 01:21.681)

A2-S is an axial-flux motor with an outer drum rotor. Two stator discs sit on a fixed hollow axle. Each disc has 24 straight-sided teeth of laminated steel with one coil per tooth, and each tooth extends 1.0 millimetre past its coil at both faces, with no overhanging shoe, so the air-gap faces carry no copper. Between the two stators turns one rotor disc of 20 plain iron poles. The only magnets are on the two end caps, backed by iron, and a plain cylindrical drum joins the end caps. So the magnet flux runs straight through the whole stack: magnet, stator, rotor, stator, magnet.

### 3. A2-S: Inside a stator disc  (01:21.681 – 01:46.353)

Each stator disc is a single casting of mineral-filled epoxy. Its webs grow from the hub ring and stop 1.0 millimetre short of the outer rim; the potting fills that gap and bonds rim, webs, teeth and coils into one rigid disc, cured at room temperature. An aluminium hub spider carries the coil heat into the axle, and a heat pipe in the axle bore takes it on to a finned heatsink at the mount end.

### 4. A2-S: Pole switching, slow motion  (01:46.353 – 02:14.656)

Here the stack is unrolled and slowed down fifteen hundred times. Red coils are making a north pole, blue ones a south pole, and the colour strength is the current. A six-phase inverter feeds two three-phase sets thirty electrical degrees apart, so the north and south pattern slides along at exactly the rotor's speed. Each iron pole is always pulled towards the next opposite pole ahead of it. Nothing touches and nothing switches mechanically: only the currents change.

### 5. A2-S: Advantages and disadvantages  (02:14.656 – 02:52.043)

The numbers, all simulated. 22.4 newton metres from 11.24 kilograms is 1.99 newton metres per kilogram. The motor is 94.8 percent efficient, and 93.4 percent with its 400 volt drive, above the IE5 level of 92.6 percent for this power. Torque ripple is only 7.5 percent, so it should run quietly. The weak points: it needs about 0.28 kilograms of rare-earth magnets, a two-bridge six-phase inverter, and air cooling limits continuous torque to about 1.5 times rated.

### 6. A2-S: Proper use case and why  (02:52.043 – 03:44.573)

Its job: commercial HVAC fans and pumps running around the clock. A fan's torque falls with the square of speed, so the motor lives at part load, and A2-S stays above 93 percent system efficiency from 60 to 100 percent speed. Its outer drum carries the impeller directly and the flat stack fits in the fan inlet. The magnet pull would push the rotor to one side, so the two 6006 bearings are preloaded to 106 newtons, and with long-life grease and airflow cooling the simulated life check passes 50,000 hours even at constant full speed. Two versions: three-phase 400 volts at 3.51 kilowatts, and single-phase 230 volts, capped at 15 amps for a 16 amp breaker, giving 3.16 kilowatts at 1447 rpm.

### 7. S-series: How it works  (03:44.573 – 04:16.552)

The S-series reuses the A2-S teeth, coils, carriers, rotor poles, end caps and bearings, and simply stacks more of them: two plus one, three plus two, or four plus three discs. Only the axle, the drum length and the number of discs change. Every rotor disc now carries a 1.0 millimetre N40EH magnet on both faces of each iron pole and has no back iron of its own, so each stage brings its own magnet strength. Back iron stays only in the two end caps.

### 8. S-series: Pole switching through the stack  (04:16.552 – 04:33.845)

In the unrolled four-plus-three stack you can see the same six-phase switching running in every stator at once. The flux goes straight through all the discs in series, and the face magnets on each rotor disc top it up at every stage, so torque grows almost in step with the number of stages.

### 9. S-series: Advantages and disadvantages  (04:33.845 – 05:30.904)

At 1500 rpm, S1 gives 27.2 newton metres and 4.28 kilowatts, S2 40.4 and 6.35, and S3 53.6 and 8.42, from 11.09, 16.54 and 18.42 kilograms, all from one tooling set. That is 2.45, 2.44 and 2.91 newton metres per kilogram, at 96.1 percent simulated motor efficiency, with torque ripple of 4.6, 4.6 and 4.7 percent against 7.5 for A2-S. The costs: more magnet, up to 0.79 kilograms, and the thin face magnets need a high-coercivity grade, N40EH, to survive twice rated current at 120 degrees. And the middle stators are buried, so heat must leave through the aluminium hub spider.

### 10. S-series: Proper use case and why  (05:30.904 – 06:20.676)

The thermal check with fan airflow decides the roles, and the limit is bearing temperature. To keep the bearings at 60 degrees around the clock, S1 needs a 1.4 watt per kelvin finned axle heatsink and S2 needs 3.6, both met by their fin packs, so S1 and S2 are 24/7 HVAC and industrial drives. S3 would need 5.8, so it is built without a fin pack and goes to intermittent or liquid-cooled jobs: marine propulsion, light EVs and traction, where its 107 newton metre peak matters. Bearing preload rises with the stack, to 126, 163 and 197 newtons. The same discs can be wound for 48 volts with parallel paths, or for 400 volts with all coils in series.

### 11. R4: How it works  (06:20.676 – 06:48.480)

R4 is a twelve-eight switched reluctance motor with no magnets. Twelve stator poles each carry a simple coil, and the eight-pole rotor is plain laminated steel. Each phase in turn pulls the nearest rotor poles into line, then switches off just before alignment while the next phase takes over. The radial air gap is only 0.3 millimetres and the poles are short, so very little flux leaks: the aligned flux is several times the unaligned flux.

### 12. R4: Pole switching, slow motion  (06:48.480 – 06:56.566)

Slowed down: one phase at a time lights up, its flux loops through the rotor, and the rotor steps from phase A to C to B.

### 13. R4: Advantages and disadvantages  (06:56.566 – 07:55.560)

In the same 210 millimetre envelope as our earlier reluctance motors, R4 makes 18.2 newton metres from 17.4 kilograms, 1.05 newton metres per kilogram, at 92.6 percent simulated motor efficiency, and 91 percent with its silicon-carbide drive. Its aligned to unaligned flux ratio is 4.8, three times better than the flap motors. It beat the synchronous reluctance candidate, which made 12.9 newton metres. Strengths: no magnets, so no rare earths, no demagnetisation and no voltage when it is spun unpowered, and an all-steel rotor that tolerates heat and speed. Weaknesses: 53% of A2-S's torque per kilogram, and torque ripple of 90 percent, or 69 percent at a smoother setting. Phase-overlap current shaping can cancel the ripple, but on a 540 volt bus only up to about 60 rpm.

### 14. R4: Proper use case and why  (07:55.560 – 08:29.282)

R4 fits where magnets are a liability and some vibration is acceptable: hot process fans and pumps, kiln and oven drives, high-speed blowers, mining and oil-and-gas pumps, and buyers who need a rare-earth-free supply chain. An all-steel rotor cannot demagnetise, and with class-220 insulation the machine can run well above 150 degrees. With no magnets there is no voltage at the terminals if the load drives it, which keeps faults simple. It is not the choice for quiet HVAC: that remains A2-S.

### 15. Comparison: Side by side  (08:29.282 – 08:54.936)

Side by side. A2-S is the efficient, quiet 3.5 kilowatt workhorse. The S-series scales the same parts up to 8.42 kilowatts. R4 gives up torque per kilogram to drop the magnets entirely and survive heat. Pick by the job: around-the-clock fans, A2-S; more power from the same tooling, the S-series; hot, harsh or rare-earth-free, R4.

### 16. Comparison: In numbers  (08:54.936 – 09:02.591)

The same comparison as charts: torque per kilogram, efficiency, and torque ripple, one measure per panel.

### 17. Release v1.0.0: Files and links  (09:02.591 – 09:39.163)

Everything in this video is open hardware: CAD, lamination drawings, bills of materials, the winding guide, and the simulation scripts and results. Hardware files are under the CERN Open Hardware Licence, weakly reciprocal, version 2; code under the MIT licence; and documents and videos under Creative Commons Attribution 4.0. The repository and the archived release are linked on screen. And once more: all performance values are simulated, and no prototype has been built yet.

## Muxing your recording

Record one continuous track (WAV, 48 kHz) that starts at 00:00.000. Replace the scratch audio with it:

```
ffmpeg -i video1_apple_timing_preview.mp4 -i my_voiceover.wav -map 0:v:0 -map 1:a:0 -c:v copy -c:a aac -b:a 192k -shortest -movflags +faststart video1_my_voice.mp4
```

If you record each scene separately, pad each take to its scene **Length** and join them in order:

```
ffmpeg -f concat -safe 0 -i scenes.txt -ar 48000 -ac 2 my_voiceover.wav
```
`scenes.txt` lists one `file 'scene_NN.wav'` line per scene.
