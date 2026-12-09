# R&D journey: A2-T · H3 · 3R · 3E

Narration script with timestamps (mm:ss), voice: macOS `say` (Samantha).


## Overview

**[00:00] The R&D prototypes, honestly**  
This video is the research side: the prototypes that taught us what works, with their real simulated results. A2-T and H3, the wound-field and hybrid axial machines that were stepping stones to A2-S and the S-series. 3R, a magnet-free transverse-flux motor where iron flaps wrap ring-coil electromagnets. And 3E, a single layer of separate C-core electromagnets with iron flaps, built in a twelve-eight version with few electromagnets and a twenty-four-sixteen version with many. At the end we explain the one problem that held both magnet-free sketches back.


## A2-T & H3

**[00:33] How they work**  
A2-T has the same stator discs as A2-S, but its rotor poles carry DC field coils, fed without contact through an inductive power link. Turning the field current up or down changes the magnet strength by roughly five to eleven percent. H3 stacks three stators and two rotors, and adds magnets on both faces of each rotor disc on top of the field coils.

**[00:55] Pole switching, slow motion**  
The stator switching is the same six-phase sliding pattern. The difference is in the rotor: the copper around each rotor pole makes its own north or south with DC current, so the rotor's strength can be tuned while it runs.

**[01:07] Advantages and disadvantages**  
A2-T makes 20.4 newton metres from 11.3 kilograms, 1.80 newton metres per kilogram, at 94.5 percent, with 9.2 percent ripple. H3 makes 36.1 newton metres from 16.5 kilograms, 2.19 per kilogram, at 94.6 percent and 7.8 percent ripple. Their price is complexity: a rotating power link, rotor electronics, and field-coil heat inside the rotor. Dropping the field coils gave A2-S more torque per kilogram for less hardware.

**[01:42] Where they fit and why**  
A2-T stays our prototype master for research into field control, which could suit generators that must hold voltage over a wide speed range. H3 proved that face magnets let stages add up almost linearly, and that is exactly the idea the S-series uses, without the field coils.


## 3R

**[02:00] How it works**  
3R removes the magnets. Each phase is one ring coil inside a row of laminated C-cores, and iron flaps on the rotor wrap around each core. When a ring is energised it pulls its flaps into line with the cores, then the next ring takes over. Three rings in a row make three phases.

**[02:17] Pole switching, slow motion**  
Slowed down, the rings fire in turn, A, B, C. The faint circles are leakage: flux that circles the ring coil without ever crossing a flap.

**[02:26] Advantages and disadvantages**  
The best 3R makes 5.9 newton metres from 9.6 kilograms, 0.62 newton metres per kilogram, at 73 percent motor efficiency, and the torque ripples by 71 percent. Iron loss alone is 253 watts, because the flaps switch at 600 hertz. It is simple and has no magnets, but it is far behind A2-S.

**[02:49] Where it fits and why**  
There is no commercial job where 3R beats existing motors. Its value is what it taught us: ring coils leak too much flux.


## 3E

**[02:57] How it works**  
3E puts everything in one layer: a circle of separate C-core electromagnets, each with its own coil, and iron flaps that wrap each core. The few version has 12 electromagnets and 8 flaps; the many version has 24 and 16.

**[03:12] Pole switching, slow motion**  
In slow motion, the phases fire around the circle in turn, and each burst pulls the nearest flaps into line. The many version takes smaller, faster steps.

**[03:22] Advantages and disadvantages**  
Few, twelve-eight: 10.4 newton metres, 0.98 newton metres per kilogram on the CAD mass, 83 percent efficient with its drive, and 117 percent ripple. Many, twenty-four-sixteen: 8.2 newton metres, 0.91 per kilogram, 82 percent and 97 percent ripple. Better than 3R, still well behind A2-S. To reduce torque at the same speed, the few version works best by rewiring its coils from parallel to series, and the many version by switching opposite pairs off.

**[03:56] Where it fits and why**  
Like 3R, 3E has no job where it beats an existing motor, but it narrowed the problem down to a single number.


## Why they pulse

**[04:03] The aligned-to-unaligned flux ratio**  
Here is that number. A reluctance motor makes torque from the change in flux between the unaligned and aligned positions. In 3R the aligned flux was only 1.2 to 1.5 times the unaligned flux, and in 3E 1.7 to 1.8 times, because so much flux leaks around the coils whatever the rotor does. So each stroke yields only a small useful swing, and it arrives in short bursts. That gives pulsing torque of 71 to 117 percent, needs more current for each newton metre, and lowers efficiency. Our radial twelve-eight switched reluctance design with a 0.3 millimetre air gap reaches 4.8, which is why R4 went radial.


## Comparison

**[04:43] All R&D prototypes**  
All the prototypes side by side. The magnet machines A2-T and H3 sit near two newton metres per kilogram and 95 percent. The magnet-free ring and flap sketches stay below one newton metre per kilogram, with ripple near or above 100 percent. Each one was a useful step, and their lessons became A2-S, the S-series and R4.

**[05:04] In numbers**  
And as charts: torque per kilogram, efficiency and ripple.

