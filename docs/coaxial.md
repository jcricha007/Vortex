# Coaxial flow

Enable the second rotor in the workbench or add `--spacing 0.25 0.4 --rotation -1` to a run. Spacing is axial separation divided by radius. The two disks share a cylindrical domain and radius. Both impart axial momentum and signed angular momentum. For fractional axial locations Vortex uses the same linear weights to sample and distribute forces. The steady solver does not resolve phase.

The primary axis points along +Z for rotation +1. Each stage's signed angular velocity follows the right-hand rule about +Z. Flow is positive downstream. Pitch is positive for propulsive loading in the stage's own frame. A downstream rotor inherits its parent's geometry and operating point unless overridden. It defaults to opposite rotation. The following optional case field places it at 0.35 R.

```json
"secondary": {
  "enabled": true, "spacing_R": 0.35, "rotation": -1,
  "rpm": 1250, "collective_deg": 8, "phase_deg": 30
}
```

Set enabled to false to reproduce isolated flow. Optional secondary fields include blade_count, root_cutout, sections, polar and polar_grid. Positive torque is torque imparted to the air about +Z. System torque adds signed torques. Shaft power sums each signed torque times that stage's signed angular speed. System coefficients use the primary tip speed and one disk area. Individual stages use their own speed. The BEMT reference always represents the isolated primary.

The output contains stage summaries, signed loads in the history, upper rings in rings.csv and lower rings in rings-2.csv. The convergence check requires every stage's thrust and torque to settle. A negative downstream shaft power or flow reversal requires review.

## Compare with isolated rotors

Select **Nagashima · 80 mm coaxial** or enable two stages. Under **Coaxial
interaction**, leave spacing blank for the current gap or enter up to 12
comma-separated z/R values. Choose **Compare isolated rotors**. The
optional direction comparison reverses the downstream rotation while
preserving pitch in the local propulsive frame. It assumes the
corresponding handed blade is available.

```sh
python -m vortex.interaction examples/nagashima.json --out results/nagashima
python -m vortex.interaction examples/nagashima.json --spacing 0.21052631578947367 .3 .4 .6 .8 1 --hands -1 1 --cells 12 --out results/gaps
```

The first isolate removes R2. The second uses R2's resolved profile,
speed, geometry, collective and hand at the common disk origin. Both
isolates use the pair's absolute effective viscosity, including when
the two speeds differ. Isolates are reused across gaps. Six spacings
in both directions require 15 solves.

Thrust and power ratios divide the paired total by the sum of the two
isolated values. R1 share divides upper thrust by pair thrust. A smaller
power ratio alone cannot establish a saving at equal thrust. Review
stages.csv for separate controls, loads and changes. Profiles.csv
compares signed swirl and torque, axial speed, incidence and thrust
at corresponding annuli. Positive swirl is about +Z. Review flags on
any of the three solves suppress the ratios and scored differences.
Use the wake model separately for phase and passage timing.

## Nagashima hover comparison

[NASA TP 3675, Figure 27](https://ntrs.nasa.gov/api/citations/19970015550/downloads/19970015550.pdf)
reports CT of 0.0059 and 0.0038 at 80 mm spacing and about 123 m/s tip speed.
[Lee, Yee and Oh, Figure 7](https://www.jstage.jst.go.jp/article/tjsass/52/177/52_177_168/_pdf)
describe the 9° upper and 10° lower test settings. Vortex holds these
settings fixed without trimming to the measurements. Each rotor has two
untwisted blades with 60 mm chord, 380 mm radius and 3,100 rpm. A generic
section law represents NACA 0012. The 21% root cutout and air properties
are assumptions. At tip Mach 0.363, compressibility is a limitation.

Only the measured direction, geometry, spacing and operating point receive
reference values. At 12 cells/R, counter-rotation retained 77.68% of summed
isolated thrust and 88.37% of power. Co-rotation retained 74.85% and 85.44%.
These ratios come from the model. Only the counter-rotating rotor thrust
coefficients have a measured comparison here.

At 32 cells/R, upper CT was 0.005190 (−12.03%) and lower CT was
0.004061 (+6.86%). Together they were 4.63% low. The smaller combined
error masks the stage disagreement. The lower CT rose between 24 and 32
cells/R after falling from 8 to 24. At 40 cells/R the pair settled but
both isolated stages reached the step limit at 9,500 and again at 10,000.
Their ratios remain withheld. Do not infer grid independence or
select an optimum gap from this sweep.

## Earlier hover example

An exploratory 8-cell/R comparison used the 1,250 rpm hover case. At 0.25 R separation, the co-rotating pair gave 770.16 N and the counter-rotating pair 800.57 N. At 0.40 R these became 776.02 N and 807.44 N. All four passed the numerical stopping criteria. This is a sensitivity example, with no experimental validation. The [DUST study](https://github.com/TheMahaanOne/coaxial-rotor-dust) informed the choice of spacing and phase variables. Its hardware and measured numbers are different.
