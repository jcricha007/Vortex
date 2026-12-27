# Time-resolved rotor wake

Use **Track tip vortices** in the workbench, or run the following in the repository root. The CLI writes the usual mean solution plus wake.json, age-tagged wake.vtk lines, trajectories.csv and one loads CSV per rotor. Steps per turn, turn count and core radius persist in the case file. CLI overrides are saved in the output case.

```sh
python -m vortex.wake examples/coaxial.json --phase 30 --steps-per-rev 144 --revs 6 --out results/contra
python -m tools.wake_study examples/coaxial.json
```

## What varies in time

The pressure projection provides the steady axial, radial and azimuthal velocities. A tip shed from each blade follows this field via midpoint integration, with the blade rotation removed in the co-moving frame. The initial core radius is a fixed 0.04 R by default. Set it with `--core`. The outboard peak of signed section circulation (half the local speed times chord, lift coefficient and tip factor beyond 0.7 R) sets the strength. The newest vertex is at the blade. Positive rotation sheds a negative filament along the path from newest to oldest. Paths terminate on leaving the interpolation domain.

Each newly shed segment contributes the exact finite-segment integral of a softened Biot–Savart kernel at each blade annulus. Equally spaced copies account for every blade. Vortex removes the circumferential average already included by the disk solver, then samples the perturbation at the moving blade angles and recomputes blade loads. The angular table uses about 192 points per circle. This is a one-way approximation. Filaments neither deform each other nor update the mean field. There are no root filaments, bound vortices, dynamic stall or transient 3D pressure results. Avoid interpreting a peak as a fatigue, noise or structural design load.

The history starts at the disk solution and builds up wake age. Reported means, peak-to-peak variation and drift use full primary turns, including when speeds differ. Extend the duration to cover the beat period for unequal speeds. The encounter frequency in each blade frame is the other blade count times the absolute signed speed difference divided by 2π. At equal co-rotation there is no periodic encounter. An isolated rotor's small last-turn variation comes from the finite wake startup.

## Numerical checks

The default counter-rotating example has a spacing of 0.35 R, 30° initial offset and opposite 1,250 rpm shafts. The first two columns use primary revolutions. The next two give last-turn mean thrust and the last column gives the downstream rotor's peak-to-peak variation.

| Steps / turn | Turns | Upper N | Lower N | Lower range N |
| ---: | ---: | ---: | ---: | ---: |
| 36 | 4 | 507.16 | 248.03 | 50.81 |
| 72 | 4 | 510.42 | 250.19 | 51.72 |
| 144 | 4 | 511.12 | 250.48 | 51.88 |
| 288 | 4 | 511.29 | 250.56 | 51.99 |
| 144 | 6 | 511.11 | 250.50 | 51.31 |
| 144 | 8 | 511.11 | 250.50 | 51.15 |

The 144 to 288 refinement changes both mean thrusts by under 0.04%. Downstream peak-to-peak variation changes by 1.4% from four to eight turns at 144 steps. At an age of four turns, the upper tip lies at 0.795 R radially and 2.143 R downstream. The isolated hover path lies at 0.847 R and 1.418 R. Halving the step from 144 to 288 changes those normalized coordinates by less than 0.0001. These are case-specific numerical comparisons. Core size, azimuth resolution, discretization of mean flow and model error remain separate uncertainties.

The isolated mean solver is compared against hover measurements in [verification](verification.md). The wake tests check a constant-speed helix and the induced velocity of a smoothed circular vortex. For an independent trajectory use `python -m tools.wake_study examples/hover.json --reference reference.csv`. Supply matching stage (1-based), age_s, r_R and z_R, with positive downstream distance from the primary plane. The tool prints separate RMS errors and rejects ages outside the run. Independent measured trajectory and coaxial load validation remain open.

The [FLOWUnsteady hover example](https://github.com/byuflowlab/FLOWUnsteady/tree/master/examples/rotorhover) informed the refinement study. The [DUST study](https://github.com/TheMahaanOne/coaxial-rotor-dust/tree/26e2304f589b4044f8880925ad733a2b1409416e) provided co-rotation angles and contra-rotation separations. For a co-rotating variant at 0.25 R and 72 steps/turn we swept 0° through 150° in 30° increments. The largest downstream mean was at 30° (259 N), smallest at 150° (189 N). The published 9-inch case uses different geometry, speed and profiles. Do not infer agreement from a common angle. Neither external solver is bundled.
