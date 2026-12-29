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

An exploratory 8-cell/R comparison used the 1,250 rpm hover case. At 0.25 R separation, the co-rotating pair gave 770.16 N and the counter-rotating pair 800.57 N. At 0.40 R these became 776.02 N and 807.44 N. All four passed the numerical stopping criteria. This is a sensitivity example, with no experimental validation. The [DUST study](https://github.com/TheMahaanOne/coaxial-rotor-dust) informed the choice of spacing and phase variables. Its hardware and measured numbers are different.
