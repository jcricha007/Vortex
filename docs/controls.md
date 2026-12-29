# Rotor controls and trim

Set primary rotation as viewed from +Z. Both stage phases are absolute angles from +X about +Z. The interactive summary shows the primary helical tip Mach, blade passage frequency, lower shaft speed, axial spacing and the rate at which R1 sees R2 blades. These are kinematic quantities available before a solve.

**Match R1** tracks primary speed, **Ratio to R1** multiplies that speed by a positive factor, and **Fixed rpm** holds the lower shaft speed independent of primary changes. Use relative rotation for the direction. Lower pitch can follow R1 or use its own value. Blank lower blade count, cutout and section rows inherit their respective primary values. **Copy primary stations** creates an independent set of rows with radius fraction, chord in mm and twist in degrees. Both disks still have the same nominal radius. Disabling the lower rotor removes it from subsequently saved cases.

The optional secondary JSON field `rpm_ratio` excludes `rpm`. Omit both to inherit primary rpm. Omitting secondary collective makes it follow primary collective. Examples from the project root follow.

```sh
python -m vortex run examples/coaxial.json --primary-rotation 1 --rotation -1 --rpm 1100 1250 --rpm-ratio .92 --secondary-blades 3 --secondary-collective 9 --secondary-phase 45 --out results/linked
python -m vortex.trim examples/coaxial.json --control secondary_collective_deg --metric torque_Nm --target 0 --bounds 8 14 --tolerance .1 --out results/balanced
```

## Trim workflow

In **Trim to a target**, choose one control, total thrust or signed net torque, a target, absolute tolerance and two bounds. **Find setting** evaluates both limits and narrows a sign-changing interval with a safeguarded secant search. It stops on the first solution within tolerance or reports failure after 20 trials. Every evaluated point must pass the steady numerical convergence check. If either bound misses convergence or both loads lie on the same side of the target, inspect the endpoint behavior before changing the interval. A sign change is sufficient to start the search. It does not establish monotonicity, uniqueness or accuracy.

Changing the primary control also moves a linked secondary. Selecting a secondary control replaces its link with an independent value. Successful trim updates the workbench and saves the accepted case, starting inputs, bounds, settings and trial history in the run export. The browser optionally runs wake tracking once at the accepted setting. The CLI trim operates on steady loads only. The separate wake model can give different last-turn means.

At 12 cells/R the example torque trim used five solves. The lower collective reached 9.24149°, leaving +0.07871 N·m total torque at 936.04 N thrust and 15.61 kW combined shaft power. Zero net torque does not imply zero power. Convergence is numerical. Aerodynamic validation, hardware constraints and motor limits remain separate.

## Wake sampling

The optional fields `wake_enabled`, `wake_steps_per_rev`, `wake_revolutions` and `wake_core_R` default to true, 72, 4 and 0.04. The CLI run command always solves the steady model. Use the wake command for time histories. The workbench warns about sampling requirements for unequal speeds. Adjust the number of turns to capture slower beats.
