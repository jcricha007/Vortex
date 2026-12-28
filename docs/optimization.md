# Rotor design optimization

Choose **Optimize rotor**, set the required minimum thrust and choose ranges around the current design. Speed and chord ranges are percentages. Collective and tip twist ranges are in degrees. Zero holds that variable fixed. The chord control sets independent bounds on the root and tip. Check the optional power, absolute net torque and tip Mach limits. A blank verification grid uses the search resolution alone.

**Search designs** runs the steady solver for each unique trial. **Load selected case** replaces the workbench inputs only when you choose it. Save your starting case before loading the selection. The comparison table shows search-grid values. The summary reports the verification run when requested. Use the downloadable JSON to retain the baseline, settings, warnings and selected case.

## Reproduce the example

```sh
python -m vortex.optimize examples/propeller.json examples/optimize-propeller.json --out results/prop-search
```

The CLI updates `trials.csv` and `optimization.json` after each trial. Check `complete` before using the recommendation. A successful run writes the selected steady case, field and blade loads under `selected/`. Each search needs a fresh destination. The evaluation budget covers the search, with an extra solve for optional verification.

| Variable | Definition |
| --- | --- |
| rpm | Primary shaft speed in rpm. Linked and ratio-controlled lower rotors follow the primary. |
| collective_deg | Primary collective in degrees |
| root_chord_scale, tip_chord_scale | Multipliers at the active root and tip, interpolated at each authored station. Inboard stations take the root multiplier. |
| tip_twist_deg | Added twist increasing linearly from zero at the active root to the prescribed tip change |
| secondary_collective_deg, spacing_R | Optional independent collective and gap for an enabled second rotor, available in CLI plans |

Supply lower and upper bounds spanning the starting value for each variable in the plan. Omitted variables stay fixed. The lower blade stations and pitch retain their starting values unless the lower pitch is explicitly varied. The required limit is `min_thrust_N`. Optional limits are `max_power_W`, `max_abs_torque_Nm` and `max_tip_mach`. The search accepts 3–256 trials. The optional `verify_cells_per_radius` must exceed the search grid and be at most 40.

## Operating envelope

Enable **Minimize worst-case power** to change which trial wins. Enter one
additional axial speed (m/s) and density (kg/m³) per line, separated by a
comma. Condition 1 always uses the current case. To try a three-condition
search with independent root and tip chord ranges run

```sh
python -m vortex.optimize examples/propeller.json examples/optimize-envelope.json --out results/envelope
```

Each trial holds geometry, pitch and speed commands fixed across the specified
conditions. The solver subtracts the thrust allowance from predicted thrust
and adds the power allowance to predicted power. The CLI accepts absolute
`thrust_N` and `power_W` allowances in addition to `thrust_pct` and
`power_pct`. Absolute and percentage contributions add. Torque and Mach
limits use each condition's prediction. A missing, unconverged, limited or
otherwise ineligible condition disqualifies the design.

The lowest maximum power bound wins among feasible trials. Verification repeats
every condition on the finer grid and withholds the result if any check fails.
The exported case and flow solution remain at the original condition.
Use **Conditions CSV** or operating-points.csv to identify the minimum thrust
and maximum power conditions. They can be different points. The budget counts
designs, so three conditions cost three steady solves per design, plus three
more for verification.

Choosing **Compare at equal thrust** also repeats the post-search pitch trims
at those conditions. That comparison inherits the envelope's power allowances
unless separate reading errors are supplied. Its trim tolerance is independent
of the fixed-control thrust allowance. Only the listed conditions are tested.
The allowances describe the selected scenario and do not bound model error.

In the example, three of 18 trials met all three conditions on the 16 cells/R
grid. Trial 9 kept 4800 rpm and zero collective, with chord scaling linearly
from 1 at the root to 1.25 at the tip. At 20 cells/R, the lowest thrust
after the 1% allowance was 3.840 N at 5.5 m/s and 1.19 kg/m³. The highest
power after the 0.5% allowance was 45.72 W at 4.5 m/s and 1.25 kg/m³.
Only 0.040 N separates the prediction from the thrust requirement. The
generic section model and assumed allowances need independent checks.

## Schedule RPM and collective

Choose **Schedule RPM and collective** to minimize steady shaft energy on one
rotor. Enter all conditions in sequence. The first row is the start of the
schedule. Include axial speed, density, minimum thrust and dwell time in seconds.
The rotor can change both pitch and speed between points.

```sh
python -m vortex.schedule examples/propeller.json examples/schedule.json --out results/schedule
```

At each of up to 24 conditions Vortex tries each candidate RPM. It trims
collective within the given absolute limits. The lower edge of the thrust
window before allowances is (required + absolute allowance) divided by
(1 − fractional allowance). The trim targets the midpoint of the window
of width `tolerance_N`. Standard power, torque, tip Mach, convergence and
section checks still apply. Specify additive allowances in `thrust_N` and
`power_W` at plan level and relative allowances in `thrust_pct` and
`power_pct`. Inside each condition `thrust_N` is the required thrust.

Each trim costs up to 20 steady solutions. The search allows at most 16
speeds and 96 speed/condition combinations. For each eligible point, the
algorithm keeps the least cumulative upper energy of the paths reaching it,
subject to `max_pitch_step_deg` and `max_rpm_step` between successive rows.
Omit either limit to leave that transition unrestricted. It minimizes the
sum of upper power times duration over the discrete paths. No initial
setting, return leg, motor loss, acceleration energy or rate transient is
assumed. Step limits are changes between commands, independent of dwell time.

If a finer grid is requested, the selected RPM sequence is re-trimmed there
and all limits are checked again. A failed trim or disconnected path withholds
the schedule. The finer grid does not re-rank all possible paths. Inspect
trials.csv for each rejection, schedule.json for both passes and controls.csv
for the accepted settings. In the workbench, **Load** restores a single
selected condition for a new solve.

## Replay actuator response

Enable **Replay actuator response** in the workbench or give the CLI a
selected rigid schedule or design and a drive file. The check is separate
from the steady ranking. An infeasible drive can miss a selected command.

```sh
python -m vortex.transient results/schedule/schedule.json examples/drive.json --out results/response
```

The initial state is equilibrium at the first command. Axial speed and
density change immediately at segment boundaries. Shaft speed, collective
and [uniform induction](flight.md#higher-harmonics-and-time-response) remain
continuous. The trace records both sides of each boundary. The commanded RPM
and pitch follow first-order lags capped by rate limits. Signed drive torque
is limited by positive drive and brake capacities. If saturated, the actual
speed follows rotor inertia and aerodynamic torque. The RPM rate setting
limits the command, so external deceleration may still be faster.

At each step Vortex balances drive work against aerodynamic work plus change
in rotational kinetic energy. The air loads use midpoint commands and a
four-stage inflow update. Fully settled holds are integrated directly.
Positive thrust deficits use linear interpolation between outputs.
Inspect trace.csv and segments.csv for lag, saturation and missed thrust.
Reduce the step to check sensitivity. Replay uses uniform inflow, so even
steady thrust can differ from the axisymmetric calculation. Never add
these energies together or treat shaft work as battery consumption.

With the example propeller, schedule and illustrative drive, peak demand
caused about 0.057 s of torque saturation. At 1 ms the minimum thrust was
3.709 N versus 3.8 N requested. Halving the step left minimum thrust and
2.085 Wh shaft work unchanged at the reported precision. The short deficit
integral changed by about 5%. Use finer sampling for that quantity.

## Compare blade designs

Enable **Compare blade designs** within the schedule panel. Each line
adds root chord scale, tip chord scale and tip twist increment in degrees.
The baseline is included automatically. The browser uses projected radial
stations with a filled symmetric 12% section. For native KATANA polygons use
the CLI with the original unmodified CAD export directory.

```sh
python -m vortex.design examples/propeller.json examples/schedule.json examples/designs.json --out results/design
python -m vortex.design results/heli/case.json examples/helicopter-schedule.json examples/helicopter-designs.json --katana results/heli --out results/heli-design
```

Each geometry gets its own schedule search. At every aerodynamically
eligible point Vortex integrates one blade's strip loads, applies them to
the [rotating beam](beam.md), and checks the structural limits before
building the path. The verification grid uses its own aerodynamic loads.
The speed grid and command limits remain common to all designs. Each
accepted schedule competes on upper shaft energy, then blade mass. A
Pareto design has no competitor that reduces energy or mass without
increasing the other. The search allows up to 23 additional variants and
192 total search trims.

Supply Young's modulus along the span, density and at least one limit in
the beam object. The CLI accepts blade mass in kg, maximum resultant
transverse displacement in m, absolute normal stress in Pa, resultant
grip moment in N m and root tension in N. Check examples/designs.json
for the input names. Add `max_grip_moment_nm`, `max_root_tension_N` or a
support position `grip_m` as needed. The support defaults to the active
root. Beam warnings about excessive displacement or slope disqualify
the point. Stress here is a sampled beam normal stress, with no local
stress concentration, shear failure or fatigue assessment.

The native path verifies the original STEP, blade pose and assembly.
It scales section polygons at constant thickness ratio and rotates them
through the local pitch change. This estimates new shapes before CAD
regeneration. Blade reference lines remain straight. Flow does not respond
to elastic displacement. Inspect designs.csv for the trade, points.csv
for rejected controls, design.json for detailed results and controls.csv
for the accepted schedule. [Rebuild the selected blade in KATANA](katana.md#rebuild-a-scheduled-blade)
and check material, polar and solid-mesh assumptions before using a result.

## Static aeroelastic trim

Enable **Couple elastic twist to loads** under **Compare blade designs**, or
use this example with the same duty cycle as the rigid study.

```sh
python -m vortex.design examples/propeller.json examples/schedule.json examples/elastic-designs.json --out results/elastic
```

Specify the elastic axis as a fraction of chord measured aft from the
leading edge. Each control trial recomputes the section-normal force per
blade from thrust, torque and the current pitch. The model places the
force at quarter chord. With the elastic axis farther aft, positive
normal force increases pitch. At quarter chord the model recovers the
rigid solution. It assumes zero intrinsic section pitching moment.

Set a reference torsional rigidity GJ in N m² and the corresponding chord.
The example assumes geometrically similar sections, scaling GJ with
the fourth power of chord. This input is independent of the bending
layup. For each strip pair the flexibility is the integral of 1/GJ
from the active root to the nearer strip center. Vortex integrates this
exactly on each linear chord interval. Each flow step relaxes 25% of the
remaining twist correction. The solution requires a maximum correction
of 0.0001° or less at three successive flow checks, alongside the normal
load and field checks. Review fitted twist, torque and residuals in the
selected rows. A design exceeding its twist cap cannot be selected.

The deformed pitch feeds the next load evaluation and rotates the beam
sections before bending checks. Bending does not move the flow grid.
The result describes a static loaded shape. **Load rigid case** restores
the unloaded geometry and selected command for a separate calculation.
CAD regeneration and transient replay require a rigid report. Dynamic
flutter, bend–twist coupling, torsional failure and coupled volume-mesh
motion remain outside this model.

In the KATANA example at 2,800 rpm, using the illustrative composite
and grip from [the beam study](beam.md#composite-section-and-distributed-grip),
an axis at 35% chord and GJ = 0.42 N m² at 30 mm, the original and
narrower blades gave upper shaft energies of 1.160 and 1.133 Wh.
Peak additional twists were 0.514° and 0.552°. The two cases used generic
aerodynamic coefficients, the same target thrusts and a 16 cells/R
verification grid. Confirm actual rigidity and pitch moments experimentally.

## Decision rules

The optimizer minimizes total shaft power subject to the limits, using the worst upper bound for an envelope. Starting with the original case, it tests positive and negative coordinate moves at half of each allowed span. It adopts the best improving move, or halves the step if none improves. The search stops when it reaches the budget or the next step drops below 1/128 of the span. It skips duplicates and records invalid inputs. While searching for a feasible point it minimizes summed relative limit violations at the worst condition. It applies the [operating study](studies.md) checks, including convergence, powered operation, reversed disk flow, polar bounds and confidence.

A failed verification removes the recommendation and keeps the diagnostic report. This is a bounded local search. A chosen design can spend less power simply because it produces less thrust. Check the actual thrust margin and perform a matched-thrust trim before drawing efficiency conclusions. The optimizer uses the axial steady model. It does not assess strength, mass, noise, forward flight or fatigue. Edited stations or pose require regenerated CAD before ANVIL transfer. The source KATANA project remains unchanged.

## Example check

The included 305 mm propeller plan requires 3.8 N with at most 55 W and tip Mach 0.3. Of 24 trials, 13 were eligible. Trial 14 scaled the root chord by 0.95 and retained the original tip chord, twist, pitch and 4,800 rpm. The example uses generic section coefficients at low Reynolds numbers.

| Cells per radius | Baseline thrust (N) | Selected thrust (N) | Baseline shaft power (W) | Selected shaft power (W) |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 3.8793 | 3.8341 | 39.064 | 38.473 |
| 20 | 3.8942 | 3.8485 | 39.117 | 38.522 |
| 24 | 3.9002 | 3.8544 | 39.129 | 38.532 |

The search runs at 16 cells per radius and automatically checks its selection at 24. The intermediate resolution and fine-grid baseline were evaluated separately. These comparisons measure numerical sensitivity. No propeller test data were used.

### Equal-thrust comparison

Enable **Compare at equal thrust** after choosing a minimum thrust. In the CLI
plan set `"match_thrust": {"bounds_deg": [-0.4, 0], "tolerance_N": 0.00001}`
as in the included propeller example. Set the two absolute collective bounds
to bracket the target for **both** designs. These diagnostic bounds are independent
of the search ranges. Omit the option to skip the additional solves.

Vortex trims the baseline and winner separately on the verification grid, or
the search grid if no verification was requested. Each retains its own RPM,
geometry, environment and secondary rotor settings. Only primary collective
changes. Differences can reflect speed as well as geometry when RPM was a search
variable. The thrust target is the search minimum. Each trim must be within
half the specified pair tolerance, so their actual thrust difference is bounded
by the tolerance. The report includes both achieved thrusts and the mismatch.

The comparison takes up to 20 additional steady evaluations per design outside
the search budget. A missing winner, failed bracket, unconverged solve, section
limit, low confidence or other operating limit withholds the power difference.
Look for `matched_thrust.status` and `reason` in the report. This check leaves the
original search selection unchanged. The CLI writes accepted matched runs under
`matched/baseline` and `matched/selected`, including each trim history. A positive
difference means the selected design consumes less shaft power. Compare the
effect to uncertainties in inflow, aerodynamic data and grid resolution.

At 4,800 rpm the selected rotor produces slightly less thrust at the original pitch. To isolate the geometry change, both designs were independently trimmed in collective to 3.8 N with a tolerance of 0.00001 N. The trim bounds were −0.4° to 0°. Use the same grid for each pair.

| Cells per radius | Baseline shaft power (W) | Selected shaft power (W) | Predicted saving (W) |
| ---: | ---: | ---: | ---: |
| 16 | 38.1399 | 38.0764 | 0.0635 |
| 20 | 38.0239 | 37.9600 | 0.0639 |
| 24 | 37.9673 | 37.9027 | 0.0646 |

At 24 cells per radius the baseline trimmed to -0.20049° and the selected rotor to -0.11005°. The power difference is about 0.17% at equal thrust. This small predicted change needs independent low-Reynolds polars and test data before adopting a new blade shape.

### Power uncertainty

For an equal-thrust comparison, enter an absolute or relative power error per
reading in the workbench. The analysis repeats both trims on the search and
verification grids while holding the selected design fixed. The command-line
plan also accepts extra resolutions and paired environmental conditions.
An example using an illustrative 0.1% power bound is

```json
{
  "uncertainty": {
    "power_pct": 0.1,
    "power_W": 0,
    "grids": [20],
    "conditions": [{"density_kg_m3": 1.22, "axial_m_s": 5.02}]
  }
}
```

The listed conditions augment the original operating point. Omitted environmental
values retain their original settings. All requested grids run at each point.
The nominal pair is reused. Allow up to 40 additional steady solves per other
combination, with up to twelve combinations total. Keep the trim bounds wide
enough to reach the target in every comparison.

Each difference is baseline power minus selected power. Its reading allowance
is twice the absolute error plus the relative error times the sum of powers.
Each side also contributes its actual absolute thrust residual times the largest
absolute slope between neighboring power and thrust observations during trim.
This empirical allowance is an estimate. A nonzero residual with no usable
slope withholds the comparison. See sensitivity.csv and the paired trial histories
in optimization.json. The final range spans the smallest lower and largest upper
values. Any failed pair withholds the range. A range containing zero makes the
power ranking unresolved. This screening exercise covers sampled conditions
and specified errors only. It provides no statistical confidence level or bound
on model bias, and leaves the original search winner unchanged.

For the example at the original operating condition, 16, 20 and 24 cells/R with
an assumed 0.1% error per reading give a saving range of −0.0128 to +0.1405 W.
The nominal 0.0646 W saving is unresolved even before allowing for airfoil uncertainty.

## Compare blade counts and aerodynamic profiles

```sh
python -m vortex.design examples/propeller.json examples/family-schedule.json examples/rotor-family.json --out results/family
```

Vary blade_count and airfoil alongside the root and tip chord scales and
twist. The original configuration remains design 1. A named airfoil needs
a source and a single polar, polar_grid or zero_lift_deg curve. The last
option changes the lift reference while retaining generic drag. The
illustrative MildCamber curve has no experimental basis. All variants
repeat the same requested duty cycle with independent control trim and
finer-grid checks when enabled.

In **Compare blade designs**, a fourth column sets blade count and a fifth
selects a named aerodynamic model from the airfoils object. Paste the object
itself in the optional airfoil field. The original three columns still work.
The beam uses a common solid NACA 0012 section scaled to chord. An aerodynamic
override does not reshape the structural profile. Rebuild native KATANA
variants that change count or section before importing them separately.

Blade mass and stresses remain per blade. The optional max_rotor_mass_kg
limit and energy versus mass ranking use the complete blade set without
the hub. Ties in upper shaft work use blade set mass then design index.
