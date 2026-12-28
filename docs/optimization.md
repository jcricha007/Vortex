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

## Decision rules

The optimizer minimizes total shaft power subject to the limits. Starting with the original case, it tests positive and negative coordinate moves at half of each allowed span. It adopts the best improving move, or halves the step if none improves. The search stops when it reaches the budget or the next step drops below 1/128 of the span. It skips duplicates and records invalid inputs. While searching for a feasible point it minimizes summed relative limit violations. It applies the [operating study](studies.md) checks, including convergence, powered operation, reversed disk flow, polar bounds and confidence.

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
