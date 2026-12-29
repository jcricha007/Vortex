# Operating studies

Open **Study** in the workbench after configuring a case. Choose one or two variables and enter comma-separated values in the displayed units. Each combination runs locally. **Compare last wake turn** uses the case's sampling settings. Phase and wake-resolution sweeps require that option. Set a minimum system thrust, maximum shaft power or absolute net-torque limit as needed.

The table reports loads and changes from the first converged, review-free point, including a baseline that may be outside the user limits. The chart plots the first variable and groups series by the second. Hover over a point or row for values and warnings. Hollow markers are excluded from ranking. **Re-run** reconstructs the point from the saved input case and solves it to open the field viewer. Single-run results and study summaries are separate. Reopen **Study** to return to the comparison.

**CSV** exports the comparison. **Save study** captures the baseline case, axes, limits, model version and recorded summary rows in study.json. **Open plan** restores its inputs. Rerun to make a new comparison. Saved result rows are never accepted as new solver output. The browser retains the previous completed comparison if an attempt is cancelled. A stopped browser study discards partial results. Use the CLI for per-point fields and on-disk checkpoints.

## Running from the repository

```sh
python -m vortex.study examples/coaxial.json --axis spacing_R .25 .40 --axis secondary_phase_deg 0 45 90 --wake --min-thrust 750 --max-torque 20 --out results/pair-study
python -m vortex.study results/pair-study/study.json --out results/repeat
python -m vortex.view results/pair-study/point-005
```

Each combination has a one-based point number. A fresh directory protects earlier studies. Each completed point updates study.json and comparison.csv. Each available flow solution has a point directory with the usual export files. A point rejected before the flow solve has only its comparison row. A failed wake stage may leave steady results for diagnosis. Replay reconstructs the full plan from inputs. It ignores old rankings. Exit 2 flags failed or step-limited points. Check the individual statuses even on a zero exit.

| Inputs | Variables |
| --- | --- |
| Primary rotor and flight | `rpm`, `collective_deg`, `blade_count`, `axial_m_s` |
| Enabled lower stage | `spacing_R`, `secondary_rpm`, `rpm_ratio`, `secondary_collective_deg`, `secondary_blades`, `secondary_rotation` (absolute ±1), `secondary_phase_deg` |
| Numerical | `cells_per_radius`, `domain_scale`, `wake_steps_per_rev`, `wake_revolutions`, `wake_core_R` |

Use distinct variables and values. The lower speed modes are mutually exclusive. A sweep of primary rpm or pitch changes a linked secondary. Explicit secondary values take precedence. Put phase or wake settings last to reuse the preceding converged mean when only a wake parameter changes. Split very large campaigns into runs of at most 10,000 points.

## Numerical sensitivity

Varying cells/R, domain scale, wake steps per turn, wake duration or core radius switches the study to **Numerical sensitivity**. Keep these variables fixed for power ranking. The chart uses the first varying numerical axis as its horizontal coordinate. The ordinary comparison and point replay remain available.

The **Adjacent changes** table orders each numerical variable from low to high and holds the other variable fixed. For two numerical axes it reports both directions. Each difference is the result at the higher setting minus the result at the lower setting. Percentages use the absolute lower-setting value as denominator. Signed torque changes stay in N m, including near zero net torque. Increasing a core radius changes the model's smoothing. A larger setting need not be more accurate.

The table flags pairs touching a failed, unsettled or review point and leaves their differences blank. A solver result outside the user's operating limits can still support a numerical comparison. A missing or flagged level never creates a connection across the gap. The CLI adds `sensitivity.csv` when the plan finishes. The workbench exports the same table through **Changes CSV**. Partial checkpoints retain individual points until all neighboring levels have been attempted.

```sh
python -m vortex.study examples/hover.json --axis cells_per_radius 16 8 12 --axis collective_deg 5 8 --out results/grid
```

This example compares 8 to 12 and 12 to 16 cells/R separately at each pitch. At 8° the thrust changes were −0.013% and +0.462%, respectively. This nonmonotonic sequence alone cannot establish grid independence. See the [wake sampling example](wake.md#load-variation-and-shaft-orders) for a two-axis case.

## Interpreting results

Steady studies use the converged disk solution. Wake studies use means over the last primary revolution and report peak-to-peak thrust variation on each stage. Cumulative shaft power is the sum of signed angular velocity times signed torque for each rotor. Net torque is the algebraic sum. The mean_CT and mean_CP fields always reference the axisymmetric solution. See [wake dynamics](wake.md) for limitations with differing frequencies.

For operating studies at fixed numerical settings, the lowest positive shaft power ranks first among eligible points. Equal power favors higher thrust, then input order. Without a thrust requirement the least-loaded case can win. Results under the following conditions remain in the table.

Wake AC RMS and the dominant thrust frequency use the final half of the primary turns rounded down to whole turns. Other wake loads and range columns still use the last primary turn. The two time windows can give different ranges. Check the full signal before interpreting any peak.

| Status | Interpretation |
| --- | --- |
| failed | Invalid case, arithmetic failure or unavailable requested wake result |
| unsettled | Steady solver reached the step limit |
| review | Polar bounds, low confidence, reversed disk flow, nonpositive stage thrust or power, truncated tip path, or over 1% thrust or torque drift between the last two turns |
| outside limits | Numerically eligible but missed a specified operating limit |

The 1% drift screen is a workflow heuristic. Generic polars and omitted compressibility still appear as warnings. Rankings are numerical screening aids. Resolve geometry, grid, core size, model sensitivity, acoustic, structural and motor limits separately.

In the six-point example, the 0.40 R spacing at 45° produced about 759.61 N at 13,222.87 W. The same spacing at 0° was only 0.015 W higher. That difference is too small to justify choosing a phase. In a counter-rotating pair a change of initial phase also shifts the encounter times. Check a longer record and refine the step size before interpreting the load range.
