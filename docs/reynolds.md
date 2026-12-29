# Reynolds coverage and interpolation

Use **Polar coverage** after a steady run. The counts and percentages
below Re 10,000, 50,000 and 100,000 are cumulative. Thrust and torque use
absolute strip contributions so positive and negative loading cannot
cancel. A level indicates where to collect data. It does not certify an
airfoil or automatically rule one out. A single Reynolds table gives
constant coefficients along that axis even when every lookup succeeds.

## Check a KATANA blade

Begin with a [checked handoff](katana.md#check-an-entire-handoff-zip).
Use an operating point appropriate to the blade and rebuild the pose after
changing collective. Keep the supplied case separate. The following
illustration assumes a new CAD export at results/main-screen.

```sh
python -m vortex run results/main-screen/case.json --out results/main-base
python -m vortex.reynolds results/main-screen results/main-base --subdivisions 4 --alpha -10 14 --out results/main-Re
```

Supply multiple baseline run folders before the options to span several
speeds or meshes at the same pose. Each input must be a converged isolated
solution matching the STEP and pose receipts. The optional offline
NeuralFoil installation generates section data from normalized KATANA
profiles. The mean solver can subsequently load the case files without
NeuralFoil. The model represents zero Mach and uses Ncrit 9.

1. Use all baseline strip queries to plan six Reynolds levels with margin.
   The angle range must include the requested incidence envelope.
2. Preserve the original knots. Insert logarithmically spaced levels in
   each interval. Four subdivisions produce 21 levels from six. Compute
   new coefficients on each profile at the added levels.
3. Solve again with the refined grid. At each final strip, query NeuralFoil
   directly at the actual Reynolds number, at both adjacent stations and
   incidence knots. Use the same span and angle weights as the solver.
4. Compare the original and refined grids against these queries on the
   same final flow. Count low confidence when either network falls below
   0.8 at a knot before interpolation. Report missed low confidence at the
   interpolated strip separately for each grid. Flag the result for review
   when the refined table misses a direct low-confidence result.

The two sets of coefficient errors isolate Reynolds interpolation. They
cannot establish the accuracy of the underlying section model, span
interpolation or rotor loads. Comparing baseline and computed loads also
includes the model change. Keep clipped strips out of the error averages
and retain them in the counts and absolute load shares. Inspect status
before using any prediction. An unsettled result contains the last iterate.

| Output | Use |
| --- | --- |
| study.json and summary.csv | Coverage, coefficient errors, missed low confidence, load shares and solution status |
| queries.csv | Final Re and incidence, signed loads, direct values and both interpolants per strip |
| model.json | Normalized profile identities, source models, requested envelope and grid |
| case-N.json | Replay the refined run for the zero-based input index |

When direct data are available, use the [station measurement workflow](sections.md#katana-station-measurements).
Retain the individual profile hashes and measure across the local Reynolds
and incidence ranges. A computed grid must stay labeled as computed.

## DF-01 hover screens

The four isolated screens use rebuilt poses. Main collective was +6°
at 500 rpm and tail collective was +9° at 3,000 rpm. All use +1 rotation,
zero axial speed and density 1.225 kg/m³. The original import fixtures
used 0° and +3°. Speed, hand and collective need confirmation before
using these as operating points. The main and tail have separate axes.

| Rotor, 24 cells/R | Local Re | Absolute thrust below Re 100,000 | Thrust N | Shaft W |
| --- | ---: | ---: | ---: | ---: |
| Straight main | 7,595–289,137 | 2.17% | 43.56 | 165.17 |
| Swept main | 7,601–246,801 | 2.22% | 40.28 | 149.36 |
| Two-blade tail | 4,599–65,607 | 100% | 1.65 | 9.56 |
| Three-blade tail | 4,556–65,479 | 100% | 1.98 | 13.73 |

Eight runs at 12 and 24 cells/R covered all 136 final strip queries.
Using 21 Reynolds levels in place of six reduced mean absolute Cl error
from 0.023020 to 0.001987 and Cd error from 0.00046461 to 0.00004392.
The reference is a direct NeuralFoil 0.4.9 call at the same Reynolds
number using the same span and incidence weights. No independent DF-01
measurements were used. See the [study archive](../validation/README.md)
for the strip queries and the contribution of each baseline station.

Both tails need measured low-Re polars across the loaded span. The 24
cells/R baseline used all six stations on each tail but only 12 of 18
straight main and 17 of 18 swept main stations. The tapered tip still
needs finer radial sampling. The mean model projects the blade onto a
radial line, so the main results cannot isolate a three-dimensional sweep
effect. Confirm the geometry and operating limits before comparing designs.

## Blade tip resolution

Use **Blade strips beyond 90% R** or add `--tip-subdivisions 4` to
`python -m vortex run`. The default retains one midpoint in each active
annulus. At higher settings the solver breaks the outer tenth at the
authored section stations and the flow cell faces, then subdivides
each interval. The final ring table preserves the actual midpoints,
partial widths, loads, Reynolds numbers and confidence. Allow at most
256 strips per blade. Each strip sees the velocity at its parent flow
cell. The solver sums thrust and signed shaft moment back to that cell
before advancing the flow. This improves radial load integration.
Resolving the wake itself requires refining the flow grid separately.

At 24 cells/R using the wider computed polar grids, the straight main
used 17 of 18 stations with four subdivisions, up from 12 with one
midpoint per cell. The first station lies inside the aerodynamic cutout.
Changing from four to eight subdivisions moved shaft power by less than
0.08% across the four central DF-01 screens. Use matched polar grids
and controls when repeating this check.

## Low-Reynolds model comparison

After checking the handoff, create a separate pose for each collective.
Use NeuralFoil 0.4.9 for the following offline comparison.

```sh
python -m vortex.katana imported/DF-01-Tail-2B/source.katana --katana-root ../Katana --collective 9 --cad --out results/tail-9
python -m vortex.low_re results/tail-9 --re 2500 90000 --cells 24 --out results/tail-check
```

The Reynolds bounds are explicit. The table uses 31 log-spaced Re
levels and 45 half-degree angles from −6° to +16°. Each model uses its
own coefficients and the lower confidence from the two networks at each
knot. Each solve starts independently, including at the two assumed
transition parameters, Ncrit 9 and 5. Inspect summary.csv for clipping,
low-confidence load shares and review status. The saved case uses
medium at Ncrit 9. It carries the computed polar and needs no model
installation to replay.

The low-re.json queries compare both the table and a 6-level, 1° subset
to direct model evaluations at each final Re **and** incidence. The same
span interpolation applies to all three. Counts exclude clipped strips
from error averages. In contrast, the earlier Reynolds-only study fixes
the incidence interpolation as well.

| Tail, 3,000 rpm and +9° | Medium, Ncrit 9 | Small, Ncrit 9 | Medium, Ncrit 5 | Small, Ncrit 5 |
| --- | ---: | ---: | ---: | ---: |
| Two blades, thrust N | 1.666 | 1.659 | 1.785 | 1.770 |
| Three blades, thrust N | 1.985 | 1.982 | 2.274 | 2.245 |

These runs use midpoint strips on the 24 cells/R grid. The variation
with Ncrit exceeds the change between network sizes. The assumed values
are sensitivity inputs. Neither is a measured transition condition.

Reference.csv separately compares a closed symmetric 12% section with
the [seven sparse NACA 0012 readings](sections.md#low-reynolds-reference-and-balance-data).
At Re 51,000 and zero incidence, medium at Ncrit 9 predicted Cd 0.0221
against the reported 0.035, even with model confidence over 0.99.
Do not fit a rotor correction to this discrepancy. Actual KATANA thickness,
geometry, surface finish and test conditions can differ. Confirm lift,
drag and rotor torque independently.
