# Vortex study archive

Start with [Vortex-0.5.16-Studies.zip](Vortex-0.5.16-Studies.zip) and the
[blade engineering guide](../docs/engineering.md). Each row covers a
representative blade. The solid has a fixed root and illustrative isotropic
properties. The other columns use the example laminate and compliant grip.

| DF-01 configuration | Nonlinear solid peak | Peak ply stress ratio | Candidate 1/rev crossing | Six-mode peak tip motion |
| --- | ---: | ---: | ---: | ---: |
| Straight main | 23.615 mm | 0.315 | 427.67 rpm | 87.762 mm |
| Swept main | 26.433 mm | 0.274 | 462.98 rpm | 78.700 mm |
| Two-blade tail | 0.816 mm | 0.045 | None in sweep | 1.123 mm |
| Three-blade tail | 0.701 mm | 0.040 | None in sweep | 1.094 mm |

All time histories require review for reverse flow or limited polar
coverage at low speed. The plots and load ratios cannot establish
operating limits. Each study.json includes refinement data and the
outcomes of rejected main-blade solid runs. Each timeline.csv contains
eight samples per nominal revolution from the six-mode run. Use the full
resolution peaks in study.json for comparisons.

## Earlier rotating equilibrium

See [Vortex-0.5.15-Studies.zip](Vortex-0.5.15-Studies.zip).
The [rotating blade guide](../docs/rotating.md) explains the inputs and
reproduction commands. The four DF-01 point-004 cases reuse the rigid
controls from 0.5.14. The coupled runs use the illustrative laminate and
seated grip, with one representative blade and whole-rotor thrust.

| Configuration | Rigid thrust | Coupled thrust | Peak motion with coupled loads | Change in thrust |
| --- | ---: | ---: | ---: | ---: |
| Straight, 500 rpm at +6° | 43.420 N | 48.511 N | 4.36% span | +11.72% |
| Swept, 500 rpm at +6° | 40.307 N | 42.182 N | 4.47% span | +4.65% |
| Two-blade tail, 3000 rpm at +9° | 1.6591 N | 1.6614 N | 0.54% span | +0.14% |
| Three-blade tail, 3000 rpm at +9° | 1.9771 N | 1.9786 N | 0.45% span | +0.08% |

At fixed air loads and 256 divisions, peak motion on the isotropic
straight main decreased from 22.37% to 2.08% of span when spin was
included. On the swept main it decreased from 24.49% to 2.35%.
These controls share the same beam geometry and material within each
comparison. The older small-motion solid result uses a different model.

All 12 structural combinations passed the last two refinements of
32, 64, 128 and 256 divisions. The coupled baseline uses 64 divisions
and 0.55 relaxation. Doubling divisions changed thrust by at most
0.051%. Reducing relaxation to 0.35 changed it by at most 0.12%.
The flow mesh stayed fixed. These changes quantify numerical sensitivity
only. The separate blade 67 static gauge check has +0.21% flap and
−7.85% edge tip errors. No DF-01 measurements were supplied.

The earlier [Vortex-0.5.14-Studies.zip](Vortex-0.5.14-Studies.zip) checks the load transfer.
It contains assembled and root loads, 189 section cuts, native readback
comparisons and nine linear equilibrium records. The [structural guide](../docs/anvil.md)
describes the calculations. These are isolated DF-01 screens using a uniform
1600 kg/m³ density, 70 GPa modulus, Poisson ratio 0.30, ideal clamps,
rotation +1 and no axial flow, gravity or acceleration.

| Rotor | RPM and collective | Radial pull per kg, blade 1 | Radial pull, blade 1 | Largest linear motion / span |
| --- | --- | ---: | ---: | ---: |
| Straight | 500, +6° | 1,773 N/kg | 1,249 N | 27.55% |
| Swept | 500, +6° | 1,724 N/kg | 1,086 N | 30.09% |
| Tail 2B | 3,000, +9° | 9,958 N/kg | 91.1 N | 0.71% |
| Tail 3B | 3,000, +9° | 9,958 N/kg | 91.1 N | 0.61% |

**Both mains need nonlinear review.** The peak linear response exceeds
the 5% span warning. This calculation omits stress stiffening and large
motion. The tail loads still depend on uncertain low-Re aerodynamics.
The mesh and material assumptions do not establish real deflection,
strength or permissible speed. Native meshes and fields remain separate.

The operating points come from [Vortex-0.5.13-Studies.zip](Vortex-0.5.13-Studies.zip).
Use the [hover map guide](../docs/hover-map.md) to load any combined
`04-maps/<rotor>/map.json` in Results. These are illustrative isolated
screens with unconfirmed operating inputs.

| Folder | Result | Boundary |
| --- | --- | --- |
| 01-coaxial | 40 paired starts at 19, 38 and 57 cells/R, including two minimum travel settings | Nominal stage thrust errors remain −11.72% and +5.22% at 57 cells/R after 40 radii. The computed section exceeds the 0.3% start criterion. |
| 02-low-re | Two networks and two transition settings for both tails, with separate symmetric-section readings | Transition sensitivity changes thrust. No measured DF-01 polars. |
| 03-tip | 16 fixed-grid solves across four tip integration settings | Comparing four and eight subdivisions checks radial integration only. |
| 04-maps | 108 original solves, two longer repeats and 11 follow-up runs. The original table retains 25 of 36 points. | Six tail tip holds and four main root holds remain. A separate wider table covers the three-blade tail at 2,400 rpm and +6°. |
| 05-transfer | Nine individually meshed blades, all four rotor force and moment balances | Static aerodynamic loads with ideal clamps. No stress, spin or strength evaluation. |

The prior [Vortex-0.5.12-Studies.zip](Vortex-0.5.12-Studies.zip) covers import checks and the first paired starts.
Open the README inside the ZIP for source locations and replay commands.
The [KATANA handoff notes](../docs/katana.md#handoff-for-validation)
explain how to create test requests for a different blade.

| Folder | Result | Boundary |
| --- | --- | --- |
| 01-handoff | Checked 327 entries, four native projects and 48 station profiles. | The original ZIP is required for a fresh import. Source projects and CAD remain separate. |
| 02-reynolds | [DF-01 screens](../docs/reynolds.md#df-01-hover-screens) covered 136 strips. Cl and Cd interpolation errors fell by 91.4% and 90.5%. | Direct model queries are the reference. Both tails operate entirely below Re 100,000 in these illustrative hover cases. |
| 03-coaxial | [Nagashima](../docs/coaxial.md#nagashima-hover-comparison) passed both starts at 40 cells/R. The largest stage difference was 0.241%. | Upper and lower CT errors were −11.63% and +7.06% with the coarse start. The 10 cells/R ratios remain withheld. |
| 04-performance | Matched 40-step blocks gave a local median time ratio of 2.49×. All six 40 cells/R target solves agreed with NumPy on step count and stage loads within numerical tolerance. | This timing covers only solver steps and load sampling. See [backend settings](../docs/acceleration.md). |

The prior [Vortex-0.5.11-Studies.zip](Vortex-0.5.11-Studies.zip) preserves
the original step-limit failures for comparison.

| Folder | Result | Boundary |
| --- | --- | --- |
| 01-sections | Over 104 withheld points, pooled Cl MAE fell from 0.01077 to 0.00982. Cd MAE fell from 0.001144 to 0.000934. The fixed-strip timing improved 2.19×. | Three UIUC profiles informed the interpolation choice. Timing covers local blade loads only. |
| 02-shaft | Camber gave the smallest power MAE, 4.19 W, on 11 common tunnel conditions. All 16 computed static power estimates were low. | Both torque and power derive from published CP at reference density. The independent stand template is blank. |
| 03-stiffness | The two-zone model calibrated on ECN blade 66 gave +0.4% flap and −7.8% edge error at the blade 67 tip. | The 325 mm KATANA demonstration uses illustrative loads and materials. No KATANA specimen results were supplied. |
| 04-coaxial | All 12 spacing and direction settings at 12 cells/R passed the numerical checks. At 32 cells/R the reference stage biases were −12.03% and +6.86%. | Only the 80 mm counter-rotating point has comparison data. Both isolated controls failed to settle at 40 cells/R by 10,000 steps. |

For the interactive structural comparison, use [Vortex-0.5.10-Studies.zip](Vortex-0.5.10-Studies.zip). Extract
the ZIP and choose **Results → Load review or comparison** in the workbench.
Open `05-results/rotor-comparison.json` to inspect three matched structural
reviews. Compare like operating points before interpreting a power difference.

## What the studies establish

| Evidence | Result | Boundary |
| --- | --- | --- |
| [NASA hover](../docs/verification.md#caradonnatung-hover) | Predicted CT was 15.78%, 6.65% and 6.03% high at 5°, 8° and 12°, at 1,250 rpm | Three measured thrust coefficients. Torque is computed only. Tip Mach exceeds the incompressible screening range. |
| [UIUC tunnel](../docs/verification.md#reproduce-all-eight-apc-tables) | On 28 common rows from 129, the camber change reduced CT mean absolute error from 0.05646 to 0.00532 and CP error from 0.03101 to 0.00324 | Includes every exclusion. No common static points. The published geometry is approximate. |
| [ROBIN](../docs/discrepancies.md) | Seven shared comparisons. CT/σ bias ranges from +0.04164 at the 75% datum to −0.00252 at 24% | A sensitivity check. Do not select the pitch datum using measured thrust. |
| FPV station models | Predicted reversed flow on 4 of 4 grids. Three reached their step limit | The station polar is numerical. Withhold this case pending profile, mesh and tunnel checks. |
| [Solid and beam](../docs/beam.md#nested-materials-on-a-quadratic-solid) | At 3,000 rpm axial displacement magnitude was 3.186, 3.062 and 3.004 mm for 23,135, 34,246 and 47,493 elements. The beam gave 2.949 mm. | Numerical comparison using illustrative properties. The last mesh change is comparable to the beam difference. No coupon or blade test is implied. |
| [Design family](../docs/optimization.md#compare-blade-counts-and-aerodynamic-profiles) | Three of four candidates met the example schedule. Design 4 used 0.34% less upper shaft work than the original | The assumed camber and 0.5% power allowance limit the conclusion. |
| [Project exchange](../integration/valinor/README.md) | Four files returned byte-for-byte through a portable project | Verifies document preservation. Hosted editing remains separate. |

Use the [UIUC Volume 1](https://m-selig.ae.illinois.edu/props/volume-1/propDB-volume-1.html)
APC Slow Flyer 10×4.7 data and the
[NASA hover](https://ntrs.nasa.gov/citations/19820004169) and
[ROBIN](https://ntrs.nasa.gov/citations/20000057579) reports to review the
experimental inputs. Follow the coefficient definitions in each study.
Propeller CT uses rotational frequency and diameter. Rotor CT uses disk area
and tip speed. CT/σ also divides by rotor solidity.

## Rebuild the project comparison

The 2,800 rpm hover point has three structural meshes. The interactive
comparison and VALINOR receipt use the 22,168-element run. The separate
0.5.8 hover visualization uses the 32,207-element refinement. They share
aerodynamic inputs. Check the solid identifier as well as the input digests.

To reproduce the four-document transfer, extract the following in separate
folders and follow the [project exchange instructions](../integration/valinor/README.md).

| Archive | Member |
| --- | --- |
| 0.5.8 Hover | `helicopter/01-hover/run/case.json` |
| 0.5.8 Hover | `helicopter/01-hover/blade.katana` |
| Engineering Studies | `winner47/response/comparison.json` |
| 0.5.10 Studies | `05-results/winner47-review59.json` |

The finer report is also under `winner47/finer/response/comparison.json`
in Engineering Studies. The local checker verifies these cross-archive links.

## Inventory

| Archive | Contents |
| --- | --- |
| [Vortex-0.5.16-Studies.zip](Vortex-0.5.16-Studies.zip) | Four nonlinear solids, four ply screens, 28 contact cases, eight Campbell sweeps and 12 transient runs |
| [Vortex-0.5.15-Studies.zip](Vortex-0.5.15-Studies.zip) | Four rigid replays, 48 structural meshes, 12 coupled runs and ECN static gauge comparisons |
| [Vortex-0.5.14-Studies.zip](Vortex-0.5.14-Studies.zip) | DF-01 combined loads, normalized radial pull, spanwise cuts and static checks |
| [Vortex-0.5.13-Studies.zip](Vortex-0.5.13-Studies.zip) | Aligned coaxial trials, transition and tip checks, DF-01 hover maps, measurement conditions and blade reactions |
| [Vortex-0.5.12-Studies.zip](Vortex-0.5.12-Studies.zip) | Handoff checks, DF-01 strip queries and loads, coaxial start sensitivity, timing and solver agreement |
| [Vortex-0.5.11-Studies.zip](Vortex-0.5.11-Studies.zip) | Section accuracy and timings, shaft comparisons, blade compliance and coaxial interaction |
| [Vortex-0.5.10-Studies.zip](Vortex-0.5.10-Studies.zip) | Six folders with flow diagnostics, APC and hover checks, layered meshes, design search, UI reviews and the project transfer receipt |
| [Vortex-0.5.9-Studies.zip](Vortex-0.5.9-Studies.zip) | Higher harmonics, computed section polars, grip response, drive transients and elastic trim |
| [Vortex-0.5.8-Hover.zip](Vortex-0.5.8-Hover.zip) | Selected hover geometry, posed CAD, steady flow, ANVIL transfer, displacement volume and image |
| [Vortex-0.5.8-Axial.zip](Vortex-0.5.8-Axial.zip) | Corresponding axial operating point with its own pose, flow, loads and displacement |
| [Vortex-0.5.8-Screening.zip](Vortex-0.5.8-Screening.zip) | Remaining design, motion, grip, FPV and section studies from that review |
| [Vortex-Engineering-Studies.zip](Vortex-Engineering-Studies.zip) | Intermediate numerical studies, including rejected trials, historical comparisons, CAD section tables, sensitivity runs and transfer records |
| [Vortex-Early-Studies.zip](Vortex-Early-Studies.zip) | Early mean-flow and wake studies, grids, coaxial, controls and replay tables |
| [Vortex-FPV-Polar-Request.zip](Vortex-FPV-Polar-Request.zip) | Section coordinates and blank test request. Contains no measurements. |

The three 0.5.8 ZIPs preserve the contents of a single large review. Their
shared README refers to sibling folders. Each has its own updated checksum
list. Keep their checksum lists separate if combining the contents.
The early and intermediate sets preserve numerical records, omitting
scratch meshes, redundant solver decks, caches, local logs and executables.
Some files are repeated to make the focused studies usable on their own.
File counts do not indicate independent experiments. Old runs use the model
versions recorded at the time. The MRF preparation files contain no native
OpenFOAM validation.

## Local verification

From a checkout containing the archives, run the following.

```sh
python -m tools.check_studies
python -m tools.check_studies --replay
python -m unittest discover
```

The first command checks [index.json](index.json), ZIP integrity, member
checksums where present, the paired error calculation, FPV status and document
matches. It also recomputes the three-model shaft errors and verifies stage
power and thrust balances, strip metrics, comparisons between starts and
the timing sample medians. It matches the new structural summaries to the
earlier aerodynamic loads and checks mass scaling, grip moments, static
reactions, energy and large-motion warnings. Repeating the native solves
requires the separate meshes. It also checks the rotating comparisons,
structural mesh criteria, signed coupled loads and checkpoint residuals.
The second command replays the finite-rotation ECN gauges, static APC point,
glass beam, ECN gauges, eight-cell coaxial comparison, ten-cell start sensitivity and all three NASA
hover points. Its 1e-6 relative CT threshold checks numerical reproducibility against
saved computations. The script prints measured CT separately. The simulator
needs NumPy. The archive integrity check uses the standard library.
