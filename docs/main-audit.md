# Vortex main audit following PRs 1–80

Baseline `7754aaa6287b2ae786a328b3b53f040b11a26a63` contains the same tracked files as the head of PR #80
(`84ea5ff`). Each pull request was merged into main in order using its
reviewed head. The merge tree for each step matched the incoming tree.
The checks below were local. There were no GitHub Actions runs.

## What was checked

| Area | Evidence | Scope |
| --- | --- | --- |
| Repository | 243 tracked files. All 80 original head commits reachable. Git object integrity, whitespace and local link checks passed. | History and contents at this commit. |
| Package | 152 Python files parsed, compiled and checked for duplicate definitions. All 77 package files inspected, with imports checked outside the CLI entry point. | Python 3.12.10, NumPy 2.5.5 and SciPy 1.18.1 on Windows. |
| Workbench | 14 JavaScript files parsed. All 17 served assets present. No duplicate IDs in 398 controls and other named elements. | HTTP workflow, rendering tests and real saved maps. No physical device or interactive usability certification. |
| Commands | Checked the options of 125 documented invocations against 50 entry points. | The options were checked without running all 125 calculations. |
| Regression | 308 tests passed with no skips. | Fresh export of main. Python entry tracing observed 345 of 416 top-level functions and methods in 75 modules. This excludes subprocesses and does not measure branch coverage. |
| Numerical evidence | 11 archives and 1,637 members passed inventory and checksum checks. Replayed selected NASA hover, APC, coaxial and stiffness calculations. | Regression checks. See [study boundaries](../validation/README.md) for measurement coverage. |
| Integrations | KATANA import and pose verification, ANVIL readback, native transport, VTK and the existing .NET 10 project exchange. | No new host integration or native OpenFOAM run. |
| DF-01 | Reopened nine C3D10 solids and checked 829,230 nodes, 454,825 elements, root supports, the original mesh poses and applied resultants. | Aerodynamic forces only on this baseline. |

## Replayed measurements

The merged suite did not call the complete rotor transfer or the
optional viscous propeller candidate builder in its main Python
processes. The existing DF-01 cases were checked independently by
reading their native data. The follow-up structural study should also
regenerate the transfers on the individual STEP bodies.

These comparisons exercise the merged implementation. Positive error
means predicted thrust coefficient exceeded the published value.

| NASA hover pitch | Computed CT | Measured CT | Relative error |
| --- | ---: | ---: | ---: |
| 5° | 0.00246618 | 0.00213 | +15.78% |
| 8° | 0.00489528 | 0.00459 | +6.65% |
| 12° | 0.00844026 | 0.00796 | +6.03% |

The 19 cells/R nominal coaxial replay had a 0.1585% maximum
start-to-start difference. Numerical repeatability leaves the
[recorded stage biases](../validation/README.md) unresolved. At
57 cells/R with minimum flow travel of 40 radii, the nominal upper
stage was 11.72% low and the lower was 5.22% high. The optional
computed section still exceeded the 0.3% starting-field limit.

## Findings

**1. An inconsistent map could pass review.** A negative shaft torque
paired with positive rotation and power survived reconciliation. Changed
network, transition setting, Mach and iteration metadata also went
undetected in individual rows. The fix checks signed shaft power, angular
speed and direction, efficiency arithmetic, step budgets and equal model
settings. The workbench rejects inconsistent power and direction as well.

**2. The load handoff could accept records that differed from the run.**
Changing a map's direction, thrust, power, step count or interpolated
confidence did not reliably stop selection before meshing. The downstream
assembly balance already guarded total thrust and torque. It could not
detect incorrect shaft power or a changed confidence value. The fix checks
the actual case and solved summary, compares the query rows with the rings,
and applies the enclosing map decision on both ANVIL export paths. New
maps record a digest of the query file. For older records use the
original archive checksums as well.

The same ten altered records were rejected after the corrections. Original
controls passed. The 11 saved maps loaded in the workbench validator.
Of the 36 primary DF-01 points, 25 passed and 11 stayed on review.
The separate wider-incidence table retained one additional eligible
point. A hold must stay visible when reviewing an individual grid.

**3. The accelerator had a stale grid limit.** At 60 cells per radius
and domain scale 2, the public case model creates a 360 × 1,080 grid.
The native transport wrapper still capped the dimensions at 240 × 720.
The two paths now share the grid dimensions. Regression checks compare
randomized staggered fluxes and two complete steps with NumPy at the
maximum size. This checks parity without claiming convergence.

**4. Structural capabilities had different limits.** The single-body
bridge can integrate rigid-body loads. The full-rotor bridge assembled
only aerodynamic reactions. The single-blade prestress comparison assumes
a radial +Y blade with a root at the origin. DF-01 instead has nonzero
root radii, separately meshed bodies and different blade azimuths. Feeding
these cases directly to that comparison would misidentify restraints and
section directions. Preserve separate force components and evaluate each
actual root in its own frame.

## Reproduction

From a clean checkout, run the following with the optional numerical and
CAD dependencies available. Native integration tests also need the local
fixtures described in the [ANVIL](anvil.md), [KATANA](katana.md) and
[project exchange](../integration/valinor/README.md) guides.

```sh
python -m unittest discover -s tests
python -S -m tools.check_studies
python -m tools.check_studies --replay
```

The [roadmap](roadmap.md) retains the measurement gaps. No measured
DF-01 mass distribution, grip stiffness, structural allowables or
stand data accompanied the geometry. Numerical agreement alone cannot
establish them.
