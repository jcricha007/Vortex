# Verification and comparison

The first question is how closely the integrated thrust follows a published
rotor test. The second is how much that result changes as the grid is refined.
These two checks answer different questions.

## Caradonna–Tung hover

The measured coefficients below come from the **1,250 rpm** entries in the
legends of figures 3, 4 and 5 of Caradonna and Tung,
[Experimental and Analytical Studies of a Model Helicopter Rotor in Hover,
NASA TM-81232 (1981)](https://ntrs.nasa.gov/api/citations/19820004169/downloads/19820004169.pdf).
The comparison uses $C_T=T/(\rho \pi R^2 (\Omega R)^2)$.
Signed bias is $100(C_{T,computed}/C_{T,measured}-1)$.

Vortex models two untwisted blades, R = 1.143 m, chord = 0.1905 m, a 1/6 R
root cutout, and the generic symmetric polar. The experiment used NACA 0012
sections and slight precone. The cutout is an approximation following the
[reference geometry in Table 1](https://www.politesi.polimi.it/retrieve/dc20e6c7-cd67-463c-9b97-47e94fa746a3/2023_05_Cambria_02.pdf).
The solver holds density at 1.225 kg/m³, kinematic viscosity at 1.5 × 10⁻⁵ m²/s
and sound speed at 340.8 m/s across the comparison. The modeled tip Mach is
0.439. The warnings about compressibility and uncalibrated section data apply
to all three points.

| Collective | Measured CT | Vortex CT at 16 cells/R | Bias | Steps |
| ---: | ---: | ---: | ---: | ---: |
| 5° | 0.00213 | 0.00246618 | +15.78% | 3,598 |
| 8° | 0.00459 | 0.00489528 | +6.65% | 3,544 |
| 12° | 0.00796 | 0.00844026 | +6.03% | 3,497 |

All three runs met the stopping criteria. The largest proportional error is
at low collective. The predicted 8° thrust of 550.97 N, torque of 60.33 N·m
and power of 7.90 kW are model outputs. Only the thrust coefficient has been
compared with measurements. The measured values are used exclusively in the
comparison script, outside the flow solve.

## Grid sensitivity at 8°

| Cells/R | Total cells | CT | Torque (N·m) | Steps | Peak discrete divergence (1/s) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 1,728 | 0.00487342 | 61.34 | 1,642 | 5.46 × 10⁻¹⁴ |
| 12 | 3,888 | 0.00487278 | 60.63 | 2,574 | 1.36 × 10⁻¹³ |
| 16 | 6,912 | 0.00489528 | 60.33 | 3,544 | 1.33 × 10⁻¹³ |
| 24 | 15,552 | 0.00491083 | 60.01 | 5,660 | 2.51 × 10⁻¹³ |

From 16 to 24 cells/R the coefficient increases 0.32% and torque decreases
0.54%. This difference is small compared with the bias against the test.
The sequence is nonmonotone and the root intersects different fractions of
cells. No formal order of convergence or grid-independent wake is claimed.
The outer boundary locations and uniform eddy viscosity are held fixed.

## Comparing measured runs

Open the hover example and choose **Compare measurements → NASA hover** to rerun the three points using the current numerical and polar settings. The benchmark checks planform, active root, radius and blade count. The table keeps the input case and shows the signed prediction error, the percent error relative to the magnitude of the measurement, and any user-specified absolute band. The reference density in the example is a modeling assumption. Measurements never enter the solver.

For another rotor, choose **Test stand CSV** and follow [the example header](../examples/hover-measured.csv). Use one row per measured quantity, with SI units and one of `CT`, `CQ`, `CP`, `thrust_N`, `torque_Nm` or `shaft_power_W`. Coefficients use the primary radius, area and tip speed from the model guide. Use signed torque about +Z applied to the air and the sum of the driving powers. Supply a nonnegative absolute uncertainty or leave that cell blank. A zero measurement has no relative error.

For a pair also include `spacing_R,secondary_blades,secondary_rotation,secondary_rpm,secondary_collective_deg`. Supply measured speed and pitch for both shafts. The case provides the blade geometry, fluid viscosity, sound speed and numerical settings. Confirm the stations, cutout, airfoil and sensor conventions match the test yourself. This comparison covers steady aggregate performance. It cannot establish agreement of unsteady or local blade loads.

```sh
python -m vortex.measure examples/hover.json examples/hover-measured.csv --out results/measured
```

The CLI retains the input CSV, `residuals.csv` and `comparison.json` with case, version, source, measurement hash and error statistics by quantity. Identical operating points share a solve. Each repeat measurement counts separately. Failed or step-limited solves are excluded from bias, mean absolute error and root mean square error and give exit code 2. Uncertainty bands are user-supplied comparisons, without a statistical confidence interpretation.

## Reproduction

Run from the checkout root with Python and NumPy. Use new output paths.

```sh
python -m unittest discover -v
python -m tools.hover_check
python -m vortex run examples/hover.json --cells 8 12 16 24 --out results/refinement
python -m vortex run examples/hover.json --collective 5 8 12 --out results/collective
python -m vortex run examples/propeller.json --out results/forward
```

To regenerate the overview figure with the optional Matplotlib dependency,
run `python -m tools.hover_check --plot overview.png`. The plot uses computed
grid samples, with streamlines interpolated through the mirrored meridional plane.
White segments show the disk. The color scale gives axial velocity in m/s.
The blade loading curve connects annulus midpoints.

Checks performed on Windows with Python 3.12.5 and NumPy 2.4.3 include the
following.

- Projection of random face velocities, projection idempotence, boundary mass
  balance, angular momentum conservation, solid-body swirl, zero-force uniform flow
  and integrated source strengths.
- Analytical blade loads, polar bounds, density scaling, hover power identity,
  convergence and forced early termination.
- JSON round trips, malformed input rejection, CLI sweeps, CSV import, preservation
  of inboard geometry, rotor-generator pitch handling, HTTP routes and run archive contents.
- The illustrative axial case converged in 1,170 steps to 3.879 N, 0.07771 N·m
  and 39.06 W. This is a software check. No matching propeller experiment was used.
- The rotor generator's Caradonna–Tung planform imported at 0.19 R cutout
  with 8° total pitch and yielded CT = 0.004878. Station tables derived from
  KATANA's helicopter, tail rotor and three-blade propeller samples also ran
  with explicit operating points. These checks cover geometry transfer only.

## Propeller measurements

Use **Compare measurements → Propeller database** to import a whitespace-delimited `r/R c/R beta` geometry file with measured diameter in mm and blade count. The new single rotor assumes zero added collective, positive rotation, 1.225 kg/m³ air and a generic section model. Review these settings first. An existing case can be used directly. Static rows supply `RPM CT CP`. Wind tunnel rows supply `J CT CP eta` and need the test rpm from the file name.

For these tables n is revolutions per second and D is diameter in metres. The comparison derives prop_CT = T/(ρ n² D⁴), prop_CP = P/(ρ n³ D⁵), V = J n D and efficiency = J prop_CT/prop_CP. The separate rotor convention in the normal solver summary uses disk area and tip speed. Retain the prop_ prefix when exchanging coefficients.

### Reproduce the independent APC check

Use the [UIUC Propeller Database Volume 1](https://m-selig.ae.illinois.edu/props/volume-1/propDB-volume-1.html), compiled by Gavin Ananda from Brandt and Selig's propeller tests. Download the [approximate APC Slow Flyer 10×4.7 geometry](https://m-selig.ae.illinois.edu/props/volume-1/data/apcsf_10x4.7_geom.txt), [static measurements](https://m-selig.ae.illinois.edu/props/volume-1/data/apcsf_10x4.7_static_kt0835.txt) and [4,014 rpm sweep](https://m-selig.ae.illinois.edu/props/volume-1/data/apcsf_10x4.7_kt0836_4014.txt). The [geometry appendix](https://m-selig.ae.illinois.edu/props/volume-1/Brandt_2005_UIUC-MS-Thesis_Appendix.pdf) reports a true diameter of 10.00 inches.

```sh
python -m vortex.propbench --geometry apcsf_10x4.7_geom.txt --diameter-m .254 --blades 2 apcsf_10x4.7_static_kt0835.txt --out results/static
python -m vortex.propbench --case results/static/case.json --rpm 4014 apcsf_10x4.7_kt0836_4014.txt --out results/tunnel
```

The CLI saves a replayable case at the first condition, a source fingerprint and detailed CSV and JSON residuals. Positive measured points use the steady study checks. Review rows retain predictions but stay out of error statistics. Nonpositive measured thrust or power is excluded before solving.

At 12 cells/R the generic section model hit its lift cap for all 16 static conditions. Six wind tunnel points passed screening, eight needed review and three had nonpositive measured thrust. Over the six screened points (J = 0.142–0.325) the mean prediction errors were −0.05030 for prop_CT and −0.02783 for prop_CP. This substantial underprediction rules out treating the generic model as calibrated for this propeller. Check section camber, Reynolds coverage and geometry independently before attributing the errors to any one cause.

On the first wind tunnel condition (J = 0.142), the predicted prop_CT was 0.04969, 0.05006 and 0.05040 at 12, 16 and 24 cells per radius. This grid change is small compared with the discrepancy to the measured 0.0994. All three solutions converged without clipping. Check [section coverage](sections.md#section-data-coverage) and the assumed airfoil model before interpreting the result.

As a cross-check at the same J = 0.142, the annular momentum reference
(`vortex.reference.bemt`) gives prop_CT of 0.05347, 0.05342, 0.05334 and 0.05329
at 12, 16, 24 and 40 cells per radius. All annuli passed the reference checks
at this condition. The two methods use different inflow calculations but share
the projected geometry and generic section coefficients. Their common shortfall
puts those inputs high on the list for review. Agreement between methods alone
cannot validate either one. At 24 cells per radius the annular reference did
not yield valid totals at J = 0.216, 0.255, 0.289 or 0.325. Leave those points
out of comparisons with the reference.

### Isolating the zero-lift assumption

The [NORMA rotor description, section 2.1](https://imag.umontpellier.fr/~koobus/NORMA.d/Delivrables.d/T5-D1-KIAM-August2021.pdf)
identifies E63 inboard and Clark Y outboard. Use the UIUC
[E63](https://m-selig.web.engr.illinois.edu/ads/coord/e63.dat) and
[Clark Y](https://m-selig.ae.illinois.edu/ads/coord/clarky.dat) outlines.
The geometric pitch stays unchanged. The generic lift curve shifts by the
thin-airfoil zero-lift angle, interpolated linearly in r/R with constant ends.
The lift cap and drag law remain active. The two columns of **Generic zero lift**
in the workbench accept r/R and degrees. Remove offsets before loading a single polar.

```sh
python -m vortex.propbench --case results/static/case.json --profile .70 e63.dat --profile .95 clarky.dat --paired --rpm 4014 apcsf_10x4.7_kt0836_4014.txt --out results/camber
```

The resulting offsets were −8.33° and −3.38°. The transition from 70 to 95% span
is a sensitivity assumption informed by 4014 and 5018 rpm trials. Its location
has not been measured. At 4014 rpm and J = 0.142, CT moved from 0.04969 to
0.09992 but two strips reached the cap. Exclude that point from scoring.
The separate [6023 rpm sweep](https://m-selig.ae.illinois.edu/props/volume-1/data/apcsf_10x4.7_rd0839_6023.txt)
used the same transition. At 12 cells/R on eight common screened samples, mean
absolute errors fell from 0.05841 to 0.00693 in CT and from 0.03193 to 0.00418
in CP. Repeat the command with that file, RPM and a fresh destination.
The result supports testing section camber first. Residual bias and the actual
section polars remain open. The baseline stays available in comparison.json.
The BEMT columns in the CSV omit invalid or limited annular totals.

## Shaft torque and power

Open **Compare measurements → Shaft torque and power CSV** on an isolated
rotor or run the command below. Copy the [header](../examples/shaft-template.csv)
and supply a unique run ID, rotor dimensions and hand, conditions, signed drive
torque and signed tare, both in N·m. Convert reaction torque to drive torque
before import. A negative rotation requires negative drive torque for positive
power. Use absolute bounds on net torque after tare and rpm. Zero denotes
an explicitly assumed exact input. Leave both last fields blank unless an
independent mechanical power measurement and absolute watt bound are available.

```sh
python -m vortex.shaft rotor.json shaft-readings.csv --out results/shaft
python -m tools.shaft_study uiuc results/viscous.json --out results/shaft-study
```

The first command evaluates predictions at nominal speed. Derived power is
signed speed times net drive torque. All four speed and torque bound combinations
determine the range. Disjoint measured power bands, nonpositive lower bounds,
reversed flow, limited polars and low confidence withhold a point from scoring.
Repeated readings share the solve and retain their own residuals. Never combine
the derived and independent channels as separate confirmations from one sensor.
Electrical input power includes motor and drive losses and is unsuitable here.

The second command uses the [UIUC data](https://m-selig.ae.illinois.edu/props/propDB.html)
and the computed case below. The propeller tables report CP from the torque
test. For each observation Vortex calculates CQ = CP/(2π), P = CP ρ n³ D⁵
and signed Q = hand × P/(2πn), with n in rev/s. The SI equivalents use
the case density of 1.225 kg/m³ and the table rpm. They are two views of
one observation. Raw stand readings and density for each run are unavailable.

| Section model | Static scored | Tunnel scored | Torque MAE, common 11 | Power MAE, common 11 |
| --- | ---: | ---: | ---: | ---: |
| Generic | 0 | 38 | 0.05513 N·m | 33.71 W |
| Camber adjustment | 0 | 54 | 0.00648 N·m | 4.19 W |
| Computed profiles | 16 | 21 | 0.02930 N·m | 17.98 W |

Only 11 tunnel conditions of 129 measured points passed all three screens.
Compare the last two columns on that shared subset only. The computed profiles
missed static power by 10.17 W on average. Retain the camber option and check
the actual station shapes before adopting the computed profiles. Every point,
including all exclusions, remains in points.csv.

## Reynolds-dependent APC hypothesis

To test the assumed airfoils with Reynolds-dependent lift and drag, use the
same source files as the campaign below and the optional NeuralFoil package.

```sh
python -m vortex.viscous uiuc e63.dat clarky.dat --out results/viscous.json
python -m vortex.propbench --case results/viscous.json uiuc/apcsf_10x4.7_static_kt0835.txt --out results/static
```

This assigns E63 to the inner 70% of radius, Clark Y from 95% outward
and blends their coefficients in between. The medium model supplies
coefficients, with the lower confidence from medium and small. Using
NeuralFoil 0.4.9 and Ncrit 9, all 16 static cases passed the numerical
screens but underestimated both CT and CP. The mean biases were −0.03247
and −0.01326. Keep this model as a sensitivity check. Passing the
numerical screens does not establish the airfoil assignment or accuracy.

## Reproduce all eight APC tables

Save the [UIUC Volume 1](https://m-selig.ae.illinois.edu/props/volume-1/propDB-volume-1.html)
APC Slow Flyer 10×4.7 geometry, static data and seven powered tunnel sweeps in
one folder using the published filenames. Use E63 and Clark Y as above.

```sh
python -m vortex.campaign uiuc e63.dat clarky.dat --out results/uiuc
```

All nine input tables are checked against normalized SHA-256 fingerprints
before solving. The historical 10-inch, two-blade geometry is fixed. Profile
files and their raw hashes appear in the alternative case. The comparisons
use the published approximate station table, with no inferred production
revision. An APC PE0 from another year cannot replace that table.

Across 129 measured operating points, 18 lacked positive measured thrust or
power. The generic model passed the comparison screens at 38 points and
the camber correction at 54. Only 28 passed both, all from tunnel sweeps.
Mean absolute errors on those same points were 0.05646 and 0.00532 for
propeller CT, and 0.03101 and 0.00324 for CP, respectively. Both scores use
the n,D convention. These are absolute coefficient differences.
The camber correction improves predictions on this subset. The remaining
points, including the static sweep, limit the conclusion. Inspect coverage.csv
and rows.csv before reporting a mean. No measurements enter the controller.

See the [rotor discrepancy checks](discrepancies.md) for the separate ROBIN
and FPV studies.

## APC station and pitch audit

Open **Propeller database** and choose a PE0 from [APC geometry data](https://www.apcprop.com/propeller-technical-data/).
PE0 supplies inches, blade count and geometric twist. Vortex checks twist
against the leading-edge to trailing-edge pitch. Quoted and Prather pitch
are separate measurements. The default cutout uses the hub transition.
The browser loads planform and twist only. For section camber, an explicit
root and a measured geometry comparison use the CLI.

```sh
python -m vortex.apc 10x47SF-PERF.PE0 --e63 e63.dat --root 0.15 --reference results/static/case.json --out results/actual
python -m vortex.propbench --case results/actual/case.json --rpm 6023 apcsf_10x4.7_rd0839_6023.txt --baseline-case results/camber/case.json --out results/replay
```

The station export preserves the three pitch datums. Deltas interpolate
the PE0 geometry to the active reference stations. Twist excludes collective.
The total pitch delta includes it. Both cases in a paired run must have
the same working fluid, resolution, diameter, root, direction and blade count.
Keep the measured table, geometry versions and assumptions with the results.

For the [10×4.7 SF PE0](https://www.apcprop.com/propeller-technical-data-files/10x47SF-PERF.PE0)
dated February 24, 2026, the E63 to APC12 transition is at 98–100% radius.
The optional camber calculation uses the file's NACA 4412 equivalence for
APC12. It retains the generic lift cap and drag law. At a common 0.15 R
cutout, mean absolute differences from [UIUC geometry](https://m-selig.ae.illinois.edu/props/volume-1/data/apcsf_10x4.7_geom.txt)
across 18 stations are 1.351 mm of chord and 0.938° of twist.

At 6023 rpm the 11 points common to the two cambered cases gave mean absolute
CT and CP errors of 0.00590 and 0.00467 for the historical assumption and
0.01338 and 0.00723 for the PE0 model. These are different geometries and a
different subset from the eight-point symmetric comparison. The file does
not identify the blade used in the historical test. No automatic replacement
or calibration is made.

## Next measurements

Prioritize lift and drag data for the actual section at representative Reynolds
and Mach numbers. Check local loading against the published pressure integration,
and compare torque and power to a separately measured dataset. Repeat the mesh
study with larger domains and varied mixing before interpreting wake width or
velocity deficits quantitatively.
