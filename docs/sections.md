# Section physics and reference loads

## Generate an airfoil polar

In **Fluid & section model → Generate screening polar**, choose a four-digit NACA section or a Selig DAT outline. KATANA's unposed `profiles-xy` CSV files also work. Enter the assumed zero-lift drag and quadratic drag factor, apply the grid and save its JSON to keep the source label and fingerprint. **Import polar CSV or JSON** reopens it. Applying a grid replaces the active section model.

```sh
python -m vortex.airfoil --naca 2412 --out results/2412
python -m vortex.airfoil --dat foil.dat --cd0 .011 --quadratic .02 --out results/custom
python -m vortex.airfoil --katana path/to/cad-handoff --out results/profiles
python -m vortex run examples/propeller.json --polar-grid results/2412/polar.csv --out results/foil-run
```

The generator integrates the camber slope with [thin airfoil theory](https://ocw.mit.edu/courses/16-100-aerodynamics-fall-2005/ff4a132896f0cf896b9f82929a55a40a_16100lectre16_cg.pdf). Coordinates run from the upper trailing edge through a common leading edge and back along the lower surface. Both surfaces must be single-valued in x. The KATANA handoff option checks each profile fingerprint and retains its authored blade span fraction. For a root offset or precone, remap these fractions to shaft radius before using that grid.

The estimate uses $C_l=2\pi(\alpha-\alpha_0)$ in radians, with $C_d=C_{d0}+k C_l^2$ as a separate assumption. The default coefficients reproduce the generic Vortex drag law. The common angle range extends at most 10° either side of each zero-lift angle in half-degree steps. NACA 2412 gives about −2.077° zero lift. This model omits thickness effects, stall, viscous Reynolds dependence and compressibility. For quantitative work supply section-specific measurements or a separately evaluated polar.

`polar.json` retains the section metadata. `polar.csv` and its source sidecar serve Vortex. For up to 16 sections, `katana-polar.csv` repeats identical coefficients at the Reynolds and Mach bounds so KATANA's bounded interpolator can query the constant model. Repetition adds no Reynolds or Mach information. Verify radial coverage before transfer.

## Reynolds-dependent generation

Enter two or more Reynolds levels in the workbench or supply `--re` to the airfoil builder. Leave this field blank to keep constant coefficients. Two paths are available.

```sh
python -m vortex.airfoil --naca 2412 --re 25000 50000 100000 250000 500000 1000000 --out results/re-grid
python -m vortex.airfoil --katana results/heli/cad --re 10000 50000 100000 250000 --out results/heli-grid
python -m vortex.airfoil --xfoil low.pol medium.pol high.pol --out results/xfoil-grid
```

**Analytic estimate.** For NACA, DAT and KATANA profiles the specified Cd0 is the reference drag at Re 100,000. The adjustment is twice the change in mean smooth-plate skin friction from that reference, approximating the two sides of the section. Use 2–32 distinct levels between 10,000 and 10 million. Lift stays fixed. The laminar relation 1.328 / sqrt(Re) joins the turbulent relation 0.074 / Re^0.2 minus a correction proportional to 1/Re at an assumed transition of 500,000. The join is continuous. See [NASA's flat-plate correlations](https://ntrs.nasa.gov/citations/20060053240). This sensitivity estimate omits transition physics on the actual airfoil, separation and stall. Retain a measured drag reference when available.

**External section data.** Supply one fixed-Re, Mach-zero XFOIL text polar per level. Files must share the same airfoil label, Ncrit and angle grid. Verify transition settings, geometry and convergence independently. Vortex reads Cl and Cd directly, retains each input digest and rejects missing or repeated grid points. It does not invoke XFOIL. A singleton Mach axis has constant coefficients.

The generated Vortex grid uses log-Re interpolation and flags out-of-range queries. The KATANA CSV preserves all supplied Reynolds bounds and repeats the Mach-independent values at the Mach endpoints. The builder omits the KATANA CSV when the expanded grid exceeds KATANA's dimensions. With the FPV sample, five stations and five Reynolds levels, the native KATANA interpolator agreed with Vortex at three interior points to within 1e-12. This checks data exchange only.

## Compute KATANA station polars

With optional [NeuralFoil](https://github.com/peterdsharpe/NeuralFoil) in the
active environment, use the original KATANA CAD export directory and its
converged runs. This example requests additional incidence coverage so the
new loading can move the operating point.

```sh
python -m vortex.sectionmodel results/fpv results/run3000 results/run2400 results/run4500 --alpha -12 12 --replay --out results/profile-study
```

The generator verifies each unposed station against its CAD digest and
normalizes by local chord. It retains the actual thickness and trailing
edge. By default it evaluates the medium and small networks at Mach zero
and Ncrit 9. Select another pair with `--models` or change `--ncrit` for
an appropriate tunnel condition. The first supplies Cl and Cd. The grid
keeps the lower confidence of each pair. A confidence value estimates
model behavior and cannot establish physical accuracy. Both networks
share the same underlying approach.

Inspect models.csv for paired predictions and original request membership,
model.json for geometry fingerprints and disagreements, and replay.csv for
the new operating envelope. case.json applies the computed grid to the first
run. Import grid.csv in the workbench only for the corresponding geometry.
Review any local reverse flow, clamping or low confidence before using
these results in design studies.

The KATANA 0.7.0 FPV example with NeuralFoil 0.4.9 produced 750 rows at five
stations, six Reynolds numbers and 25 angles. Two of the original 150 queries
and 66 of the expanded 750 were below 0.8 confidence. At Re 10,533 and 3°,
the medium model gave Cl/Cd pairs 0.0495/0.0473 at 47% span and
0.0979/0.0433 at 81%. At 12 cells/R the three replays covered all strip
queries but had local reversed flow at 95.8% span. The 2,400 rpm run also
had low interpolated confidence. All three remain under review.

## Measured low-Reynolds polars

Import a UIUC LSAT drag file (.DRG or .txt) or a single-profile CSV with header
`reynolds,alpha_deg,cl,cd` through the polar import button. Keep each surface
condition and airfoil separate. The importer uses the mean drag column alongside
the lift and incidence from the same run. A lift-only file contains moment
instead of drag and is rejected. For a local check use the UIUC
[MH32](https://m-selig.ae.illinois.edu/pd/pub/lsat/vol2/MH32.DRG),
[S5010](https://m-selig.ae.illinois.edu/pd/pub/lsat/vol2/S5010.DRG) or
[clean E387](https://m-selig.ae.illinois.edu/pd/pub/lsat/vol4/e387_c_drg.txt) data.

```sh
python -m vortex.airfoil --measured MH32.DRG --out results/mh32
```

The command keeps every breakpoint within the common angle range. It linearly
interpolates the other curves onto these angles. Queries use log Reynolds number.
The resulting grid holds span and Mach constant. Check the recorded gaps between
measurements in polar.json. Interior Reynolds levels are withheld one at a time,
then predicted from adjacent sweeps at their original measurement angles. With
only two levels no such check is possible.

The MH32 example spans Re 59,500 to 298,800 and −3.77° to 11.55°. Holding out
Re 99,400 gave mean absolute errors of 0.0170 in Cl and 0.00171 in Cd over ten
angles. These quantify interpolation for that profile only. The FPV sample needs
matching sections. Its original 3000 rpm run sampled down to Re 1,693, with
an acquisition margin down to about Re 1,524. The importer accepts measurements
there when supplied. Using an unrelated airfoil or extending the endpoints
would conceal the missing data.

## Low-Reynolds interpolation check

Select **Inverse square root of Re** before importing a measured sweep in
the workbench. Compare the reported errors with standard log Re on the same
withheld sweeps. Log Re stays the default. The alternative blends both Cl
and Cd in proportion to the change in 1/√Re. This is a testable interpolation
assumption. It does not predict transition or infer a new section shape.

```sh
python -m vortex.airfoil --measured MH32.DRG --re-law inverse-sqrt --out results/mh32-check
python -m vortex.sectionstudy results/fpv results/run3000 --data filled.csv --kind measured --source "Tunnel series" --re-law inverse-sqrt --out results/sections
```

Each interval has two to eight log-spaced subintervals. Vortex reduces the
count to fit KATANA’s 32-level limit when possible. If the table still
exceeds it, Vortex keeps the full grid and omits the KATANA CSV. The saved grid and the
withheld check both use this approximation to preserve interchange with
standard polar readers. Only `measured_reynolds` or `station_test_levels`
identify test levels. No extrapolation is added. Supply a complete measured
set for each KATANA profile. The common range must cover all operating points.

| Clean UIUC sweep | Held-out samples | Cl MAE, log → inverse square root | Cd MAE, log → inverse square root |
| --- | ---: | ---: | ---: |
| MH32 | 20 | 0.01537 → 0.01534 | 0.001263 → 0.001221 |
| S5010 | 19 | 0.01822 → 0.01716 | 0.002377 → 0.001880 |
| E387 | 65 | 0.00718 → 0.00598 | 0.000747 → 0.000570 |

KATANA 0.7.0 read all three expanded grids at 25, 25 and 31 Reynolds
levels. The largest difference over 429 interior Cl/Cd queries was
4.45 × 10⁻¹⁶ or less. This checks exchange precision only.

These profiles informed the interpolation choice. Their lowest test Re
is 59,500. None establishes accuracy at the much lower FPV Reynolds numbers.

Vortex precomputes the span interpolation for fixed disk strips on
Mach-independent grids. The 3,000 rpm FPV case gave the same power and
thrust to roundoff in 5,740 steps. Median time for 2,000 load evaluations
over eight alternating trials fell from 0.324 to 0.148 s on one workstation.
The speedup applies to the lookup and force calculation. Reversed flow
still disqualifies this case.

## KATANA station measurements

First export with `vortex.katana --cad` and solve one or more steady runs
using the same posed rotor. The following example includes three speeds.

```sh
python -m vortex.sectionstudy results/fpv results/run3000 results/run2400 results/run4500 --out results/request
python -m vortex.sectionstudy results/fpv results/run3000 results/run2400 results/run4500 --data filled.csv --kind measured --source "Tunnel and test series" --out results/sections
python -m vortex run results/sections/case.json --out results/recheck
```

The request includes normalized, unposed station coordinates and a blank
Cl/Cd template. Keep the station number and original KATANA profile digest
with each reading. Give calculated data the `computed` label. Each station
requires at least two Reynolds sweeps and two angles per sweep. The importer
combines the common range across profiles using linear incidence and log-Re
interpolation. It rejects incomplete data or ranges missing any observed
query. Review the withheld-sweep errors in polar.json. The exported case uses
the first run and a Mach-independent grid. Check coverage again after solving.

The KATANA FPV tri-blade example at 2400, 3000 and 4500 rpm had five
distinct section profiles and sampled Re 1,355 to 16,417. With acquisition
margin this calls for six Reynolds levels, 1,219 to 18,059, and incidence
1° to 5°. Span interpolation assigns about 85% of the summed absolute torque
to the 47% and 81% stations. These weights prioritize tests and do not
estimate coefficient errors. The template contains no invented coefficients.

## Low-Reynolds reference and balance data

```sh
python -m vortex.sectiontest compare results/fpv/case.json examples/naca0012-low-re.csv --span 0.81 --out results/reference
python -m vortex.sectiontest reduce results/request/request.json balance.csv --source "Test series and coupon revision" --out results/reduced
```

The first command checks sparse Cl or Cd observations at one active station.
It never creates a polar from isolated readings. The NACA 0012 checks include
three zero-incidence Cd measurements from [Zhou et al., page 8](https://doi.org/10.1016/j.ijheatfluidflow.2010.07.008)
and four approximate Cl readings from [Ohtake et al., figures 5 and 9](https://www.jstage.jst.go.jp/article/jjsass/55/644/55_644_439/_article/-char/en).
The plot readings are visual estimates, useful for large discrepancies only.
At Re 10,500 the generic law gives Cd 0.012 versus measured 0.038 at 0°.
At Re 10,000 and 5° it gives Cl 0.55 versus roughly 0.19. The 81% FPV
station is close in thickness to NACA 0012. Its precise shape, roughness,
flow conditions and other blade stations still require separate checks.

For direct testing, fill **balance-template.csv** from the station request.
Duplicate rows for repeated observations, with a unique run ID per reading.
Supply actual test coupon chord and span, incident speed, density, kinematic
viscosity, wind-axis lift and drag, and both signed tares in SI units.
The reducer subtracts tares and divides by dynamic pressure times planform
area. It checks each reading against the target Reynolds number within 2%
by default. Adjust with `--max-re-error-pct` for a documented test tolerance.
Do not average across different surface treatments or tunnel setups.

Inspect missing targets in report.json and sample standard deviations in
repeatability.csv. Single readings have no scatter estimate. Use polars.csv
with `vortex.sectionstudy --data` and the same source and measured label
after checking the tunnel corrections. The common-domain checks still apply.

## Section data coverage

After a steady solve open **Section data coverage** for the actual Reynolds number, Mach, span and angle at each strip. The same data appear in `polar-strips.csv` and `polar-coverage.json`. The latter records which axes were held constant, observed and table ranges, and a suggested grid per rotor. Constant axes accept all queries by construction. A numerical lookup inside the bounds does not establish physical accuracy.

A strip is flagged once if the lookup clips, the generic lift cap is reached, or supplied confidence is below 0.8. Reasons can overlap. The flagged load fraction is the sum of absolute flagged strip contributions divided by the total of their absolute values. The metric stays undefined for a zero denominator. It estimates exposure to missing section data, not the size of the resulting error. Review unsettled runs separately. The suggested levels extend Re by about 10% on either side and angle by 1° on either side. They describe data to acquire. Do not extend an existing table by copying edge values to these bounds.

With KATANA's FPV tri-blade and a five-level table starting at Re 10,000, nine of eleven strips fell below the first Reynolds level. They accounted for 67.25% of absolute thrust and 62.52% of absolute torque in that run. The smallest requested Re was 1,524, below the built-in plate model's permitted range. Use independent section data there.

## Tabulated data

Use **Fluid & section model → Import polar grid CSV** or add `--polar-grid section.csv` to a run. Vortex accepts KATANA's six-column CSV with optional confidence.

```csv
radius_fraction,reynolds,mach,alpha_deg,cl,cd
0,100000,0,-10,-0.9,0.03
0,100000,0,10,0.9,0.03
```

The two lines illustrate the format only. Use a complete Cartesian grid. Singleton span, Reynolds and Mach axes specify constant data on that axis. Interpolation is linear in log Reynolds number and in the other coordinates. Endpoint clamping sets a per-ring flag. Confidence below 0.8 raises a warning. A confidence of -1 means the source supplied none. The normalized coefficient data, source label and fingerprint travel with each saved case. Check that the section data still applies after changing rotors.

The optional [NeuralFoil](https://github.com/peterdsharpe/NeuralFoil) adapter needs a local installation and a Selig section. It writes an incompressible polar for -20° through 20° and a source sidecar with model version and geometry digest. The CLI reads the sidecar. The browser records the CSV name.

```sh
python -m tools.neuralfoil_grid foil.dat --re 50000 100000 250000 500000 --out section.csv
python -m vortex run examples/hover.json --domain 1 1.5 --cells 8 12 --out results/domains
```

The separate BEMT solver brackets the positive powered inflow branch of the thrust and angular momentum balances. It iterates the polar lookup with induced speed. Prandtl loss acts on annular momentum here and on distributed forces in the flow solver. Unbracketed or nonpropulsive sections invalidate the reference total. Each result includes radial and total BEMT loads in `bemt.json`. Generic section cases include `ccblade.csv` for an optional external check with [CCBlade.jl](https://github.com/byuflowlab/CCBlade.jl). Run `julia tools/ccblade.jl results/domains/point-001/ccblade.csv` to print CCBlade's radial loads. Compare the two methods with care around the root, tip and high induction.

For the 8° example at 12 cells/R, scaling the domain from 1 to 1.5 changed thrust from 548.43 to 543.73 N and shaft torque from 60.63 to 60.44 N·m. The annular solution gave 662.21 N and 72.49 N·m at both sizes. These differences are model sensitivities. The BEMT totals do not establish accuracy. See the [measured comparison](verification.md). NeuralFoil and Julia are optional and were unavailable for the baseline run.
