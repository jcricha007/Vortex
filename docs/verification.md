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

## Next measurements

Prioritize lift and drag data for the actual section at representative Reynolds
and Mach numbers. Check local loading against the published pressure integration,
and compare torque and power to a separately measured dataset. Repeat the mesh
study with larger domains and varied mixing before interpreting wake width or
velocity deficits quantitatively.
