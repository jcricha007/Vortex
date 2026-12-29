# Forward flight and ground effect

Open **Forward flight & ground effect** with a single rotor. Set the freestream component along +X in m/s, a ground clearance in rotor radii if needed, and the angular sampling. The existing axial speed remains the component along +Z. Leave clearance empty for free air. The reference row always uses the same uniform model with zero in-plane speed and no ground.

```sh
python -m vortex.flight examples/hover.json --speed 5 --height-R 1 --samples 144 --out results/forward
```

The comparison reports thrust, shaft power, torque, peak tip Mach, blade thrust variation and mean hub bending moments. Use the slider to read the first blade's thrust and rotating root moments through one turn. `azimuth.csv` includes time, absolute azimuth, thrust and signed torque on the air, root bending on the blade, section angle-of-attack limits and a polar flag. `flight.json` adds the input case, model, reference, angle samples and warnings.

## Cyclic pitch and hub trim

Enter cosine and sine cyclic in degrees. At absolute azimuth ψ, each blade's
pitch is the local twist plus collective plus A cos ψ + B sin ψ. Positive A
adds pitch at +X and positive B adds pitch at +Y, regardless of rotation.
The plot advances by time since the initial phase. The slider and CSV show
absolute azimuth and the applied cyclic. The CSV pitch offset includes collective
and cyclic, before local twist. The free-air axial reference uses zero cyclic.

```sh
python -m vortex.flight examples/hover.json --speed 3 --cos-deg 0.1 --sin-deg -0.3 --out results/manual
python -m vortex.flight examples/hover.json --speed 3 --trim --samples 144 --out results/balanced
```

**Trim hub Mx and My** uses the two entered coefficients as starting values.
RPM and collective stay fixed. Compare thrust and power to the zero cyclic row
at the same airspeed and clearance. The JSON stores accepted iterations,
their actual controls and the moment tolerance. The solver recomputes momentum
inflow at every trial, estimates the two moment derivatives by centered
differences and shortens Newton steps until the moment norm decreases. The
stopping tolerance is the larger of 1e−10 N m and 1e−8 times thrust times radius.

The amplitude limit keeps every active section between 0 and 60 degrees over
the full revolution, including angles between samples. Trim rejects a final
point with coefficient clipping or reported confidence below 0.8. Manual mode
still shows these points with warnings. The generic airfoil model has no
confidence data. A numerically balanced rotor can still have substantial
oscillatory loads, and this model does not solve vehicle force or attitude trim.

## Model

The rigid blade elements share the section lookup, radial strips and tip-loss correction of the steady disk. At azimuth θ their chordwise speed is Ωr + s V sin θ, where Ω is positive speed, s is shaft direction and V is the in-plane air velocity. The advancing side switches for a reversed shaft. Per-blade sectional forces are averaged in azimuth and summed over the rotor. Mx and My are moments on the rotor due to axial force about the shaft center.

The positive free-air equivalent inflow v satisfies T = 2 ρ A v sqrt(V² + (Vz + v)²) with T obtained from the blade elements. The solver uses bisection and checks the dimensional residual. Near level ground the induced velocity supplied to the sections is v multiplied by 1 − (R / 4h)² / (1 + (V / v)²). This adapts the fixed-thrust induced-power ratio to a fixed-pitch iteration. Profile drag receives no ground multiplier. See [uniform forward inflow](https://kumar-sumeet.github.io/HeliAeroNotes/Lectures/4_ForwardFlight/ForwardFlight.html) and [Khromov and Rand, equations 1.1–1.2](https://www.icas.org/icas_archive/ICAS2008/PAPERS/085.PDF).

## Compare measured controls

Open **Compare measurements → Forward flight and cyclic**. Choose the ROBIN
reference to run a bundled comparison without replacing the edited rotor, or
import a flight CSV for the current geometry. The command-line equivalent is

```sh
python -m vortex.forward examples/robin.json examples/robin.csv --samples 144 --cells 24 --control-error-deg 0.5 --out results/forward-check
```

The full NASA table includes three conditions outside the model's speed range.
The command saves forward.json and residuals.csv, identifies the failed points
and exits with status 2 when any condition failed. Inspect the reported reasons.

Use the example CSV header. Each point identifies one operating condition.
The speed is total airspeed. Forward shaft tilt resolves it into the in-plane
cosine and positive axial sine components. Enter collective in the case twist
datum and sine and cosine controls in the absolute azimuth convention above.
Controls are replayed as recorded. No cyclic trim is performed.

Compare CT = T/(ρπR²(ΩR)²), thrust_N, shaft_power_W, signed torque_Nm, Mx_Nm
or My_Nm. CT_per_sigma uses rectangular solidity Bc/(πR). Leave azimuth blank
for rotor totals. For blade_thrust_N, root_flap_Nm and root_edge_Nm enter the
measured blade azimuth in degrees. Periodic interpolation wraps through zero and
respects shaft direction. The optional uncertainty is an absolute half-width
in the channel's units. Limited and low-confidence predictions stay available
for review and are excluded from error summaries. Failed points have no prediction.

### Pitch sensitivity

Set **Pitch uncertainty** in degrees or use `--control-error-deg` to perturb
collective and the two cyclic terms independently. Each compared condition
runs the eight combinations of positive and negative offsets. Leave it blank
or set zero to skip the sweep. Each channel retains its nominal value and
statistics. Its corner_min and corner_max include only combinations that pass
the same screening. Check corner_count and the individual controls, status and
warnings in forward.json. A partial range omits rejected combinations. Eight
samples cannot establish extrema between samples or a confidence interval.

### ROBIN cross-check

The 12 conditions use [NASA TM-2000-210286, Table 4](https://ntrs.nasa.gov/citations/20000057579).
The four-blade articulated rotor has a 33.88 in radius, 2.61 in chord, 24%
cutout and −8° twist. The collective datum is at 75% radius. The input speed
uses the reported advance ratio times nominal tip speed at 2,000 rpm. The
summary distinguishes freestream_advance_ratio from the in-plane advance_ratio.
Use the tail as zero azimuth. We use −A1, −B1 and the negative shaft angle
for additive cosine pitch, sine pitch and forward tilt respectively, consistent
with [Georgia Tech, Tables 6–8 and Eq. 46](https://repository.gatech.edu/server/api/core/bitstreams/ab597fb9-5000-4b42-b8fe-a03502e04be8/content).
For the middle loading at μ = 0.051 the NASA table gives CT/σ = 0.0649.
The 0.0639 value in a [secondary source, Table 3.6](https://repository.gatech.edu/bitstreams/298554b0-9169-401b-833b-23545294ed89/download)
appears at μ = 0.012 in the primary report.

At 24 cells/R and 144 samples per turn all eight compared conditions overpredict
thrust. The mean CT/σ error is +0.04151. The high-load μ = 0.151 condition hits
the lift limit. All three μ ≥ 0.231 points exceed the 0.65 advancing-tip Mach
limit with the nominal air properties. Keep these rows visible and unscored.

| Middle loading | NASA CT/σ | Predicted CT/σ | Bias | Screened combinations at ±0.5° | Sampled CT/σ range |
| --- | ---: | ---: | ---: | ---: | ---: |
| μ = 0.051 | 0.0649 | 0.10999 | +69.5% | 8/8 | 0.10409 to 0.11595 |
| μ = 0.151 | 0.0656 | 0.11302 | +72.3% | 6/8 | 0.10554 to 0.12050 |

Neither the sampled control errors at NASA's stated ±0.5° accuracy nor grid
refinement explains the mismatch. At μ = 0.151 and middle loading, refining
from 12 to 40 cells/R moved CT from 0.01117 to 0.01106. The rigid rotor
omits sideslip, coning, flapping, compressibility, hub and fuselage interactions.
The thrust comparison leaves hub moments and blade histories unverified.
Check blade motion, airfoil data and inflow before using the model to set controls.

## Nonuniform inflow and flapping

**Forward flight & ground effect** controls both the interactive rotor and the
measurement replay. The default is still uniform inflow with rigid blades.
Try the following at a single forward-flight condition.

```sh
python -m vortex.flight examples/robin.json --speed 20 --inflow linear --inertia-kg-m2 0.04 --out results/hinge
python -m vortex.flight examples/robin.json --speed 20 --inflow linear --flap-deg 3 -1 0.5 --out results/prescribed
```

The same switches work on `vortex.forward`. A prescribed triple is coning,
cosine and sine in degrees at absolute azimuth. Positive flap is upstream.
The same triple applies at every condition in one replay. The tip induced
velocity, blade angle and signed time derivative appear in the azimuth CSV.
The axial reference remains a rigid free-air rotor without cyclic.

The linear model retains the fore-aft term in [NDARC, section 12-4.1.3](https://ntrs.nasa.gov/api/citations/20230003601/downloads/NASA%20TP-20220000355%20appxA.pdf).
Induced velocity varies as the mean times 1 + k (r/R) cos ψ, with
k = (15π/32) tan(χ/2) and skew χ from the in-plane and total normal
mean velocities. The thrust balance uses disk-mean momentum. Induced power
integrates each strip force times its local induced velocity. A local
upwash region triggers a warning. The analytic model omits lateral gradients.

For small angles, the additional normal velocity is r β̇ + V β cos ψ.
See [NASA's relative velocity calculation](https://ntrs.nasa.gov/citations/19910005490).
Given a **per-blade** flap inertia, the central-hinge option balances thrust
and the mean and first harmonics of the [flap moment equation](https://ntrs.nasa.gov/citations/19930094488)
I Ω² (β″ + β) = M with derivatives in rotor phase. The first harmonics
cancel on the left. Hub trim is disabled for a free hinge. Reported moments
are aerodynamic. Gravity, hinge springs, lag and higher harmonics
are omitted. Inputs and solutions are limited to 12° peak flapping.

At 144 samples and 24 cells/R, using illustrative inertias of 0.04 and
0.08 kg m² with the gradient changed the mean CT/σ error on the same eight
ROBIN conditions from +0.04151 to +0.04153 and +0.04154. At μ = 0.151 and
middle loading, coning changed from 5.34° to 2.67° between these inertias.
The thrust bias remains. Neither inertia is a measured ROBIN property.

The advancing tip Mach check takes the maximum over a full turn. With a rigid
blade and uniform inflow this occurs at the advancing azimuth. For flapping or
a gradient, Vortex checks the stationary points of the squared relative speed
using the tangent half-angle substitution. This catches peaks between output
samples even for an offset starting phase. The load integration still depends
on azimuth resolution.

## Offset hinge and independent measurements

Set **Hinge radius** in mm in the workbench or `--hinge-m` in metres.
For an offset e, flap-rate velocity uses (r − e) β̇ and aerodynamic hinge
moment integrates thrust with arm r − e. Supply both blade inertia I and first
mass moment S about that hinge when solving flap motion. The small-angle
[centrifugal restoring term](https://ntrs.nasa.gov/citations/19800006879)
is Ω² (I + e S) β. The first harmonics retain Ω² e S after cancellation of
angular inertia. A zero offset recovers the central-hinge solution.

NASA reports e = 2 in and a zero first-harmonic trim target for ROBIN. The
control table does not give a measured motion history. With the documented
offset and illustrative I = 0.04 kg m² and S = 0.075 kg m, mean CT/σ bias
on the same eight common points was +0.04156. The solved first harmonics
at μ = 0.151, middle loading were −1.00° cosine and −0.62° sine. The model
misses the trim target with these assumptions.

```sh
python -m vortex.forward examples/robin.json examples/robin.csv --cells 24 --inflow linear --hinge-m 0.0508 --inertia-kg-m2 0.04 --first-moment-kg-m 0.075 --out results/offset
```

To prescribe measured motion, select the optional observations file before
loading flight measurements or pass `--observations observations.csv`. Use
the header `point,azimuth_deg,r_over_R,flap_deg,induced_m_s`. Provide at
least four samples per fitted channel for each point. Leave unused channels
blank. Flap uses absolute azimuth. For velocity supply radius fraction and
normal induction on the disk, excluding freestream and blade motion. Choose
rigid blades for measured flap and uniform inflow for measured induction.

The least-squares fit uses a constant plus cosine and sine for flap, or
a plane in x/R and y/R for induction. Its slopes divided by the fitted
mean replace the analytic gradients. Momentum still sets the operating
mean. Inspect observation hashes, per-point coefficients, residual RMS and
conditioning in forward.json. Every pitch perturbation keeps the same fit.
For independent scoring, use azimuth-resolved `flap_deg`, `tip_induced_m_s`
or `hinge_flap_Nm` in the main measurements CSV. A fitted input cannot
also be a scored channel for that point.

## Check the measured trace before fitting

```sh
python -m vortex.motion_check examples/c8534-approx.csv --max-order 4 --out results/motion
```

Use the observations format above. The check fits each point separately.
Each blade model uses a constant plus cosine and sine pairs through the given
order (1–6). Disk velocity always uses a plane. For each sample it predicts
the omitted value using only the others. **summary.csv** compares the fit
and held-out RMS in degrees or m/s. **holdout.csv** gives each prediction
and its signed error (prediction minus observation). **motion.json** includes
the coefficients and input digest. An unsupported order is withheld if
there are too few samples, the fit is rank deficient or the estimated upper
bound on the condition number after any omission exceeds 100.

The example contains 24 approximate visual readings at 15° intervals from
the black corrected flight-test trace on [page 7 of Ormiston's 2004
UH-60 workshop presentation](https://rotorcraft.arc.nasa.gov/Research/Programs/UH-60%20pdfs/Airloads_WkshpFinal.pdf#page=7).
Counter C8534 is at 158 knots. The readings are rounded to 0.1° and have
additional plot-reading uncertainty. Use them only to check the fit.

| Highest harmonic | Fit RMS | Held-out RMS | Largest held-out error magnitude |
| ---: | ---: | ---: | ---: |
| 1 | 0.76° | 0.87° | 1.72° |
| 2 | 0.32° | 0.40° | 0.73° |
| 3 | 0.11° | 0.16° | 0.35° |
| 4 | 0.08° | 0.13° | 0.30° |

Neighboring points on one trace are correlated. This checks interpolation
within a revolution. It cannot validate the flight solver, other rotors or
unseen operating points. In particular, keep this trace separate from ROBIN.

## Higher harmonics and time response

Choose one to four flap harmonics in the workbench or add `--harmonics 3`
to a flight or forward comparison. The default remains one. Enter coning
followed by cosine and sine pairs in harmonic order for prescribed motion.
Measured flap requires at least 2k + 2 distinct samples for order k. The
disk velocity plane remains first order. The solver differentiates each
pair at its own frequency and checks peak flap and advancing Mach between
output samples. Repeat with more azimuth samples to check integration error.

For the articulated model each pair sees the effective stiffness
Ω² [(1 − k²) I + e S]. The numerical balance includes every retained pair.
This describes a rigid blade on an ideal hinge, with no elastic flap modes.
On the 12 ROBIN cases above, eight qualified for scoring at all orders,
one needed review and three failed. Changing from one to four harmonics
changed mean CT/σ bias from +0.041560 to +0.041564.

The separate axial time model in `vortex.inflow` advances the induced
velocity v in m/s. It uses the [uniform apparent mass in equation 4](https://ntrs.nasa.gov/api/citations/19870015049/downloads/19870015049.pdf#page=10)
and a downstream axial speed V. The derivative is
(T/(ρ A) − 2 v (V + v)) / (128 R/(75 π)). Re-evaluate element thrust and
power at all four Runge–Kutta stages. At equilibrium this recovers the
free-air uniform axial flight calculation. This time model excludes
flapping, lateral inflow, ground proximity and resolved wake transport.

## Scope and checks

- This is a separate screening calculation. The axial flow grid, 3D wake and ANVIL transfer retain their original meaning.
- Ground calculations require zero axial speed and at least 0.5 R clearance. In-plane speed must stay below the active root rotational speed. The solver rejects reverse flow and advancing tip Mach above 0.65.
- The model omits radial flow, resolved wake skew, swirl, control linkage dynamics, dynamic stall, compressibility and interactions with other rotors. Inspect polar limits and sampling sensitivity.
- The hover example at one radius and zero in-plane speed recovers an induced velocity factor of 0.9375. At large clearance the model returns to its free-air limit. Reversing shaft direction reverses the rolling moment and shaft torque while preserving thrust and power. These are numerical consistency tests. Experimental validation is pending.
