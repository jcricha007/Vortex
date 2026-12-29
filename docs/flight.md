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

## Scope and checks

- This is a separate screening calculation. The axial flow grid, 3D wake and ANVIL transfer retain their original meaning.
- Ground calculations require zero axial speed and at least 0.5 R clearance. In-plane speed must stay below the active root rotational speed. The solver rejects reverse flow and advancing tip Mach above 0.65.
- The model omits radial flow, nonuniform inflow, wake skew and swirl, flapping, control linkage dynamics, dynamic stall, compressibility and interactions with other rotors. Inspect polar limits and sampling sensitivity.
- The hover example at one radius and zero in-plane speed recovers an induced velocity factor of 0.9375. At large clearance the model returns to its free-air limit. Reversing shaft direction reverses the rolling moment and shaft torque while preserving thrust and power. These are numerical consistency tests. Experimental validation is pending.
