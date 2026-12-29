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

## Scope and checks

- This is a separate screening calculation. The axial flow grid, 3D wake and ANVIL transfer retain their original meaning.
- Ground calculations require zero axial speed and at least 0.5 R clearance. In-plane speed must stay below the active root rotational speed. The solver rejects reverse flow and advancing tip Mach above 0.65.
- The model omits radial flow, nonuniform inflow, wake skew and swirl, flapping, control linkage dynamics, dynamic stall, compressibility and interactions with other rotors. Inspect polar limits and sampling sensitivity.
- The hover example at one radius and zero in-plane speed recovers an induced velocity factor of 0.9375. At large clearance the model returns to its free-air limit. Reversing shaft direction reverses the rolling moment and shaft torque while preserving thrust and power. These are numerical consistency tests. Experimental validation is pending.
