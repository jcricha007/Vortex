# Forward flight and ground effect

Open **Forward flight & ground effect** with a single rotor. Set the freestream component along +X in m/s, a ground clearance in rotor radii if needed, and the angular sampling. The existing axial speed remains the component along +Z. Leave clearance empty for free air. The reference row always uses the same uniform model with zero in-plane speed and no ground.

```sh
python -m vortex.flight examples/hover.json --speed 5 --height-R 1 --samples 144 --out results/forward
```

The comparison reports thrust, shaft power, torque, peak tip Mach, blade thrust variation and mean hub bending moments. Use the slider to read the first blade's thrust and rotating root moments through one turn. `azimuth.csv` includes time, absolute azimuth, thrust and signed torque on the air, root bending on the blade, section angle-of-attack limits and a polar flag. `flight.json` adds the input case, model, reference, angle samples and warnings.

## Model

The rigid blade elements share the section lookup, radial strips and tip-loss correction of the steady disk. At azimuth θ their chordwise speed is Ωr + s V sin θ, where Ω is positive speed, s is shaft direction and V is the in-plane air velocity. The advancing side switches for a reversed shaft. Per-blade sectional forces are averaged in azimuth and summed over the rotor. Mx and My are moments on the rotor due to axial force about the shaft center.

The positive free-air equivalent inflow v satisfies T = 2 ρ A v sqrt(V² + (Vz + v)²) with T obtained from the blade elements. The solver uses bisection and checks the dimensional residual. Near level ground the induced velocity supplied to the sections is v multiplied by 1 − (R / 4h)² / (1 + (V / v)²). This adapts the fixed-thrust induced-power ratio to a fixed-pitch iteration. Profile drag receives no ground multiplier. See [uniform forward inflow](https://kumar-sumeet.github.io/HeliAeroNotes/Lectures/4_ForwardFlight/ForwardFlight.html) and [Khromov and Rand, equations 1.1–1.2](https://www.icas.org/icas_archive/ICAS2008/PAPERS/085.PDF).

## Scope and checks

- This is a separate screening calculation. The axial flow grid, 3D wake and ANVIL transfer retain their original meaning.
- Ground calculations require zero axial speed and at least 0.5 R clearance. In-plane speed must stay below the active root rotational speed. The solver rejects reverse flow and advancing tip Mach above 0.65.
- The model omits radial flow, nonuniform inflow, wake skew and swirl, flapping, cyclic control, dynamic stall, compressibility and interactions with other rotors. Inspect polar limits and sampling sensitivity.
- The hover example at one radius and zero in-plane speed recovers an induced velocity factor of 0.9375. At large clearance the model returns to its free-air limit. Reversing shaft direction reverses the rolling moment and shaft torque while preserving thrust and power. These are numerical consistency tests. Experimental validation is pending.
