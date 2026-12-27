# Steady loads on each blade

Run a converged isolated or coaxial case. In **3D wake**, switch on **Mean blade forces** to see the aerodynamic reaction on each blade. Arrows rotate with the blade during playback but retain the steady mean load. The peak label gives the largest line load across both rotors. The longest possible arrow is 0.32 R before projection. The display samples up to twelve strips per blade. Use a side or oblique view to see the axial component.

In **Blade loading**, select the rotor and choose flap bending, edge bending, axial shear or tangential shear. Move the cut slider from the active root to the free tip. Each value describes the outboard aerodynamic load on one blade, reduced to the selected cut. Use the original ring quantities to inspect totals over all blades.

## Export

Every converged run directory and workbench ZIP includes the following files. The step-limit case retains its usual diagnostics but omits the handoff.

| File | Contents |
| --- | --- |
| `blade-loads.json` | Coordinate convention, assumptions, warnings and per-stage cut results |
| `blade-strips.csv` | One integrated force vector in N at each strip midpoint for each blade, with position, strip width and local line loads in N/m |
| `blade-roots.csv` | Equivalent resultant force in N and bending moment in N m about the listed root point for each blade |
| `blade-cuts.csv` | One representative blade per rotor, from the active root to the tip, with shear and bending at every strip boundary |

Choose either the strip forces or the equivalent root resultants for a load case. Applying both would double the load. The strip vectors already include the width. Stage and blade numbering start at one. Exported coordinates use metres and the input phase at time zero. Blade indices advance by equal positive azimuth increments about +Z even on a negatively rotating shaft.

## Axes and checks

+Z points downstream. Positive azimuth runs from +X toward +Y. At azimuth θ, the tangential direction is (−sin θ, cos θ, 0). Ring thrust and torque describe loading on the air. With B blades and midpoint radius r, each blade therefore carries axial force −dT/B and tangential force −dQ/(B r). Torque already includes rotor direction.

At cut radius a, sum the forces from all strips outside the cut. The moment about the tangential axis (flap) is the sum of −(r−a) Fz. The moment about +Z (edge) is the sum of (r−a) Ft. For a shaft balance, translate the root moment to the shaft using the root position crossed with the force. The exporter verifies thrust and signed torque for each stage and for the assembly.

In the [800 N pair example](controls.md#simultaneous-thrust-and-torque-balance), the upper and lower blades carry −225.09 N and −174.91 N axial force per blade. Flap moments at the active roots are +162.37 and +134.54 N m. The active root is the start of aerodynamic loading. A physical grip farther inboard needs a moment translation.

## ANVIL

Use the [ANVIL transfer](anvil.md) to map a converged run onto named solid mesh surfaces.
The bridge checks each strip and the assembled load case after native readback.

## Limits

This transfer assumes straight radial reference lines, with equal loading on the blades of each stage. It omits chordwise pressure distribution, sectional pitching moment, mass and centrifugal loads, deflection, sweep, coning and unsteady fluctuations. Use a separate mapping and equilibrium check when transferring these data to a structural mesh. These files provide no stress, fatigue or allowable-load assessment.
