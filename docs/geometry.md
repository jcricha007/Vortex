# Blade inspection and export

![Full-resolution coaxial blade surfaces and axial envelope gap](blade-inspection.png)

**Check blades** opens a sampled surface preview with solid and wireframe modes. Open the unpacked folder via `python -m vortex.view results/geometry` to inspect the full STL geometry and toggle the two stages.

Choose **Check blades** with the current inputs. The workbench constructs a symmetric 12% section around the quarter chord. It applies station twist, collective, blade hand, clocking and axial spacing. **Export STL** saves a ZIP containing the assembly, each stage in the same coordinates, normalized case JSON, projected stations and a geometry report. Changing the case invalidates the inspection.

The equivalent command from the project root is

```sh
python -m vortex.geometry examples/coaxial.json --out results/geometry
```

Add `--katana path/to/primary` and optionally `--katana2 path/to/secondary` to loft the actual posed section rings from KATANA v1 handoffs. Match radius, handedness, blade count and collective. Each handoff is checked separately. Vortex uses the clocking from the case and converts millimetres to metres. A stations CSV alone only defines the projected planform. The case station report and projected solidity always refer to the disk model, even when the skin comes from a posed assembly.

The report uses binary STL precision. It checks for coincident vertices, missing or incorrectly paired edges, collapsed triangles and nonpositive signed volume. It records area, bounds, blade volumes, smallest edge, largest ratio of triangle length to altitude, zone clearance and file hashes. A ratio above 1,000 flags needle-like triangles for review. This is a screening threshold. Projected solidity is the active planform area of all blades on a stage divided by the full disk area.

The axial gap is the minimum Z of the downstream blade set minus the maximum Z of the upstream set. A positive gap separates their axial envelopes at all clockings for rigid rotors. A nonpositive value needs an interference check. The report cannot rule out self-intersection, adjacent-blade contact, deformation or clashes with hardware. Continue with surfaceCheck, checkMesh and wall resolution checks for a native solve. The MRF case remains limited to one rotor.

Pairing analytic upper and lower end-cap samples reduced the hover surface's worst triangle ratio from 3,216 to 193 at the same volume. VTK measured 0.00564454 m³ on the new 9,592-triangle skin. The hover, propeller and coaxial STL files each had zero open or non-manifold edges in an independent VTK read. The two-stage example has 19,184 triangles and 367.30 mm between axial envelopes.
