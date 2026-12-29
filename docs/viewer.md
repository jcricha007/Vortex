# 3D flow inspection

![Counter-rotating hover, tip paths and a speed slice at 2.2 radii downstream](wake-3d.png)

The figure above is a rendering of `examples/coaxial.json` at the end of four turns. The white and amber blade sets rotate in opposite directions. The lines follow the [modeled tip paths](wake.md). The colored plane samples the rotationally averaged velocity field. It cannot show a blade pressure distribution or the resolved cores of those lines.

## Workbench

Start `Launch-Vortex.cmd` or `python -m vortex serve`. Choose **Counter-rotating hover**, leave **Track tip vortices** on and click **Run simulation**. After convergence, select **3D wake**.

- Drag to orbit, Shift-drag to pan and scroll to zoom. With keyboard focus use arrows and + or −. Use the top, side and isometric controls for repeatable views. **Fit** clears the pan and zoom. **Save PNG** captures the current canvas.
- Choose **Check blades** before a solve to open the sampled blade surfaces. Switch to wireframe to inspect the station layout. The browser uses a reduced set of section points. Open the exported geometry folder in VTK to inspect the actual STL triangles.
- Move the pointer over a slice to read the selected quantity and the XYZ position in rotor radii. The probe reads the slice even if a filament is drawn over it. Rotate edge-on slices toward the camera to enable probing.
- Select **X**, **Y** or **Z** and move the plane in rotor radii. Switch between speed, axial, radial, swirl or pressure. The component signs use the local cylindrical basis. The vectors use the complete Cartesian velocity.
- **Play** replays the recorded wake age, blade positions and model thrust. Scrub the time slider to examine a specific step. Pressure and the background flow remain steady.
- **2D section** shows the original meridional grid with a numerical probe. Press **Export run** and unzip the archive for offline viewing.

The animated browser view uses a projected blade planform. The 3D slice is sampled from the meridian at cylindrical radius and shaft position using bilinear interpolation. Objects are sorted by depth for display. The plate and blade faces may intersect approximately. Use the native viewer for detailed geometric inspection.

## Blade deflection

In the [ANVIL solid comparison](beam.md) environment with VTK installed, use
the original aerodynamic transfer and a fresh output directory.

```sh
python -m vortex.solid results/heli-run results/heli results/heli-transfer --density 1600 --speeds 0 1500 3000 --vtk --out results/response3d
python -m vortex.view results/response3d/response-03.vtu --deform 10 --field axial_mm
```

Files follow the distinct preload speeds in ascending order. Each uses the same aerodynamic
forces. Only the centrifugal preload changes. The wireframe shows the original
mesh. The colored surface shows the incremental aerodynamic displacement from
the prestressed solve. Shape magnification affects the display only. The color
scale always reports the actual computed displacement in millimeters. Its range
includes all nodes, while the tip value in tips.csv averages the tip face by area.

Press **1** for true scale, **2** for 5×, **3** for 10× or **4** for 20×.
Press **F** to cycle through magnitude, axial (−Z), tangential (−X) and radial
(+Y) displacement in the KATANA frame. **B** toggles the reference wireframe,
**M** toggles surface edges and **R** resets the camera. Add
`--snapshot results/response3d/axial.png` to save a new PNG.

Each VTU retains the quadratic tetrahedra, the two rotor speeds and separate
`aero_increment_m` and `centrifugal_preload_m` vectors in meters. The viewer
applies only the first vector. Omit `--deform` to inspect a scalar slice instead.
Each row in comparison.json records its volume filename and SHA-256 digest.

## Native VTK viewer

Install the optional dependency into the interpreter running Vortex. The browser does not need it.

```sh
python -m pip install "vtk>=9.3,<10"
python -m vortex.wake examples/coaxial.json --out results/contra
python -m vortex.view results/contra
python -m vortex.view results/contra --field pressure_Pa --axis x --position 0 --streams
python -m vortex.view results/contra --snapshot results/contra-speed.png
```

On Windows, drag a saved run directory or field file onto `View-Vortex.cmd`. It uses the project virtual environment when available. Set VORTEX_VIEWER_PYTHON to the full path of a Python executable with NumPy and VTK to use an existing scientific environment.

| Input | Behavior |
| --- | --- |
| Unpacked geometry directory | Check each STL digest and display its full surface. Use 1 or 2 to toggle stages, M for wireframe, X/Y/Z for shaft-frame views and R to reset. The rings mark each stage's maximum cylindrical extent. |
| Vortex output directory or field.vtk | Revolve the meridian about +Z. Display analytic blade surfaces from case.json and the final tip filaments from wake.json when present. |
| Solved OpenFOAM case with rotor.foam, or a .foam file | Read the latest positive time of a serial or reconstructed mesh. Vortex-prepared cases include the actual meshing STL. Kinematic p becomes Pa using the case density. |
| 3D .vtk, .vtu, .vts, .vti, .vtr | Keep the original volume and interpolate cell arrays to points. Recognized velocity vectors include U, Velocity, velocity and velocity_m_s, assumed in m/s. Other scalar arrays retain their file names. Check units for external data. |

For the revolved field the velocity is (radial cos θ − swirl sin θ, radial sin θ + swirl cos θ, axial). A small inner ring at 0.001 times the first sample radius uses zero radial velocity and swirl to avoid collapsed cells. The visualization grid uses 24 to 96 azimuthal intervals according to data size. It adds no new flow resolution. The camera initially frames the rotor. Use **A** for the full domain. A raw volume is displayed at its original resolution.

| Control | Action |
| --- | --- |
| Left drag, middle drag, wheel | Orbit, pan, zoom |
| X, Y, Z and arrow keys | Choose the slice normal and move the plane by 0.05 R. For generic volumes, the length scale is half the longest dimension. |
| F, P | Cycle scalar fields, hide or show the slice |
| V, S | Toggle velocity arrows or steady streamlines |
| I | Toggle an isosurface at 62% of the scalar range |
| B, M, W | Toggle blades, blade wireframe or filament paths |
| A, R | Switch focus and full domain, reset camera |
| Q or Escape | Close |

Native rendering was exercised with VTK 9.7.2 on Windows. Tests cover rotating vector components, a nonsymmetric XML volume, a one-cell OpenFOAM fixture, and rejection of a case without a mesh. The OpenFOAM fixture tests file interchange only. Keep solver and mesh acceptance separate from visualization. Check summary.json and the native solver logs before interpreting a view.

## Inspect combined blade loads

Generate [combined fields](anvil.md#check-the-clamped-response-and-inspect-loads)
and open the volume for one blade at a time.

```sh
python -m vortex.view inspection/blade-1.vtu --deform 1 --field linear_magnitude_mm
python -m vortex.view inspection/blade-2.vtu --deform 0 --field reaction_magnitude_N
```

Use **F** to switch between linear displacement in mm, applied force
per node in N and clamp reaction per node in N. **B** toggles the
undeformed mesh, **M** shows edges and **R** fits the current shape.
Only the geometry is magnified. The combined field includes inertial loads.
The warning for large motion stays visible while changing quantities.
The nodal force colors depend on mesh density. Use the section and root
reports to compare blades. The forces and reaction vectors in the VTU
use KATANA axes and SI units.

## Export a line profile

Use XYZ endpoints in metres in the saved field frame. For example, to cut across the wake at Z = 1 m, run

```sh
python -m vortex.profile results/contra --start -1.3 0 1 --end 1.3 0 1 --samples 101 --out results/profile.csv
```

VTK interpolates the saved volume at equally spaced points. The CSV includes distance, coordinates, validity, scalar arrays and Cartesian velocities when present. Samples outside the volume are marked invalid with empty fields. An entirely missed line or existing output file raises an error. For revolved data the inner limit ring supplies on-axis values. External field names and units remain as described above.
