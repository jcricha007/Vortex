# 3D flow inspection

![Counter-rotating hover, tip paths and a speed slice at 2.2 radii downstream](wake-3d.png)

The figure above is a rendering of `examples/coaxial.json` at the end of four turns. The white and amber blade sets rotate in opposite directions. The lines follow the [modeled tip paths](wake.md). The colored plane samples the rotationally averaged velocity field. It cannot show a blade pressure distribution or the resolved cores of those lines.

## Workbench

Start `Launch-Vortex.cmd` or `python -m vortex serve`. Choose **Counter-rotating hover**, leave **Track tip vortices** on and click **Run simulation**. After convergence, select **3D wake**.

- Drag the scene to orbit. Scroll to zoom. With keyboard focus use arrows and + or −.
- Select **X**, **Y** or **Z** and move the plane in rotor radii. Switch between speed, axial, radial, swirl or pressure. The component signs use the local cylindrical basis. The vectors use the complete Cartesian velocity.
- **Play** replays the recorded wake age, blade positions and model thrust. Scrub the time slider to examine a specific step. Pressure and the background flow remain steady.
- **2D section** shows the original meridional grid with a numerical probe. Press **Export run** and unzip the archive for offline viewing.

The browser uses a projected blade planform. The 3D slice is sampled from the meridian at cylindrical radius and shaft position using bilinear interpolation. Objects are sorted by depth for display. The plate and blade faces may intersect approximately. Use the native viewer for detailed geometric inspection.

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
