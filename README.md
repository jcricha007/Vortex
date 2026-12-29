# Vortex

**Rotor CFD for hover and axial flight** · 0.5 engineering preview

Vortex solves the axisymmetric incompressible flow around one rotor or a coaxial pair.
Blade elements apply thrust and torque to the grid, and the local flow feeds
back into each section's angle of attack. Use it to compare operating points,
inspect the mean wake, and identify cases worth a blade-resolved run.

Enable **Track tip vortices** to compute a time history of each blade's loads
and inspect the modeled trajectories. Try **Counter-rotating hover** for
an interacting pair. See [wake dynamics and refinement results](docs/wake.md).

![Computed hover wake, radial thrust distribution and NASA comparison](docs/hover.png)

At 1,250 rpm and 8° collective the reference case predicts a thrust coefficient
of **0.004895**, 6.65% above the measured 0.00459. At 5° the bias grows to
15.78%. [Review the comparison and assumptions](docs/verification.md) before
using the numbers. The example uses a generic section polar.

## Run locally

Use Python 3.10 or newer with NumPy. From a checkout on Windows, run these
commands in PowerShell. The launcher prefers the local virtual environment.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\Launch-Vortex.cmd
```

On any supported platform with NumPy installed, run `python -m vortex serve`
from the repository root. The server binds to 127.0.0.1 and opens a local
browser tab. Use `--no-browser` to print the address without opening it.
Stop the server with Ctrl+C. No remote services, CAD license, WSL or OpenFOAM
installation are needed.

1. The first run solves the two-blade reference rotor. Choose **Three-blade axial**
   to load a smaller illustrative propeller. Edit RPM, pitch, inflow or blade stations.
2. **Import geometry** accepts KATANA station CSVs and pyHyp rotor-generator
   planforms. Check the cutout and section polar. See [input conventions](docs/model.md).
3. Choose **Run simulation**. Watch both load and field changes. Probe the wake
   or switch to gauge pressure, radial flow or swirl. The white segments mark
   the active disk. Flow is positive to the right.
4. **Save case** writes reusable JSON. **Export run** downloads a ZIP with
   the case, run summary, station loads, history and a ParaView field.
   Changing an input clears the previous solution. A step-limited run is marked
   unconverged in the view and export.

## Run studies from a terminal

Use an unused output directory for each command. Multiple values generate the
Cartesian product of RPM, collective and mesh resolution.

```sh
python -m vortex run examples/propeller.json --out results/axial
python -m vortex run examples/hover.json --collective 5 8 12 --out results/pitch
python -m vortex run examples/hover.json --cells 8 12 16 24 --out results/mesh
python -m vortex run examples/propeller.json --rpm 3800 4800 5800 --inflow 4 --out results/rpm
python -m tools.hover_check
python -m unittest discover -v
```

Each sweep produces `sweep.csv` and one directory per point. Exit code 0 means
every point met the numerical stopping criteria, 2 means a step limit was
reached or the command line was malformed, and 1 indicates a case or file
error. Review warnings even for converged cases.

| File | Use |
| --- | --- |
| `case.json` | Reopen the exact normalized inputs |
| `summary.json` | Thrust, torque, shaft power, rotor coefficients, diagnostics, warnings and model version |
| `rings.csv` | Integrate or compare loads, flow angles, local Mach and Reynolds numbers |
| `history.csv` | Inspect the approach to steady flow |
| `field.vtk` | Open the positive-radius meridional plane in ParaView. The axes are axial distance and radius in metres. |

## Scope

The flow field is a rotational average. It cannot resolve blade surface pressure,
individual tip vortices, azimuthal phase, coaxial interference, a fuselage,
ground effect, cyclic pitch, or descent. Power and torque have no experimental
validation here. The code uses a first-order scheme, prescribed effective
viscosity and a simplified tip correction. Treat the results as preliminary.

- [Model, units, import formats and numerical limits](docs/model.md)
- [Section polar grids, NeuralFoil and CCBlade comparisons](docs/sections.md)
- [Coaxial cases and signed stage balances](docs/coaxial.md)
- [Checks against NASA data and mesh sensitivity](docs/verification.md)
- [Development plan and relevant open-source projects](docs/roadmap.md)

See the [OpenFOAM workflow](docs/mrf.md) for KATANA blade surfaces, steady MRF preparation, mesh checks and pressure/shear reports.
