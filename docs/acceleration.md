# Local solver acceleration

Vortex keeps the NumPy solver available on every installation. At 256
axial cells and above, a local SciPy installation enables the orthonormal
type-IV cosine transform for pressure projection. The basis, eigenvalues
and boundary conditions match the dense projection. SciPy runs one
transform worker. On small grids the solver uses the original matrices.

For longer studies, the optional C++ flux library computes axial, radial
and angular momentum transport on the same staggered grid. It uses the
same donor-cell rule, diffusion, boundary fluxes and centrifugal source.
The remaining solver, blade model and stopping tests are shared.

## Build and check on Windows

Run from a Vortex checkout with CMake and a C++ compiler installed. Use
a local build directory outside the source tree. The commands below assume
a Visual Studio multi-configuration build.

```powershell
cmake -S native -B ../vortex-build -A x64
cmake --build ../vortex-build --config Release
$env:VORTEX_TRANSPORT_LIBRARY = (Resolve-Path ../vortex-build/Release/vortex_transport.dll).Path
$env:OPENBLAS_NUM_THREADS = '1'
python -m unittest tests.test_native_flux tests.test_physics.GridTests
python -m tools.grid_timing --cells 40 --out ../grid-timing.json
```

On Linux or macOS, configure with `-DCMAKE_BUILD_TYPE=Release` in place
of `-A x64`. Use the absolute path to the resulting shared library for
VORTEX_TRANSPORT_LIBRARY. Only select a trusted local build for the
current process. Neither a case file nor the web API selects executable
code. An unavailable explicit library raises an error. Unset the variable
to return to NumPy transport.

## What the timing measures

The command runs two instances of the same coaxial case. One uses NumPy
with the dense projection. The other uses the selected backends. It
alternates block order and reports wall time, process CPU time, median
wall ratio and maximum field differences. Timing excludes import, setup,
convergence checks and file export. Check both backend flags. Repeat
on an idle machine with the intended grid before planning a large sweep.

The consistency tests compare all flux arrays on randomized fields,
including reverse outlet and side inflow. They also compare the pressure
projection, mass balance, and a short coupled two-stage trajectory. These
checks cover numerical equivalence. They do not establish physical accuracy.
