# OpenCFD v2612 for VALINOR

RIPTIDE, WHISPER and VORTEX use profile `opencfd-v2612/1`. The default Linux root is `/opt/OpenFOAM/OpenFOAM-v2612` and the default WSL registration is `Ubuntu` (Ubuntu 24.04). Keep older installations and evidence separate. A result from v1912 or v2606 remains a result from that version.

## Prepare one installation

Use the [OpenCFD v2612 release](https://www.openfoam.com/news/main-news/openfoam-v2612) and obtain the original source tarball from the [release history](https://www.openfoam.com/download/release-history). Ubuntu packages were announced for January 2027. The source route uses system MPI and the distribution build dependencies. On a clean Ubuntu 24.04 workstation, provision a writable `/opt/OpenFOAM` directory for the build account. Leave an existing installation unchanged.

```bash
sudo apt-get update
sudo apt-get install build-essential flex bison cmake zlib1g-dev libboost-system-dev libboost-thread-dev libopenmpi-dev openmpi-bin libreadline-dev libncurses-dev libxt-dev libscotch-dev libptscotch-dev libfftw3-dev libcgal-dev python3 python3-venv python3-numpy
bash tools/build-openfoam-v2612.sh "$HOME/Downloads/OpenFOAM-v2612.tgz"
python3 vortex/foam_runtime.py
```

Build once, then run the probe from each checkout. Save the returned JSON with the study. The published MD5 is an artifact identifier. Obtain the archive through a trusted channel. The installer records SHA-256 locally. If using another distribution, configure WSL accordingly and keep the same OpenCFD release and root.

## Acceptance

The environment, library, command paths, banners and hashes are checked before solver work. A successful probe is an installation check. Repeat the native benchmark and preserve the mesh, settings, convergence and engineering comparisons under a new run ID before promoting a result.

In Linux, use `python3 -m vortex.foam prepare examples/hover.json --out /tmp/hover2612`, then `python3 -m vortex.foam run /tmp/hover2612` in a new directory. Inspect `runtime.json` and the mesh and force reports. VORTEX keeps the existing mesh rejection checks.

## Stock hover grid

At resolution 8, the unmodified analytic `examples/hover.json` uses the fitted
60,152-cell grid from [Campaign 08](https://github.com/jcricha007/Vortex-Validation/tree/main/campaign08)
(`grad32`). The grid has 32 chord panels between 50% and 83⅓% radius.
The STL is checked as an independent reference skin. The fitted mesh is a
piecewise-linear approximation of that analytic blade. Its volume is 2.24%
below the analytic value. The digest-checked package contains only the case
identity and five mesh lists. The runner constructs the rotating zone,
requires full topology and geometry checks, and solves from zero time.

This path uses the benchmark's planar rotating slab, stationary sides,
open total-pressure outlet, 7 m/s axial initial guess, upwind momentum and
damped SIMPLE controls. It retains the original residual targets and allows
2,400 steps. Use this case to check installation and repeatability. Pressure
and grid sensitivity still limit the model's accuracy.

Other inputs, other resolutions and KATANA keep the original mesher.
Use `--mesh snappy` at preparation to test that path on the same rotor.
The original snappy grid failed the full quality checks. A rejected grid
must stop before the solver. Use a fresh directory for each test.

To reproduce the package from the retained study run
`python3 tools/package_hover_mesh.py Vortex-08-cases.zip /tmp/hover_mesh.zip`.
Compare the uncompressed members with `vortex/hover_mesh.zip` when compression
libraries differ.
