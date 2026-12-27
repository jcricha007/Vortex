# Steady blade-resolved baseline

This experimental path targets OpenCFD OpenFOAM v2312 and a single isolated rotor in a stationary outer domain. It is distinct from the Python disk calculation. Prepare on any host, then run in an OpenFOAM shell with Python and NumPy from the repository root. Use a new folder for each run.

```sh
python3 -m vortex.foam prepare examples/hover.json --out results/hover-mrf
python3 -m vortex.foam run results/hover-mrf
python3 -m vortex.foam report results/hover-mrf
```

Use `--katana path/to/bundle` at preparation to load a version 1 CAD handoff's posed sections. Vortex checks the assembly CSV digest, units, indexing, collective, blade count, projected radius and chord direction. It converts mm to m, maps positive lift to −Z, removes the original global clocking and applies the case phase. Use the posed outer quarter-chord radius. Sweep, cone, offsets and collective are already present. Only blade rings are lofted. Hub hardware, fillets and CAD tolerances are omitted. Corresponding ring indices and caps star-shaped around their centroids are assumed. Inspect the surface before meshing. The fallback uses closed symmetric 12% sections from the projected planform.

The incompressible steady model uses an MRF cylinder, k-omega SST, wall functions and four requested prism layers. The background box spans ±3 R in-plane and −3 to +6 R axially, scaled by domain_scale. The rotating zone extends to 1.18 R and ±0.28 R. Hover admits ambient entrainment. In axial flow the upstream velocity is prescribed. A pressure outlet sets the gauge. Pressure in the native case is kinematic. The forces function uses the case density.

The runner uses surfaceCheck, blockMesh, snappyHexMesh, topoSet and checkMesh before simpleFoam. A failed mesh report or empty zone stops the run. Inspect each log, in particular layer coverage, topology and skewness. Preserve the entire folder. Only run trusted OpenFOAM cases. Re-run report to read the separate force.dat and moment.dat files under postProcessing/rotorLoads/0. The reported thrust and torque are the negatives of the Z components on the blade. Check component sums, the last 100 samples, residuals and yPlus in mrf-summary.json. Completion alone establishes neither convergence nor accuracy.

## Acceptance work

The Windows preparation test produced a closed, two-component 9,600-triangle surface for hover.json. An independent VTK STL read measured 0.00564454 m³ and zero boundary or non-manifold edges. The topology and loads workflow was informed by [the coaxial OpenFOAM example](https://github.com/ZhuangHT-1201/coaxial-rotor-cfd/tree/5120b8654188804f83bcf35154c3c8994ddf70e2). Feeding its 310 rpm checkMesh log through the parser rejected the 461,545-cell grid with two failures. Pressure plus viscous loads reproduced its stored vector sums. That case uses another axis and rotor. Its outputs are unsuitable as a validation target for hover.json.

Native execution is pending. On a host with OpenFOAM, first check the isolated case at 8, 10 and 12 background cells/R using `--resolution`. Repeat at domain_scale 1.5. Verify the rotating wall and cell zone, positive connected fluid volumes, actual layer coverage, wall-function y+ range, residual and load convergence, pressure distributions and sensitivity of CT/CQ before accepting a baseline. Compare pressure taps at the same span, pitch, Mach and reference pressure against the [NASA hover experiment](https://ntrs.nasa.gov/citations/19820004169). Never substitute the disk calculation for this step.

References include OpenCFD's [forces](https://doc.openfoam.com/2312/tools/post-processing/function-objects/forces/forces/) and [layer controls](https://doc.openfoam.com/2312/tools/pre-processing/mesh/generation/snappyhexmesh/layers/).
