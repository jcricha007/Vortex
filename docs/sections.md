# Section physics and reference loads

## Generate an airfoil polar

In **Fluid & section model → Generate screening polar**, choose a four-digit NACA section or a Selig DAT outline. KATANA's unposed `profiles-xy` CSV files also work. Enter the assumed zero-lift drag and quadratic drag factor, apply the grid and save its JSON to keep the source label and fingerprint. **Import polar CSV or JSON** reopens it. Applying a grid replaces the active section model.

```sh
python -m vortex.airfoil --naca 2412 --out results/2412
python -m vortex.airfoil --dat foil.dat --cd0 .011 --quadratic .02 --out results/custom
python -m vortex.airfoil --katana path/to/cad-handoff --out results/profiles
python -m vortex run examples/propeller.json --polar-grid results/2412/polar.csv --out results/foil-run
```

The generator integrates the camber slope with [thin airfoil theory](https://ocw.mit.edu/courses/16-100-aerodynamics-fall-2005/ff4a132896f0cf896b9f82929a55a40a_16100lectre16_cg.pdf). Coordinates run from the upper trailing edge through a common leading edge and back along the lower surface. Both surfaces must be single-valued in x. The KATANA handoff option checks each profile fingerprint and retains its authored blade span fraction. For a root offset or precone, remap these fractions to shaft radius before using that grid.

The estimate uses $C_l=2\pi(\alpha-\alpha_0)$ in radians, with $C_d=C_{d0}+k C_l^2$ as a separate assumption. The default coefficients reproduce the generic Vortex drag law. The common angle range extends at most 10° either side of each zero-lift angle in half-degree steps. NACA 2412 gives about −2.077° zero lift. This model omits thickness effects, stall, viscous Reynolds dependence and compressibility. For quantitative work supply section-specific measurements or a separately evaluated polar.

`polar.json` retains the section metadata. `polar.csv` and its source sidecar serve Vortex. For up to 16 sections, `katana-polar.csv` repeats identical coefficients at the Reynolds and Mach bounds so KATANA's bounded interpolator can query the constant model. Repetition adds no Reynolds or Mach information. Verify radial coverage before transfer.

## Tabulated data

Use **Fluid & section model → Import polar grid CSV** or add `--polar-grid section.csv` to a run. Vortex accepts KATANA's six-column CSV with optional confidence.

```csv
radius_fraction,reynolds,mach,alpha_deg,cl,cd
0,100000,0,-10,-0.9,0.03
0,100000,0,10,0.9,0.03
```

The two lines illustrate the format only. Use a complete Cartesian grid. Singleton span, Reynolds and Mach axes specify constant data on that axis. Interpolation is linear in log Reynolds number and in the other coordinates. Endpoint clamping sets a per-ring flag. Confidence below 0.8 raises a warning. A confidence of -1 means the source supplied none. The normalized coefficient data, source label and fingerprint travel with each saved case. Check that the section data still applies after changing rotors.

The optional [NeuralFoil](https://github.com/peterdsharpe/NeuralFoil) adapter needs a local installation and a Selig section. It writes an incompressible polar for -20° through 20° and a source sidecar with model version and geometry digest. The CLI reads the sidecar. The browser records the CSV name.

```sh
python -m tools.neuralfoil_grid foil.dat --re 50000 100000 250000 500000 --out section.csv
python -m vortex run examples/hover.json --domain 1 1.5 --cells 8 12 --out results/domains
```

The separate BEMT solver brackets the positive powered inflow branch of the thrust and angular momentum balances. It iterates the polar lookup with induced speed. Prandtl loss acts on annular momentum here and on distributed forces in the flow solver. Unbracketed or nonpropulsive sections invalidate the reference total. Each result includes radial and total BEMT loads in `bemt.json`. Generic section cases include `ccblade.csv` for an optional external check with [CCBlade.jl](https://github.com/byuflowlab/CCBlade.jl). Run `julia tools/ccblade.jl results/domains/point-001/ccblade.csv` to print CCBlade's radial loads. Compare the two methods with care around the root, tip and high induction.

For the 8° example at 12 cells/R, scaling the domain from 1 to 1.5 changed thrust from 548.43 to 543.73 N and shaft torque from 60.63 to 60.44 N·m. The annular solution gave 662.21 N and 72.49 N·m at both sizes. These differences are model sensitivities. The BEMT totals do not establish accuracy. See the [measured comparison](verification.md). NeuralFoil and Julia are optional and were unavailable for the baseline run.
