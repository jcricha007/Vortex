# Reynolds coverage and interpolation

Use **Polar coverage** after a steady run. The counts and percentages
below Re 10,000, 50,000 and 100,000 are cumulative. Thrust and torque use
absolute strip contributions so positive and negative loading cannot
cancel. A level indicates where to collect data. It does not certify an
airfoil or automatically rule one out. A single Reynolds table gives
constant coefficients along that axis even when every lookup succeeds.

## Check a KATANA blade

Begin with a [checked handoff](katana.md#check-an-entire-handoff-zip).
Use an operating point appropriate to the blade and rebuild the pose after
changing collective. Keep the supplied case separate. The following
illustration assumes a new CAD export at results/main-screen.

```sh
python -m vortex run results/main-screen/case.json --out results/main-base
python -m vortex.reynolds results/main-screen results/main-base --subdivisions 4 --alpha -10 14 --out results/main-Re
```

Supply multiple baseline run folders before the options to span several
speeds or meshes at the same pose. Each input must be a converged isolated
solution matching the STEP and pose receipts. The optional offline
NeuralFoil installation generates section data from normalized KATANA
profiles. The mean solver can subsequently load the case files without
NeuralFoil. The model represents zero Mach and uses Ncrit 9.

1. Use all baseline strip queries to plan six Reynolds levels with margin.
   The angle range must include the requested incidence envelope.
2. Preserve the original knots. Insert logarithmically spaced levels in
   each interval. Four subdivisions produce 21 levels from six. Compute
   new coefficients on each profile at the added levels.
3. Solve again with the refined grid. At each final strip, query NeuralFoil
   directly at the actual Reynolds number, at both adjacent stations and
   incidence knots. Use the same span and angle weights as the solver.
4. Compare the original and refined grids against these queries on the
   same final flow. Count low confidence when either network falls below
   0.8 at a knot before interpolation. Report missed low confidence at the
   interpolated strip separately for each grid. Flag the result for review
   when the refined table misses a direct low-confidence result.

The two sets of coefficient errors isolate Reynolds interpolation. They
cannot establish the accuracy of the underlying section model, span
interpolation or rotor loads. Comparing baseline and computed loads also
includes the model change. Keep clipped strips out of the error averages
and retain them in the counts and absolute load shares. Inspect status
before using any prediction. An unsettled result contains the last iterate.

| Output | Use |
| --- | --- |
| study.json and summary.csv | Coverage, coefficient errors, missed low confidence, load shares and solution status |
| queries.csv | Final Re and incidence, signed loads, direct values and both interpolants per strip |
| model.json | Normalized profile identities, source models, requested envelope and grid |
| case-N.json | Replay the refined run for the zero-based input index |

When direct data are available, use the [station measurement workflow](sections.md#katana-station-measurements).
Retain the individual profile hashes and measure across the local Reynolds
and incidence ranges. A computed grid must stay labeled as computed.
