# Compare steady results

Select **Results**, then **Pin active run** after a converged solve. Close the
dialog, change the model and solve again. Pin up to four runs. The first row
defines the power difference. Removing it promotes the next run. The table
does not normalize different thrusts, durations or speeds.

Switch among chord, pitch, axial velocity, swirl, thrust per unit span and
Reynolds number. Each trace uses its own radial stations. The second-stage
selector hides single-rotor traces without changing the combined totals.
The 3D workbench stays on the active solve. **Save comparison** preserves
the profiles, summaries, input digests and any structural comparisons for
later review in this same dialog. Keep the original full results for VTK.

For runs already on disk, including ANVIL comparisons, use the following.

```sh
python -m vortex.review results/steady --solid results/bands/comparison.json --out review.json
```

Load review.json under **Results**. Omit the solid option for an aerodynamic
review alone. The command rechecks the published steady files and matches
the solid report against the case, summary, rings and operating RPM. The
preload sweep changes centrifugal stiffness at fixed aerodynamic load.
The dialog shows the signed incremental axial and tangential displacement
of the tip, in millimeters. Review files are portable summaries. A matching
identifier alone cannot verify the source of an edited file.
