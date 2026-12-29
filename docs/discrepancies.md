# Diagnose the rotor model before changing it

Use a station-grid hover case exported by `vortex.sectionmodel`. The reference supplied to
the second command is the ROBIN control and load table.

```sh
python -m vortex.discrepancy results/sections/case.json --levels 12 16 20 24 --out results/tip
python -m vortex.discrepancy examples/robin.json --robin examples/robin.csv --out results/datum
```

Each comparison writes rows.csv and report.json. The tip check also writes strips.csv.
Every pair uses the same case and grid. The generic control replaces only the
section model. Still lift uses the nominal pitch at local rotational speed with
no induced velocity. Inspect its polar limit and confidence before interpreting it.

In the 3,000 rpm KATANA FPV run the station model already gave negative lift
on the outer strip in still air at all four resolutions. A negative load and a
reversed strip occurred together near the tip on each grid. The generic control
had neither. At 12 cells/R the station model reached steady conditions with
minimum axial speed −0.266 m/s. At 16, 20 and 24 cells/R the 6,500-step limit
was reached. This identifies sensitivity to the section data. It does not
establish that a physical rotor experiences reversal. Retain the rejection
and verify the near-tip profile, local incidence and low-Re lift experimentally.

The ROBIN diagnostic shifts the pitch reference while holding the measured
commands, twist slope, 50.8 mm hinge and illustrative mass moments fixed.
It uses four harmonics and the [ROBIN test table](https://ntrs.nasa.gov/citations/20000057579).
The report preserves all exclusions. Only seven points were usable under
all three hypotheses. The common mean signed CT/σ errors at 75%, 50% and
24% radius were +0.04164, +0.01955 and −0.00252 respectively. The last
hypothesis lowers all local pitches by 4.08 degrees. The comparison cannot
establish the original instrument datum. Leave the input at its documented
reference until confirmed independently.
