# Isolated hover maps

Choose **Results → Isolated hover map → Load map.json**. Each column
is a shaft speed and each row a collective angle. Select thrust, shaft
power, signed torque, thrust per kW or the lowest or highest local Re.
Each map scales its own color range. Use the numbers to compare maps.
Choose a cell to see the point folder, pose identity and any reason for
withholding the comparison. A review cell remains available for diagnosis.

The [study archive](../validation/README.md) contains numerical maps.
Complete local study folders also include case.json, blade loads,
convergence histories, field.vtk and direct profile checks per point.
Reopen a point's case in Vortex and run the solver to inspect its field.
The saved section grid is self-contained. The original map retains the
direct section check, which requires the source geometry and NeuralFoil
to repeat. Preserve the map status when reviewing an individual run.

Keep point folders under their original map when preparing ANVIL loads.
The single-blade and whole-rotor paths both check the enclosing map
when present. They compare direction, pose, geometry controls, solved
loads and step count before mapping. New point records contain the
SHA-256 digest of queries.csv. For earlier maps Vortex still compares
the strip locations, loads, lift, drag and interpolated confidence to
the saved rings. It cannot independently recover a missing digest.
Use the original archive manifest when transporting those files.

## Rebuild a map

Start from the [verified handoff](katana.md#check-an-entire-handoff-zip).
Generate a separate KATANA CAD export for every pitch. Speeds at a fixed
pitch reuse the same pose. Use NeuralFoil 0.4.9 for these offline runs.

```sh
python -m vortex.katana imported/DF-01-Straight/source.katana --katana-root ../Katana --collective 4 --cad --out straight-4
python -m vortex.katana imported/DF-01-Straight/source.katana --katana-root ../Katana --collective 6 --cad --out straight-6
python -m vortex.katana imported/DF-01-Straight/source.katana --katana-root ../Katana --collective 8 --cad --out straight-8
python -m vortex.hover_map straight-4 straight-6 straight-8 --rpm 400 500 600 --re 3000 400000 --jobs 3 --out straight
```

The map requires matching unposed geometry, projected stations, section
digests, blade count, rotation and fluid properties. Duplicate speeds,
reused poses, repeated pitch or nonzero axial flow stop the study before
the first solve. Vortex numbers folders in ascending pitch order, then
ascending rpm. The map is written after all solves finish. A failed
batch can leave diagnostic point folders. Use a fresh output path.

| DF-01 cases | Speeds, rpm | Collective | Computed Re grid |
| --- | --- | --- | --- |
| Straight and swept mains | 400, 500, 600 | +4°, +6°, +8° | 3,000–400,000 |
| Two- and three-blade tails | 2,400, 3,000, 3,600 | +6°, +9°, +12° | 2,500–90,000 |

All four example maps use zero axial speed, +1 rotation, density
1.225 kg/m³, 24 cells per radius and four subdivisions of the blade
intervals beyond 90% span. Each solution begins from uniform flow.
The computed table uses medium checked against small, Ncrit 9 and
Mach zero. A direct evaluation at every final strip can disqualify
a point even when the interpolated table passes. See the
[low-Re comparison](reynolds.md#low-reynolds-model-comparison).

The original screening matrix retained all 18 main points and 14 of
18 tail points. Both tails at +12° and 2,400 or 3,000 rpm had low
confidence near the tip. Do not interpolate across withheld points.
The operating settings are illustrative. Compare power at matched
thrust and check the actual mechanical limits independently.

## Compare resolutions

Keep the first map complete. Repeat it at the desired resolutions using
the same exports, fluid, controls and polar grid. For example, repeat
the straight main command with `--tip-subdivisions 8 --out straight-tip`,
then with `--cells 38 --tip-subdivisions 8 --out straight-fine`.

```sh
python -m vortex.map_review straight/map.json straight-tip/map.json straight-fine/map.json --out straight-review
```

You can split a supplemental resolution by collective. Supply every
speed in each slice. Each point must occur once per resolution, with the
same CAD pose and section table across resolutions. Rebuild any older
map missing the fluid and domain settings before comparing it.

Open the combined map in Results. A point remains on review if any
run fails a check. Values, point folders and case hashes refer to the
first map. Select an eligible point to read the range of thrust and
power across the runs as a percentage of the first value. This checks
sensitivity. It does not establish grid independence. Adding 24 and
38 cells/R with eight subdivisions to the DF-01 example placed all
six +12° tail points on review.

If a supplemental point hits its step limit, rerun exactly that pose
and speed with the same resolution and `--max-steps 20000`. The
default limit is 15,000. Pass the original maps to `vortex.map_review`
and append `--retry longer/map.json` for each repeat. Keep both run
folders. Only longer repeats of unsettled supplemental points can
replace the initial run in a comparison. The result retains both case
hashes and step counts. A repeat cannot override a confidence review.

## Check the cause of a hold

Review the local axial minimum, its radius, the counts of reversed
and clipped strips, and the incidence limits in the numerical map.
Small affected thrust does not override the reverse-flow check.
For both DF-01 mains at +8° and 400 or 500 rpm, the first active strip
on the 38 cells/R grid had negative axial velocity at 0.0513 R.
Repeat those controls at 40 and 48 cells/R. The 5% active cutout lands
on a cell face at 40 cells/R and cuts through a cell at 48 cells/R.

If the lookup misses a final angle, regenerate the complete table at
each resolution for the affected point. The `--alpha` option extends
the default −6° to +16° bounds in whole degrees and preserves the
half-degree spacing. It requests each added value from the model.
For example, repeat the three-blade tail case at 2,400 rpm and +6°.

```sh
python -m vortex.hover_map tail3-6 --rpm 2400 --re 2500 90000 --alpha -8 16 --max-steps 20000 --out wide-base
python -m vortex.hover_map tail3-6 --rpm 2400 --re 2500 90000 --alpha -8 16 --max-steps 20000 --tip-subdivisions 8 --out wide-tip
python -m vortex.hover_map tail3-6 --rpm 2400 --re 2500 90000 --alpha -8 16 --max-steps 20000 --tip-subdivisions 8 --cells 38 --out wide-fine
python -m vortex.map_review wide-base/map.json wide-tip/map.json wide-fine/map.json --out wide-review
```

Keep this as a separate study. The original 38 cells/R solution settled
after 16,829 steps with an incidence near −6.54° at 0.1013 R. The
original table clipped that strip. A different table changes the polar
hash and cannot be passed as a longer solve of the same case.

## Request tip measurements

Supply the matching KATANA export and solved point folders from one
collective. Include all resolutions that contributed to the decision.

```sh
python -m vortex.tip_request tail-12 tail/point-006 tail/point-007 tail/point-008 --out tip-test
```

The request includes the two stations bracketing each flagged radius
or one station for an exact match. It records unrounded queries in
`flags.csv`, rounds the Reynolds bounds outward to 5,000 and pads the
half-degree incidence grid by 0.5° at both ends. Coordinates, blank
coefficients and a balance template accompany the request. Use the
[balance reduction procedure](sections.md#low-reynolds-reference-and-balance-data)
with the completed measurements and their source. A focused request
alone cannot replace full-span polars or release a withheld point.
