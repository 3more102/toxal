# PCB_SHEET_1 exchange format

Use this version for steady screening of a rectangular board with
prescribed trace currents and lumped heat loads. It assumes a common
temperature through the thickness. A trace contributes thermal conduction
even at zero current. Foil declarations alone add no copper. Trace overlaps
add contributions independently. No connectivity, current redistribution,
solid planes, vias or mechanical deformation are inferred.

## Run the two-cell reference

From a Release build at the repository root, run

```sh
build/toxal-pcb examples/pcb_sheet/reference.pcb1
build/toxal-pcb examples/pcb_sheet/reference.pcb1 --affine
python3 examples/pcb_sheet/test.py build/toxal-pcb
```

The default uses cached fixed-point iterations. `--rebuild` recomputes
the preconditioner on each step. `--affine` solves the temperature
feedback in one shifted system after checking stability. Select at most
one flag. See the [paired mode comparison](../../verification/sheet_feedback/README.md)
for assumptions, failure modes and convergence tests.

## Input

ASCII, whitespace-separated, case-sensitive, up to 128 bytes per token.
Newlines are conventional. Tabs, spaces and CRLF are accepted. Do not
include comments, headers other than the version token, or trailing data.
Use decimal numbers with optional sign, decimal point and optional
base-10 exponent (`e` or `E`). Conversion to finite binary64 must succeed.
Counts and zero-based layer indices must be integral even before rounding.
For example, `10.0e-1` is a valid spelling of one. Use integers for new
exporters. Keep at least one whitespace character between adjacent tokens.

Emit the following records in order, repeating each group exactly as many
times as its preceding count. Omit the record when its count is zero.

```text
PCB_SHEET_1 width height nx ny ambient cooling
CORE thickness conductivity
foil_count
FOIL thickness conductivity resistivity20 alpha
trace_count
TRACE foil_index x0 y0 x1 y1 width current
power_count
POWER x y watts
END
```

| Field | Unit | Inclusive range or rule |
|---|---|---|
| Board width and height | m | 0.0001 to 2 |
| nx, ny | cells | 1 to 256 each |
| Ambient | °C | 0 to 150 |
| Cooling | W/(m² K) | 0.01 to 100000, effective total per board area |
| Core thickness | m | 1e-6 to 0.05 |
| Core conductivity | W/(m K) | 0.01 to 1000 |
| Foil count | layers | 1 to 32 |
| Foil thickness | m | 1e-7 to 0.001 |
| Foil conductivity | W/(m K) | 0.1 to 1000 |
| Resistivity at 20 °C | Ω m | 1e-9 to 1e-4 |
| Resistivity coefficient α | 1/K | 0 to 0.01 |
| Trace and power counts | records | 0 to 50000 each |
| Foil index | layer | 0 through foil_count minus one |
| x and y, including endpoints | m | 0 through the respective board extent |
| Trace width | m | 1e-7 to 0.1 |
| Current magnitude | A | 0 to 1000 |
| Component power | W | 0 to 10000 per record |

A trace must have distinct endpoints. Traces use centerlines and are
split at grid crossings. The CLI accepts at most 2,000,000 energized
intervals in total. Each power record deposits its full load in one
cell. The origin is the corner at x = y = 0. Divide each coordinate by
its grid pitch, truncate towards zero and clamp at the last cell.
Use cell centres for deterministic point loading near grid boundaries.

## Output

An accepted solve emits a JSON object on stdout and returns zero.
Input and solver failures return nonzero with a diagnostic on stderr.
Check the exit status before reading the result. Treat partial writes
as failures. The caller should retain its input deck with the result.

| JSON keys | Meaning |
|---|---|
| nx, ny, width_m, height_m, ambient_C | Grid and board metadata |
| temperature_C | Cell temperatures, x fastest, index = j × nx + i, from the origin |
| component_W, joule_W | Prescribed component heat and temperature-dependent trace losses |
| balance_W | Heat lost to ambient minus total input |
| cg_iterations | Total inner CG iterations |
| coupled_residual_W | Physical residual 2-norm per completed outer step, one entry for affine |

Temperature above 300 °C, a failed CG solve or failure to meet the
physical residual and balance tests prevents acceptance. Numerical
acceptance does not establish hardware operating limits.

## Analytical check

In [reference.pcb1](reference.pcb1) each square cell has a 20 mm trace
section carrying 2 A. Only the left cell has the 0.025 W component load.
Let q be each trace section's loss at 20 °C and g the intercell conductance.

```text
q = 2² × 1.7e-8 × 0.02 / (35e-6 × 0.0005)
g = 0.0016 × 0.4 + 400 × 35e-6 × 0.0005 / 0.02
s = 20 × 0.02² − 0.0039 q
sum of rises = (0.025 + 2 q (1 + 0.0039 × 5)) / s
left rise − right rise = 0.025 / (s + 2 g)
```

The left and right temperatures are about **38.20945992 °C** and
**35.62599176 °C**, with **0.16568361347 W** total trace heating.
The test suite verifies the sum, difference and heating in all three modes.
