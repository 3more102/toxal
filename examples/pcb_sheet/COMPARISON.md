# Compare two PCB sheet solves

Use this report to distinguish a change in the global peak from heating or
cooling at a specific location. Python 3.9+ and the standard library generate
the HTML, CSV and VTK files. Open the HTML in a browser with JavaScript
enabled. It works offline and embeds both validated fields.

From the repository root, with the examples enabled, run

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target toxal-pcb
build/toxal-pcb examples/pcb_sheet/demo.pcb1 > build/demo.json
build/toxal-pcb examples/pcb_sheet/shifted.pcb1 > build/shifted.json
python3 examples/pcb_sheet/compare.py build/demo.json build/shifted.json \
  build/comparison.html --csv build/comparison.csv --vtk build/comparison.vtk
python3 -B examples/pcb_sheet/test_compare.py build/toxal-pcb
```

The two JSON files must have identical physical dimensions and grid sizes.
The comparison uses the same lower-left origin and x-fastest cell ordering as
the solver. Confirm that both boards share a coordinate frame and intended
boundary conditions. The result format cannot establish registration or
identify the input deck on its own. Differing ambient temperatures are shown
in the table. The report compares absolute temperatures.

- Use the peak buttons to locate each field’s maximum. Use **Largest |Δ|**
  to find the biggest absolute cell change. Ties select the first row-major cell.
- Hover, tap or use arrow keys on any map to move all three probes. Probe
  coordinates use millimetres. The CSV and VTK files use metres. Each map
  shows raw cells without spatial interpolation. Display aspect ratios
  outside 0.7 to 2.5 are clamped for readability.
- A and B share a colour scale. The difference scale is symmetric around
  zero. Positive values are warmer in B. Exact zero residuals appear below
  the log axis. The step count is the outer coupling iteration.
- Each optional export contains baseline and candidate temperatures in
  degrees Celsius and the signed difference in kelvin. Load the legacy VTK
  structured points as cell data, including for one-cell-wide grids.

The reader checks the CLI's physical ranges, grid lengths, final residual
and power balance against the emitted summary. It rejects duplicate keys,
invalid numeric values and inputs exceeding 4 MiB. A successful parse cannot
independently verify the solver equations. Embedded SHA-256 digests identify
the exact input files. Existing reports are replaced atomically per file.

## Public demonstration

[Offline HTML](../../verification/pcb_comparison/comparison.html) ·
[Browser check](../../verification/pcb_comparison/browser_smoke.py)

![Headless Chromium capture of two simulated public boards](../../verification/pcb_comparison/comparison.png)

The candidate moves the 0.12 W source from x = 15 mm to 30 mm at y = 10 mm.
The two 48 × 32 steady solves keep the same geometry, currents and cooling.
The peak rises from 105.674 °C to 106.890 °C. Meanwhile the previous hottest
cell cools by 47.316 K. Looking at that point alone would misstate the effect.
These are discretized, through-thickness isothermal sheet estimates. Local
temperatures with point loads are mesh dependent. This demo does not model
package spreading or establish hardware performance.

The committed HTML and Chromium capture use the public solver code at
`7873e39bf8dc81e38c58fd595e79c7291ac774e1` on Linux with GCC and release
optimization. The optional smoke check reproduces the headless capture
and exercises pointer, keyboard and narrow-screen behaviour. It requires
Python Playwright and Chromium. Supply `--chromium PATH` for a local binary.

```sh
python3 verification/pcb_comparison/browser_smoke.py build/comparison.html \
  --capture build/comparison.png
```
