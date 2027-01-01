# Run static thermal laminate sensitivity from the CLI

The `toxal-run laminate-sensitivity PROJECT` command exposes the
[static mathematical laminate model](anisotropic_laminate_static.md) and
[analytical energy sensitivity](anisotropic_laminate_energy_sensitivity.md)
without writing C++. The model is a flat periodic cell at prescribed
mean temperature gradient, not a real component, multilayer finite device,
PCB assembly, or experimentally validated heat-transfer prediction.

## Build and run

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target toxal-run --parallel 2
./build/toxal-run laminate-sensitivity examples/laminate/two_phase.thermal-laminate
```

On Windows use the generated Runner executable, e.g. `build\Release\toxal-run.exe`
for a multi-configuration generator (or `build\toxal-run.exe` for a
single-configuration generator). The JSON stream is output to stdout;
you may redirect it to a **different** file, never the input project.
A standard `cmake --install build --prefix /chosen/prefix` also installs
the example under `share/toxal/projects`, the JSON schema under
`share/toxal/schemas`, and this guide under `share/toxal/docs`
(default data-directory layout).

## Project grammar

Save an ASCII text file (filename extension is conventional, not required):
```text
TOXAL_LAMINATE 1
units thermal_si
normal x
gradient 1 0 0
# Each phase: weight Kxx Kyy Kzz Kxy Kxz Kyz
phase 1 2 2 2 0 0 0
phase 1 8 8 8 0 0 0
```

- Header order is fixed: format/version, units, normal axis (x/y/z), gradient, then one or more phase records.
- Thermal SI only: tensor entries W/(m·K), gradient K/m. Nonnegative thickness weights are normalized relative weights; at least one positive weight is required.
- Tensor order xx yy zz xy xz yz (real symmetric, positive definite). Off-diagonal values may be negative. Gradients may have either sign or be zero.
- The exact decimal input pattern follows the C++ general decimal parser (e/E exponent accepted, no leading plus sign, no hex, NaN, Inf, locale-specific decimal separator or trailing characters; out-of-range input rejected).
- Spaces/tabs, LF/CRLF, blank lines, full-line comments beginning with # after optional whitespace and no final newline are accepted. Inline comments, extra fields, unsupported units/version, unknown or duplicate records are rejected. ASCII file contents only; Unicode filesystem paths supported by the existing Runner argument handling.
- At most 64 KiB and 256 phases. Regular-file input is required; the read is explicitly bounded even if the file grows. No claims of adversarial concurrent filesystem protection are implied.

## Structured output and failure

Success (exit 0) is exactly one complete JSON line terminated by LF, using
schema `toxal.laminate_sensitivity.v1` and status `ok`. The
[response schema](../schemas/laminate_sensitivity_v1.json) describes fields:
- Model identifier and thermal-SI units, normal and mean gradient.
- Effective tensor, quadratic energy `Gᵀ K_eff G` (W·K/m³, **not** heat generation), zero-based phase indices, original tensors and weights.
- Derivatives with respect to six independent symmetric tensor entries (K²/m²), and normalized fraction insertion / multiplicative relative-weight path derivatives (W·K/m³).
- For a zero-weight phase, tensor and relative-weight derivatives are zero; insertion is a one-sided mathematical path.

Example: the equal-weight isotropic two-phase project has effective tensor
[3.2,5,5,0,0,0]; energy 3.2 for the supplied x gradient; first phase
normal tensor derivative 1.28, first phase relative-weight derivative −0.96.
These are model values, not measurements or physical material guarantees.

Invalid parsing, inadmissible or unresolved SPD material, overflow/underflow or
numerical errors fail with exit 1 and a diagnostic on stderr; application-level
failure emits no partial successful JSON. Incorrect command argument count
exits 2 with usage. Output is staged in memory and checked finite before
writing. OS-level stdout failures may interrupt a write; the Runner returns
failure, so consumers must check process status before using any JSON.
No new file output, external network use, hidden unit conversion, or
automatic optimization is performed.

For regression: `ctest --test-dir build -R toxal_laminate_sensitivity_cli --output-on-failure`
executes the actual Runner against independent exact rational KKT solutions and
parser/resource-boundary cases. The schema and this grammar are versioned;
future incompatible format changes require a new version.
