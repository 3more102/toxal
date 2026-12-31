# Versioned synthetic benchmark: 2026.12.31

The summary and independent-oracle CSVs are the actual final Generation 2
cross experiment, public commit `5a0fc07bf81ccd755e3569d13e3f9ad79a23277b`.
The three raw scientific CSVs reproduce twice on the verified host.
SHA-256 of the full raw data and reference summary is documented below.
These are numerical simulations, not measurements. The independent oracle
validates regenerated numerical values with explicit tolerances; exact
byte equality is required only for repeats on the same build/host. Timing
is deliberately not part of the scientific evidence hash.

| Full regenerated file | SHA256 |
|---|---|
| cross-cells.csv | ac40ae33cbf7853d76828d8ac96cdb8ec820b9b95295c095270ffe29495a174a |
| cross-nodes.csv | de4e2352325aba51dadf83e79890e13ae855b04ee1588f404cae704e24d10cf5 |
| cross.csv | d41f9aaed8f3d6911cd2ef134420a9e68d969d0012fdbc296aca1f3cff14f4b8 |
| oracle.csv | 37be923c2b042e836ed62aabbc7a92b674b68033658988ed793d849183647ac5 |

Use `verification/ci/research_gate.sh` with a completed Release build to
reproduce raw data and independent checks, or run the corresponding GitHub
research qualification workflow. The workflow retains raw data, test logs,
versions and file hashes in a versioned artifact. Public fixtures only.
