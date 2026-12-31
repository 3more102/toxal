# Generation 4 integrated research preview

The final integrated source records 20 separately reviewed Generation 4 tracks on top of the Generation 3 release candidate. The default branch is unchanged.

## Actual verification

- CMake/Ninja: 117 build actions in the final incremental gate.
- CTest: 165/165 passed (135.30 seconds, local).
- Full research gate: exit 0; two independent deterministic dataset replays and installed relocated SDK consumer succeeded.
- All recorded evidence SHA-256 entries were checked successfully. Compact independent-reference CSVs are included here, with newline normalization only.
- Wave 4 independent validation: 145 coupled certificate cases; 12 matrices and 72 original/recycled CG solves plus 18 training solves; 264 partitioned CSR products and 6 CG controls. The gate also runs AMG block, scalar model uncertainty and scalar cavity box reference checks.

Run from a clean checkout using the documented build and `verification/ci/research_gate.sh`. These simulations validate declared numerical models, not physical equipment, GPU performance, or fabrication. Hosted CI status is separate from the local gate. No claim of formal interval certification beyond each module's documented assumptions.

## Reference datasets

- [Coupled certificate](coupled-certificate.csv), [rational check](coupled-rational.csv)
- [Recycled CG](recycled-cg.csv), [AMG blocks](amg-block.csv), [partitioned CSR](partitioned-csr.csv)
- [Scalar model uncertainty](scalar-model-uq.csv), [scalar box study](scalar-box.csv)
