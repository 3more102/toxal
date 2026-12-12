# Spatial convergence of a curved adaptive nonlinear temperature field

On the unit cube, prescribe \(T=300+x^2+t^2\) through 0.125 s.
Let \(u=T-300\). Capacity is \(3+0.2u\), while the world-frame
conductivity has diagonal \((4+0.2u,3+0.1u,2+0.05u)\) and cross terms
\((0.4+0.10u,-0.3+0.04u,0.1)\) ordered xy, xz, yz. The source is
\(2t(3+0.2u)-8-1.2x^2-0.4t^2\). The x-min face prescribes temperature;
x-max uses a film coefficient of 4 and ambient \(303.1+1.1t^2\).
The y/z faces prescribe the signed normal heat flux from the tensor and
the exact gradient. The backward-Euler step-doubling controller starts
with the full horizon as its trial width and uses a 0.0001 K tolerance.

Check final volume L2 and gradient H1 errors against the analytic field.
Check every accepted macro-step independently: integrate \(H=3u+0.1u^2\)
over the actual P1 field with exact tetrahedral barycentric moments
and compare its change to the two accepted half-step budgets. Closed-form
loads check the source and net prescribed Neumann input at the respective
backward-Euler time samples. The net side flux vanishes, so that check
alone cannot verify the tensor. The frozen xy/xz control preserves the
boundary data and exposes this weakness.

| Tetrahedra | Free nodes | L2 (K) | H1 seminorm (K/m on this unit cube) | Accepted / rejected | Max enthalpy defect (J) |
|---:|---:|---:|---:|---:|---:|
| 48 | 18 | 0.04709616 | 0.27550011 | 35 / 4 | 1.06e-13 |
| 384 | 100 | 0.01237513 | 0.14213991 | 27 / 5 | 9.97e-14 |
| 3,072 | 648 | 0.00340656 | 0.07183027 | 21 / 7 | 4.13e-14 |
| 3,072, frozen cross terms | 648 | 0.00426091 | 0.07382569 | 20 / 8 | 9.52e-14 |

Linux Release, GCC 14.2 on AMD EPYC 9V45. The observed adjacent L2
orders are 1.93 and 1.86, and H1 orders 0.95 and 0.98, at one fixed
controller tolerance. The frozen material increases fine-grid L2 error
by 25% and exceeds the 0.004 K gate even though its budget still closes.
A separate all-frozen build exited 1 at this gate. The maximum exact
prescribed-load gap was 2.09e-17 J. Three process repeats reproduced the
same CSV (SHA-256
`a01880034c09c13ff4b4f677e5eb916a776a71ff11a0a85151c9e35567f7760b`);
elapsed time was 3.80–3.98 s and sampled child-process peak RSS was at
most 9,344 KiB across repeats. These are short verification-run costs,
not performance gains or endurance. The study combines spatial and
adaptive temporal errors; these are not pure spatial error limits at
arbitrarily fine resolution.

```sh
cmake --build build --config Release --target toxal_nonlinear_tensor_shape_3d
ctest --test-dir build -C Release -R '^toxal_nonlinear_tensor_shape(_adaptive)?_3d$' -V
```
