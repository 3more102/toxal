# Positive multipole finite-spectrum fitting

This local diagnostic complements the single-pole Lorentz fit, not the time-domain constitutive solver. The model uses the passive sign convention exp(-i omega t):

    eps(omega) = eps_inf + sum S_j omega_j^2/(omega_j^2 - omega^2 - i gamma_j omega)
                         + sum D_j/(1 - i omega/r_j).

All material parameters are positive; resonance and relaxation frequencies in each family lie in strictly ordered, nonoverlapping declared boxes. At most four total poles, at most three per family. Frequencies and weights must be finite; nonnegative frequencies are allowed for evaluation and strictly positive frequencies required for fitting. Training and held-out sets must be disjoint. Input frequency scaling uses stable long-double ratio algebra; unsupported nonrepresentable values fail rather than silently continue.

The real/imaginary weighted least-squares residual is minimized in log coordinates using projected damped Gauss-Newton, strictly decreasing accepted objective and a projected-gradient local stopping rule. Trial material parameters are returned for independent reproduction. The iteration/trial product is bounded at 100,000, so record growth is explicitly limited.

A one-sided Jacobi SVD works directly on the real weighted Jacobian, rather than eigenanalysis of squared normal equations. Relative singular-value rank threshold, training discrepancy, held-out discrepancy and optimizer termination are separate diagnostics. Qualification requires local projected stationarity, full numerical rank, training and held-out RMS thresholds. A fit on narrow or nearly coalescent bands can be numerically rank deficient even if residual is small. The rank threshold depends on the declared coordinates and sample weights: neither full rank nor low residual is proof of global identifiability, uncertainty, measured material accuracy, or continuum physics. No general multi-pole FDTD constitutive model is implemented.

The experiment directory contains deterministic synthetic spectra, independent SciPy bounded least-squares and direct-J singular-value audit, and 80-digit mpmath constitutive derivative references. All samples are mathematical fixtures, not physical material data.
