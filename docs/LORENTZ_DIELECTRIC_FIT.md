# Experimental bounded passive single-Lorentz constitutive fitting

The frequency-domain evaluation uses the same LorentzDielectric1D parameter
type as the native periodic Lorentz FDTD solver. With exp(-i omega t),

    epsilon(omega) = epsilon_infinity + S omega0^2 /
                       (omega0^2 - omega^2 - i gamma omega)

where epsilon_infinity > 0, strength S >= 0, resonance omega0 > 0 for
nonzero strength, damping gamma >= 0, and omega >= 0. At a lossless exact
resonance the nonzero oscillator response is singular and explicitly rejected.
Zero strength is nondispersive, including at resonance. Frequency ratios are
scaled before evaluating the squared terms, so ordinary SI powers need not
overflow even when raw frequency squares would.

The evaluator returns analytic derivatives with respect to the logarithm of
each parameter. Fit input is strictly passive finite complex permittivity;
all four bounded fit parameters are positive to define log coordinates.
The weighted objective is half the mean squared complex residual normalized
by total weight. Samples use positive rad/s and positive weight. Frequency
parameters are normalized to the maximum sample frequency before taking logs.

The fitting loop is a bounded damped Gauss-Newton method, with locally
active coordinates held if their objective gradient points outside the box,
projected trials and strictly decreasing accepted objectives. It reports
initial and final objective, projected-gradient norm, reason for stopping,
actual trial/evaluation counts and parameter history. Line-search or
iteration exhaustion is not stationary. The local normal-matrix numerical
rank (relative eigenvalue threshold) is a conditioning/identifiability
diagnostic, not a probabilistic uncertainty interval. Narrow low-frequency
bands may fit extremely well yet fail to determine all pole parameters;
held-out spectral error can remain substantial.

The independent benchmark uses deterministic synthetic samples and SciPy
least_squares with separate quotient evaluation/Jacobian/finite differences.
The result is suitable as a mathematical material input to the existing
native FDTD API, but this work does not validate a particular physical
material, certify causality from measured samples, add multiple poles, model
anisotropy, or establish a global optimum.
