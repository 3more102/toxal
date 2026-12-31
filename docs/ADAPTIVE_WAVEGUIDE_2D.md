# Experimental residual-marked scalar waveguide refinement

The new native adaptive API uses the existing P1 scalar TE_Ez / TM_Hz
guided-mode solver on declared lossless isotropic finite transverse windows.
It selects the largest computed guided Ritz mode, checks solver resolution,
light-line ambiguity and separation from the next computed guided mode,
then checks the geometric P1 squared L2 overlap after prolongating the prior
field onto the nested finer mesh. The overlap is not electromagnetic power
or a proof of spectral completeness.

With coordinates scaled by vacuum wavenumber k0, let a=1/mu_r (TE)
or 1/epsilon_r (TM), and lambda=n_eff^2-n_clad^2. A local residual indicator
uses the element term h_T^2 integral[(a*(eps_r*mu_r-n_clad^2-lambda)*u)^2],
and the normal gradient flux jump h_E integral[jump(a grad u dot n)^2],
shared equally between adjacent cells. Natural exterior edge flux contributes
when the two endpoints are not both constrained. Piecewise P1 gradients and
piecewise constant materials are used. Indicator is the square root of sum
of terms divided by weighted scalar field squared. Intermediate terms use an
amplitude-normalized field; relative indicator and overlap are invariant
to ordinary nonzero field scaling. This is a heuristic refinement
indicator, not a rigorous spectral or continuum error bound.

Dorfler marking selects a deterministic decreasing-indicator prefix.
Every marked triangle splits its three edges at their midpoints, shared
with any neighbor. Adjacent cells split only the marked edges using exact
1/2/3-edge child patterns. Original nodes stay first, each new node has
the associated parent edge, child materials inherit from parent cells,
and explicit exterior constrained edges preserve zero Dirichlet trace at
new midpoint nodes. Natural boundaries remain natural. For a two-edge
split the shorter quadrilateral diagonal is selected, deterministic tie
handling. The exact resulting cell count is checked before allocating the
adaptive refinement. This local algorithm does not claim universal shape
regularity for arbitrary repeated meshes.

The adaptive result records the last resolved/overlap-accepted field and
per-mesh history. Separate status values distinguish heuristic target
reached, refinement/cell limit, unresolved eigenmodes and overlap rejection.
A failed later candidate cannot overwrite the prior accepted field.
The native sparse eigensolver's bounded subspace and finite-window
approximations remain in effect. No physical material verification,
infinite-window/open radiation characterization, full-vector Maxwell,
manufacturing validation or rigorous continuum error guarantee is implied.
