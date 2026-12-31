# Experimental scalar closed-cavity spectral branch tracking

The native scalar cavity tracker links two computed spectra on an identical
declared P1 mesh and identical node/cell ordering as dielectric coefficients
change. It recomputes original generalized-pencil action residual and a
floating residual-distance estimate for each returned mode, requiring
resolved input eigensolves and exact zero constrained boundary values.
The distance estimate uses the P1 consistent-mass relation M >= diag(M)/2;
it is a numerical estimate, not an outward-rounded proof.

Ascending eigenvalues are clustered if adjacent residual-distance intervals
and a relative gap tolerance overlap. The terminal computed group is
withheld by default as a guard, including a singleton or a visibly
degenerate group; this does not prove coverage of the true spectrum.

The tracker orthonormalizes each equal-dimensional cluster with a common
geometric P1 mass metric (epsilon=1 on the same mesh). The smallest squared
principal cosine is calculated from the eigenvalues of C^T C, where C
contains cross-subspace overlaps. Singleton groups reduce to squared
normalized overlap. This metric is not electromagnetic power.

An actual bounded Hungarian maximum-weight one-to-one assignment selects
equal-dimensional pairs meeting the overlap threshold, with dummy unmatched
choices. A pair is accepted only if forbidding that chosen edge decreases
the global optimal score by more than the declared margin. All provisional
real assigned edges and their alternative margins are preserved separately
from the accepted matches. Ambiguous assignment, no compatible group
(including split/merge), and reserved terminal guard are distinct statuses.
Unresolved input spectra return no accepted matches.

Individual mode identities within a degenerate subspace are never claimed.
A split or merge may lack equal-dimensional compatibility; this intentionally
abstains instead of inventing individual identities. The algorithm supports
up to 64 computed modes per snapshot and is not a full-spectrum global
ordering/coverage guarantee. It handles sign and orthogonal basis rotations
within a resolved subspace. It does not assert physical eigenfrequency
continuation through unresolved crossings or experimental accuracy.

The benchmark uses synthetic symmetry-preserving crisscross square scalar
cavities and independent SciPy P1 assembly/generalized eigenvalues,
geometric SVD principal angles and Hungarian global assignment. It includes
actual native convergence failures and deliberately corrupted modes.
No full-vector Maxwell, open radiation, device or fabrication claim.
