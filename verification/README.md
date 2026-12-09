# Verification

The manuscript's proofs are human, with three inputs that are not proved in
the text: the coefficient vector of the companion source tensor (the output of
the first checker below), the gradient and Hessian evaluations at the six
frame points (imported from the companion *Reconstructing the Clebsch Code
from Its Deep-Hole Syndrome Locus*), and the exactness of the node count (the
delegated degree computation of the second checker).

From the paper directory (the root of the standalone repository), run

    make check

It runs the four evidence programs (the `evidence` target), then lints and
builds the manuscript, and fails on any LaTeX warning. The evidence programs
use exact arithmetic over 𝔽₁₁ and only the Python standard library. Their
accepted terminal lines are, in order:

    CHECK OK (NO_MATCH)
    CHECK OK (EXACTLY_SIX_REDUCED_NODES)
    CHECK OK (DETERMINANTAL_PRESENTATION_CONFIRMED)
    Paper V sparse-shadow export: PASS

Here NO_MATCH records that no A₅-invariant conference triangle cubic lies on
the chordal line; it is not a failed check.

The first checker, evidence/paper_ii_chordal_axis.py, replays the
finite-field linear algebra of the one source-dependent normalization:

- the five-isotypic projection of the source tensor of the companion paper *Quadratic Trade Rigidity and Cubic Orientation in Conic Matching Quotients*;
- the outer-twisted projectivity and chordal Hankel equation;
- the invariant cubic pencil and normalized outer action; and
- both forward/reverse tensor identities.

It rebuilds the matching quotient by running the companion's matching-module
code, which is stored with the data files it reads under evidence/frozen/; the
adjacent JSON file records the size and SHA-256 hash of every file there. The
coefficient vector is therefore a trusted execution of that code. The
G-invariance of the printed vector and the identity U(h_M) = 8H can be checked
from the printed data alone. The program is replay evidence, not a premise of
the classification: the manuscript proves the Hankel Jacobian saturation, the
special orbit and stabilizer quotient, the exact marking fibres, the uniform
root–weight saturation theorem, the nonsplit extension, and the Frobenius
identification without invoking it.

The second checker, evidence/conference_node_completeness.py, performs the
delegated step of the node count. The manuscript shows that the six frame
points are ordinary nodes of the conference cubic. The checker computes the
Gröbner dimension and degree of the conference Jacobian ideal over 𝔽₁₁ and
finds a zero-dimensional singular scheme of degree six, with a rank-four
Hessian at each of the six 𝔽₁₁-rational singular points. That degree six
against six multiplicity-one points forces exactness, also after base change
to the algebraic closure of 𝔽₁₁, is the human part of the argument; only the
dimension-and-degree step is delegated. The same computation on the chordal
sheet cubic returns Hilbert polynomial 4d + 1, leaving no room for an
isolated point beside the rational normal quartic. The checker rebuilds the
conference cubic from a pentagon-normalized conference matrix rather than
reusing the first program's projection route, and computes the Hilbert
function twice: once from the initial-ideal staircase and once by linear
algebra on the graded pieces of the Jacobian ideal, with no Gröbner input.
evidence/conference_node_completeness.sing is an independent
computer-algebra replay of the same two ideals; it needs Singular and is
therefore not invoked by make check.

The third checker, evidence/determinantal_presentation.py, computes over 𝔽₁₁
a determinantal presentation of the conference cubic: the determinant of the
three-by-three matrix of linear forms M(x) = Σᵢ xᵢ ℓᵢ ⊗ mᵢ assembled from the
coordinate functionals on the two eigenspaces of the conference matrix. It
confirms the eigenspace splitting, the maximum-distance-separable property of
both eigenspaces, the relation Σᵢ ℓᵢ ⊗ mᵢ = 0, that det M is a nonzero multiple of c_B in the
basis it fixes, and, by enumeration of the 𝔽₁₁-points, that the
rank-at-most-one locus of M is the six frame points. The manuscript does not
use this presentation; the program is a cross-check of the node count over
𝔽₁₁ and certifies no statement of the manuscript.

The fourth program, generate_sparse_shadow_export.py, rebuilds the
machine-readable summary evidence/sparse_shadow_export.json from the three
certificates and checks that it matches the committed file.

evidence/icosahedral_stabilizer_tower.py and its adjacent JSON file are not
invoked by make check and certify no claim in this manuscript.
