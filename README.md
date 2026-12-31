# Chordal and Conference Cubics: Golden Frame Determinants of the Icosahedral Pencil

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21895530-blue.svg)](https://doi.org/10.5281/zenodo.21895530) · Originally published 2026-08-12 ([10.5281/zenodo.21895531](https://doi.org/10.5281/zenodo.21895531))

Tavis Rudd · December 2026

[Manuscript (PDF)](https://tavisrudd.github.io/chordal-conference-reconstruction/chordal_conference_reconstruction.pdf) · [TeX source](chordal_conference_reconstruction.tex) · [Verification guide](verification/README.md) · [Visual companion (PDF)](https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf)

**We prove that the A₅-invariant cubic forms on six points are spanned by the Segre cubic s = Σ x_ω³ and the triangle cubic c of the invariant conference two-graph, that the chordal members of this pencil are exactly 5s ± 3√5·c, and that the conference cubic, or the pair of chordal cubics, reconstructs the six points and the group, while one chordal cubic does not.**

Here A₅ acts transitively on a six-element set Ω, and the forms live on the five-dimensional module A of vectors of coordinate sum zero over a field of characteristic other than 2, 3 and 5. The chordal members, the cubics singular along a rational normal quartic, were found over ℂ by Pinardin and Zhang. The mechanism is the golden idempotent (I + S/√5)/2 of the conference matrix S: the chordal cubics are the determinants of the frame operators of the six icosahedral axes in the two eigenspaces of S, and c is the determinant of the cross frame between them. The conference cubic, whose singular points are six nodes, has automorphism group S₅ and determines the six points, the group and the pencil; so does the pair of chordal cubics, but not a single one, and the choice between the two is a choice of √5 twisted by the sign of the two-graph, a residual C₂-torsor. In characteristic zero the singular members of the pencil are s, c, the two chordal members and two members with five A₂-singularities; this last statement rests on a Gröbner-basis computation.

## Visual companion

Golden frame determinants, the chordal cubics and the conference cubic. Read the [print guide](https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf).

[![Cover. Six axes split into two golden eigenspaces.](visual_proof/pages/page-1.png)](https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf)

<p>
<a id="proof-thumbnails" name="proof-thumbnails"></a><a name="user-content-proof-thumbnails"></a>
<a href="https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf#page=2"><img src="visual_proof/pages/page-2.png" width="150" alt="Go to proof plate 1"></a>
<a href="https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf#page=3"><img src="visual_proof/pages/page-3.png" width="150" alt="Go to proof plate 2"></a>
<a href="https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf#page=4"><img src="visual_proof/pages/page-4.png" width="150" alt="Go to proof plate 3"></a>
<a href="https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf#page=5"><img src="visual_proof/pages/page-5.png" width="150" alt="Go to proof plate 4"></a>
</p>

<details>
<summary><strong>Show or hide all 4 plates</strong></summary>

<a id="proof-plate-1" name="proof-plate-1"></a><a name="user-content-proof-plate-1"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 1. A conference matrix splits six coordinates into complementary three-dimensional spaces.](visual_proof/pages/page-2.png)](https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf#page=2)

<a id="proof-plate-2" name="proof-plate-2"></a><a name="user-content-proof-plate-2"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 2. A frame determinant expands into squared volumes of projected triples.](visual_proof/pages/page-3.png)](https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf#page=3)

<a id="proof-plate-3" name="proof-plate-3"></a><a name="user-content-proof-plate-3"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 3. Rank of the frame matrix identifies a singular quartic.](visual_proof/pages/page-4.png)](https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf#page=4)

<a id="proof-plate-4" name="proof-plate-4"></a><a name="user-content-proof-plate-4"></a>[↑ Thumbnails](#user-content-proof-thumbnails)

[![Plate 4. The cross-frame determinant has six isolated singular points.](visual_proof/pages/page-5.png)](https://tavisrudd.github.io/chordal-conference-reconstruction/visual_proof/guide.pdf#page=5)

</details>

## Method

Since S² = 5I, the matrix P is an idempotent of rank three, and the Gram determinant of three of the vectors v_ω is (5 ± √5)/100 according to the triple sign. Expanding the determinant of Σ x_ω v_ω ⊗ v_ω by principal minors gives the chordal cubic; the same expansion for the cross frame, with invariance under the group and under translation by the all-ones vector, gives the conference cubic. A singular point of the conference cubic is a point where the cross frame has rank one, and these are the six frame points. The automorphism group of the conference cubic permutes its six nodes, which form a projective frame, so it is the group of permutations preserving the two-graph up to sign. The stabilizer of both chordal cubics normalizes A₅ and is therefore A₅. On each singular quartic the pencil cuts twelve points, the zeros of the product of the six coordinates; over a finite field these are all the rational points exactly for 𝔽₁₁. Over ℂ these identities are Klein's binary forms of the icosahedron in disguise: the invariant cubics come from the summands Sym⁰ and Sym¹² of Sym³(Sym⁴U), and Sym²W = 1 ⊕ A. In characteristic zero, eliminating the coordinates from the Jacobian ideal of s + t·c gives t(3t² + 1)(5t² − 9), and the resultant of the partial derivatives vanishes on the pencil to orders 10, 6, 10, 10 at s, c and the two 5A₂-members and 22 at each chordal member.

We also prove that a two-graph on six points has no four-set of constant triple sign exactly when S² = 5I, and that for a symmetric conference matrix of order n the least (I + S)/2-stable lattice containing ℤⁿ is the dual lattice $`D_n^{\vee}`$; at n = 6 the reduction of $`D_6^{\vee}`$ modulo 2 is a nonsplit extension over 𝔽₄, on whose submodule S ↦ −S acts by Frobenius.

The aligned four-set criterion is the case n = 6 of the identity Σ m(xy)² = 16a + n(n−1)(n−2)(6−n)/6 for a Seidel matrix of order n, where a counts the four-sets of constant triple sign and m(xy) = S_xy (S²)_xy. The lattice statement follows from the parity of the row sums of S and the equation satisfied by (I + S)/2.

## Earlier work

The pencil and its two chordal members are due to Pinardin and Zhang over ℂ; the six-nodal cubic with automorphism group S₅ appears in Cheltsov, Tschinkel and Zhang, and the determinantal form of six-nodal cubics goes back to C. Segre. The golden eigenspaces of the six-point icosahedral operator are in Rauschning and Slodowy (2002). For n = 6 the stability of D₆ and its dual under the golden ratio is a standard fact about the icosahedral modules. We have not found the basis (s, c), the criterion for chordal members, the determinant identities, the statement for symmetric conference matrices of general order, or the description of the reduction modulo 2 in the sources we consulted; the manuscript gives the exact attributions.

## Verification


| Claim                                                                                                          | Status                                                                                    | How to check |
|----------------------------------------------------------------------------------------------------------------|-------------------------------------------------------------------------------------------|--------------|
| Pencil, golden frame determinants, six nodes, reconstruction, torsors                                          | proved in the manuscript                                                                  | reading      |
| Singular members in characteristic zero and discriminant orders                                                | Gröbner bases over ℚ (trusted Singular execution) and an exact modular resultant          | `make check` |
| Coordinates, cubics and special members of Pinardin and Zhang in the Paley model                               | exact replay                                                                              | `make check` |
| Aligned four-set identity; conference saturation; binary module; Frobenius action                              | proved in the manuscript                                                                  | reading      |
| Finite statements in the Paley model (orbits, minors, determinant and sextic identities, prime-field censuses) | exact replay of proved statements                                                         | `make check` |
| Six reduced nodes over 𝔽₁₁ by a Hilbert-function computation                                                   | cross-check by another method; not used by any proof                                      | `make check` |
| Placement of the companion's matching-quotient cubic on a chordal line over 𝔽₁₁                                | trusted execution of the companion's stored code; supports the series-coda paragraph only | `make check` |

From the paper directory, `make check` runs the evidence programs, then lints and builds the manuscript; Python 3.14.6, Singular 4.4.1 and TeX come from the paper's Nix flake, pinned by toolchain/flake.lock, and the evidence programs take about one minute. Apart from the proposition on singular members in characteristic zero, no proof in the manuscript uses a computation. The verification guide states what each program replays.

## Clebsch: Rigidity from Sparse Shadows

This is Paper V of the six-paper series *Clebsch: Rigidity from Sparse Shadows*. The order is expository: each paper is logically independent of the others.

- **I.** [*Reconstructing the Clebsch Code from Its Deep-Hole Syndrome Locus*](https://github.com/tavisrudd/clebsch-rigidity)
- **II.** [*Quadratic Trade Rigidity and Cubic Orientation in Conic Matching Quotients*](https://github.com/tavisrudd/clebsch-factorization)
- **III.** [*The Clebsch Cubic: Hitchin's Icosahedral Double Cover and Conference-Matrix Rigidity*](https://github.com/tavisrudd/clebsch-passages)
- **IV.** [*Reconstructing PG(2,13), Its Conic, and Polarity from the Minimum Words of a Binary Conic Code*](https://github.com/tavisrudd/q13-passant-code)
- **V.** *Chordal and Conference Cubics: Golden Frame Determinants of the Icosahedral Pencil* (this paper)
- **VI.** [*Equivariant Pfaffian Presentations of the Icosahedral Cubic Pencil*](https://github.com/tavisrudd/icosahedral-cubic-pencil)

Related unnumbered companions: [*Exact Transversal Logical Groups of Quantum MDS–CSS Codes*](https://github.com/tavisrudd/mds-css-transversal-groups) and [*Balanced Cuts of Conference Matrices: Squared-Spectrum Rigidity and Hermitian Holonomy*](https://github.com/tavisrudd/conference-cut-spectra).

## AI assistance

This project was developed with extensive assistance from OpenAI Codex and
Anthropic Claude. Under the author's direction, the systems assisted with proof
exploration, literature research, exact computation, verification, and
manuscript drafting and revision. The author checked the resulting arguments,
computations, code, and cited sources, reviewed and edited all AI-assisted
material, and assumes responsibility for all content.

## Citation

Tavis Rudd, *Chordal and Conference Cubics: Golden Frame Determinants of the Icosahedral Pencil*, December 2026, DOI
[10.5281/zenodo.21895530](https://doi.org/10.5281/zenodo.21895530). The repository
is `tavisrudd/chordal-conference-reconstruction` on GitHub.

## License

CC BY 4.0. See LICENSE.
