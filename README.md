# Chordal and Conference Cubics: Reconstruction and a Residual C₂-Torsor

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21895530-blue.svg)](https://doi.org/10.5281/zenodo.21895530) · Originally published 2026-08-12 ([10.5281/zenodo.21895531](https://doi.org/10.5281/zenodo.21895531))

Tavis Rudd · December 2026

[Manuscript (PDF)](chordal_conference_reconstruction.pdf) · [TeX source](chordal_conference_reconstruction.tex) · [Verification guide](verification/README.md)

**We prove that the conference cubic and the two chordal cubics of the A₅-invariant cubic pencil over 𝔽₁₁ recover the same marked six-axis carrier, although over the algebraic closure the conference cubic is projectively isomorphic to neither.**

Here V is the five-dimensional augmentation module of $`\mathbb F_{11}^{\Omega}`$, where Ω is the set of six Sylow-5 subgroups of A₅. The conference cubic in ℙ(V) has six isolated nodes; each chordal cubic is singular along a rational normal quartic. Once a chordal line L of the pencil is selected, the outer involution gives mutually inverse reconstruction functors between normalized chordal generators and chosen-sign conference generators over every neutral scalar extension of 𝔽₁₁. Forgetting L is a free quotient that fixes the conference generator: a residual C₂-torsor, distinct from the global-negation torsor {[B], [−B]}.

We also prove that a two-graph on six points has no four-set of constant triple sign exactly when its Seidel matrix satisfies S² = 5I. Finally, for a normalized symmetric conference matrix B of order n ≡ 2 (mod 4), the least (I + B)/2-stable lattice containing ℤⁿ is the dual lattice $`D_n^{\vee}`$, whose mod-two algebra is 𝔽₄ for n ≡ 6 (mod 8) and split for n ≡ 2 (mod 8); at n = 6 global negation acts on the binary heart by Frobenius.

## Method

The twelve 𝔽₁₁-points of the singular quartic form the coset space A₅/C₅, and the stabilizer quotient A₅/C₅ → A₅/D₁₀ = Ω returns the six axes. The normalized outer action then carries a selected chordal line to the conference line and back. The six-point criterion is the identity 16·|A(Δ)| = Σ m(xy)², where A(Δ) is the family of constant-sign four-sets and m(xy) the pair defects. The lattice theorem comes from a forced half-vector and the quadratic equation satisfied by (I + B)/2; at n = 6 the mod-two reduction is the unique nonsplit extension of the trivial line by the natural 𝔽₄A₅-module, and B ↦ −B acts on it by Frobenius.

In characteristic zero the six-axis operator, its two golden eigenspaces and their exchange by B ↦ −B go back to Rauschning and Slodowy (2002). This paper adds the reconstruction over 𝔽₁₁, the uniform saturation theorem and its mod-eight split, and the identification of the two torsors.

Companion papers supply concrete sources for the two cubic shadows: *Reconstructing the Clebsch Code from Its Deep-Hole Syndrome Locus*, *Quadratic Trade Rigidity and Cubic Orientation in Conic Matching Quotients*, and *The Clebsch Cubic: Hitchin's Icosahedral Double Cover and Conference-Matrix Rigidity*.

## Verification

| Claim                                                                         | Status                                                                              | How to check |
|-------------------------------------------------------------------------------|-------------------------------------------------------------------------------------|--------------|
| Singular locus, stabilizer quotient, reconstruction functors, residual torsor | proved in the manuscript                                                            | reading      |
| Six-point recognition criterion; saturation theorem; Frobenius action         | proved in the manuscript                                                            | reading      |
| Normalization of the companion source tensor over 𝔽₁₁                         | exact program running the companion's frozen code; printed output checkable by hand | `make check` |
| Six ordinary nodes on the conference cubic over 𝔽₁₁                           | proved in the manuscript, with Hessian evaluations imported from a companion        | reading      |
| No further singular point (exactly six nodes)                                 | delegated degree computation, computed two ways in exact arithmetic                 | `make check` |
| Determinantal presentation of the conference cubic                            | not used by the manuscript; computed over 𝔽₁₁ as a cross-check                      | `make check` |
| PDF builds without LaTeX warnings                                             | build check only                                                                    | `make check` |

From the paper directory, `make check` runs the evidence programs, then lints and builds the manuscript; it needs only the Python standard library and a Nix-pinned TeX environment. An independent Singular replay of the node count is included but not run by `make check`. The verification guide states the trust boundary of each program.

## Clebsch: Rigidity from Sparse Shadows

This is Paper V of the five-paper series *Clebsch: Rigidity from Sparse Shadows*. The order is expository: each paper is logically independent of the others.

- **I.** [*Reconstructing the Clebsch Code from Its Deep-Hole Syndrome Locus*](https://doi.org/10.5281/zenodo.21652792)
- **II.** [*Quadratic Trade Rigidity and Cubic Orientation in Conic Matching Quotients*](https://doi.org/10.5281/zenodo.21682217)
- **III.** [*The Clebsch Cubic: Hitchin's Icosahedral Double Cover and Conference-Matrix Rigidity*](https://doi.org/10.5281/zenodo.21682515)
- **IV.** [*Reconstructing PG(2,13), Its Conic, and Polarity from the Minimum Words of a Binary Conic Code*](https://doi.org/10.5281/zenodo.21783970)
- **V.** *Chordal and Conference Cubics: Reconstruction and a Residual C₂-Torsor* (this paper)

Related unnumbered companions: [*Exact Transversal Logical Groups of Quantum MDS–CSS Codes*](https://doi.org/10.5281/zenodo.21766797) and [*Balanced Cuts of Conference Matrices: Squared-Spectrum Rigidity and Hermitian Holonomy*](https://doi.org/10.5281/zenodo.21766747).

## AI assistance

This project was developed with extensive assistance from OpenAI Codex and
Anthropic Claude. Under the author's direction, the systems assisted with proof
exploration, literature research, exact computation, verification, and
manuscript drafting and revision. The author checked the resulting arguments,
computations, code, and cited sources, reviewed and edited all AI-assisted
material, and assumes responsibility for all content.

## Citation

Tavis Rudd, *Chordal and Conference Cubics: Reconstruction and a Residual C₂-Torsor*, December 2026, DOI
[10.5281/zenodo.21895530](https://doi.org/10.5281/zenodo.21895530). The repository
is `tavisrudd/chordal-conference-reconstruction` on GitHub.

## License

CC BY 4.0. See LICENSE.
