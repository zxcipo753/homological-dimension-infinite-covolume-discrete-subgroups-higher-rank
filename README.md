# Homological dimension and horospherical lattices in simple Lie groups

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/homological-dimension-infinite-covolume-discrete-subgroups-higher-rank)

## Results

Let $G$ be a connected noncompact simple real Lie group with finite center. Write $d=\dim(G/K)$ and $r=\operatorname{rank}_{\mathbb R}G$. Homological dimension is taken over $\mathbb Z$ with arbitrary left $\mathbb Z[\Gamma]$-modules. Zariski density refers to the adjoint image.

- **Theorem A.** Every torsion-free discrete Zariski-dense subgroup $\Gamma<G$ of infinite covolume satisfies $\operatorname{hd}_{\mathbb Z}(\Gamma)\le d-r$. This includes every real rank and all real forms, including complex simple groups regarded as real groups.
- **Theorem B.** For $r\ge 2$, retain the torsion-free, discrete and infinite-covolume assumptions and drop density. Nonzero homology in any degree above $d-r$ forces a uniform lattice in the full unipotent radical of a proper real parabolic. For a Zariski-dense group the [Benoist–Miquel theorem](https://doi.org/10.1215/00127094-2019-0082) would then force finite covolume.
- **Theorem C and Corollary D.** In the setting of Theorem B every class above the threshold comes from each open thin part outside any prescribed compact set. Every infinite-index subgroup of a torsion-free uniform lattice therefore satisfies the bound without a density assumption.
- **Example E.** A torsion-free nonuniform arithmetic lattice in $\mathrm{SL}_4(\mathbb R)$ contains an infinite-index subgroup of homological dimension $8=d-1>6=d-r$. The subgroup lies in a proper parabolic.

Theorem A and Corollary D address [Connell, McReynolds and Wang, Conjectures 1 and 2](https://arxiv.org/pdf/2504.18923#page=2), respectively, without requiring finite generation. The question of equality at the threshold for dense nonlattices in higher rank is separate.

Our [earlier paper on ends, Theorem F](https://doi.org/10.5281/zenodo.25672476), gives the bound $d-r$ or better when the Cartan projection escapes every bounded neighborhood of the Weyl translates of one root hyperplane. Theorem A requires no such escape. Sections 5 and 6 adapt the earlier projection and centralizer arguments and give the proofs in full.

Example E realizes the orthogonal cusp model of that paper’s Section 9.1 up to central isogeny and commensurability. [Koch and Schwermer](https://doi.org/10.1515/forum-2023-0422) describe the arithmetic boundary components. Section 13 gives the quaternion construction and computes the subgroup’s homological dimension directly.

## Reading the proof

Sections 3–4 establish localization by moving the lifted skeleton toward chambers at infinity. Sections 5–7 analyze the thin part through the poset of unipotent subgroups that meet the discrete group in uniform lattices. The dimension inequality in Lemma 7.2 is essential. Example 7.3 exhibits a radical inside a lattice span whose intersection with the lattice is too small.

Sections 8–11 prove the descent lemma. The rational structure is intrinsic to the unipotent lattice. The argument uses parabolic gradings, the bracket of two abelian ideals in type A and the action on a symplectic quotient in the remaining Heisenberg cases. Section 12 completes Theorems A and B. Section 13 constructs Example E. The appendix gives an equivalent finite lifting criterion for the coefficient condition.

## Reproduction

From this directory, use Tectonic and Python 3.8 or newer.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The bibliography is included in the source. Tectonic may fetch TeX packages on first use. The verifier uses only Python's standard library, with exact integer, rational and finite-field arithmetic. A successful run ends with `PASS | exact finite and polynomial checks only`.

## What the checks cover

The proof uses the finite computation in Table 1 of Section 9.3. The function `exceptional_profiles` generates roots by simple reflections, checks the marked sets and tests the dominant labels of the specified heights. Each test is a triple consisting of a marking set, a distinguished mark and a candidate label.

| Type | Positive roots | Marking sets | Tests | Retained | Strict right inequality among retained tests |
| --- | ---: | ---: | ---: | ---: | ---: |
| $F_4$ | 24 | 3 | 7 | 3 | 0 |
| $E_6$ | 36 | 7 | 53 | 20 | 0 |
| $E_7$ | 63 | 6 | 38 | 7 | 0 |
| $E_8$ | 120 | 7 | 33 | 7 | 0 |

Rational elimination gives five one-dimensional kernels of quadratic evaluation matrices. The associated Hessian ranks modulo 101 are 6, 4, 6, 6 and 7. These give lower bounds in characteristic zero. All other tested kernels are zero.

The remaining routines provide consistency checks for arguments proved in the text.

- The classical tests cover 165 comparisons through rank 12, a triality check in $D_4$ and two alternative labels in each of $D_{16}, D_{22}, D_{29}$.
- Polynomial coefficients check the four type A dimension inequalities and a spin estimate. Three sample tensor spaces give 6,920 matrix-unit identities for the evaluation bracket.
- The quaternion tests check products, associativity, involution, the polarized norm and all 6,561 residue vectors modulo 9. Each of the 81 zeros has all four coordinates divisible by 3.

The program does not verify the geometric constructions, spectral sequences, Lie algebra cohomology, rational descent, arithmeticity or the full proof.
