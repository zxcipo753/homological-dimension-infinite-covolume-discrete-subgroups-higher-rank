# Homological dimension and horospherical lattices in simple Lie groups

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[LaTeX source](main.tex) · [Exact checks](verify.py) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/homological-dimension-infinite-covolume-discrete-subgroups-higher-rank)

The [previously archived paper](https://doi.org/10.5281/zenodo.25729564) contains Theorems A–C, Corollary D and Example E. The present source adds Theorems F and G and the homology comparison for full radicals. It also gives a root-string proof of the exceptional cases and a shorter dimension count in type A.

## Results

Let $G$ be a connected noncompact simple real Lie group with finite center. Write $d=\dim(G/K)$ and $r=\operatorname{rank}_{\mathbb R}G$. Homological dimension is taken over $\mathbb Z$ with arbitrary left $\mathbb Z[\Gamma]$-modules. Zariski density refers to the adjoint image.

- **Theorem A.** Every torsion-free discrete Zariski-dense subgroup $\Gamma<G$ of infinite covolume satisfies $\operatorname{hd}_{\mathbb Z}(\Gamma)\le d-r$. This includes every real rank and all real forms, including complex simple groups regarded as real groups.
- **Theorem B.** For $r\ge 2$, retain the torsion-free, discrete and infinite-covolume assumptions and drop density. Nonzero homology in any degree above $d-r$ forces a uniform lattice in the full unipotent radical of a proper real parabolic. For a Zariski-dense group the [Benoist–Miquel theorem](https://doi.org/10.1215/00127094-2019-0082) would then force finite covolume.
- **Theorem C and Corollary D.** In the setting of Theorem B every class above the threshold comes from each open thin part outside any prescribed compact set. Every infinite-index subgroup of a torsion-free uniform lattice therefore satisfies the bound without a density assumption.
- **Example E.** A torsion-free nonuniform arithmetic lattice in $\mathrm{SL}_4(\mathbb R)$ contains an infinite-index subgroup of homological dimension $8=d-1>6=d-r$. The subgroup lies in a proper parabolic.
- **Theorem F.** In the setting of Theorem B, suppose only that $\Gamma$ contains a horospherical lattice, with no assumption on its homology. Among the full radicals that $\Gamma$ normalizes and meets in a uniform lattice there is a largest one, $V$. The Levi projection $\overline\Gamma$ of the adjoint image of $\Gamma$ is discrete and
  $$\operatorname{hd}_{\mathbb Z}\Gamma=\dim V+\sup_{E\le\overline\Gamma}\operatorname{hd}_{\mathbb Z}E,$$
  where $E$ runs over finitely generated torsion-free subgroups, including the trivial group. The projection itself may have torsion. The radical $V$ is invariant under the commensurator of $\Gamma$.
- **Theorem G.** Fix a maximal unipotent subgroup $N$. In every real form, the maximum integral homological dimension among torsion-free discrete groups of infinite covolume meeting $N$ in a uniform lattice is $d-o$, where $o$ counts the orbits of the white nodes of the Satake diagram under automorphisms of the absolute Dynkin diagram preserving the colors. Ignore the Satake arrows when taking automorphisms. For $\mathrm{SL}_m(\mathbb R)$ this gives $d-\lfloor m/2\rfloor$ for $m\ge 2$. The maximum can be attained by groups that normalize $N$. No normalization assumption is needed for the upper bound.
- **Proposition 13.1.** In the setting of Theorem G with $r\ge 2$, mark also the nodes defining the radical $V$ of Theorem F. If $o_V$ counts orbits of white nodes under automorphisms preserving both markings, the upper bound improves to $d-o_V$. For linear $G$ this is the exact maximum for each prescribed standard radical. In particular a radical can occur at the global maximum in a linear group precisely when its marking is a union of the original orbits.
- **Example 13.2.** On the connected $k$-fold cover of $\mathrm{Sp}_{2m}(\mathbb R)$ with $m\ge3$ and $k>2$, the radical of a line stabilizer cannot occur as this largest radical. The argument uses [Deligne's theorem on central extensions](https://publications.ias.edu/sites/default/files/35_ExtensionsCentrales.pdf#page=1) and treats the possible translations in the Heisenberg group.

Theorem A and Corollary D address [Connell, McReynolds and Wang, Conjectures 1 and 2](https://arxiv.org/pdf/2504.18923#page=2), respectively, without requiring finite generation. The question of equality at the threshold for dense nonlattices in higher rank is separate.

Our [earlier paper on ends, Theorem F](https://doi.org/10.5281/zenodo.25672476), gives the bound $d-r$ or better when the Cartan projection escapes every bounded neighborhood of the Weyl translates of one root hyperplane. Theorem A requires no such escape. Sections 5 and 6 adapt the earlier projection and centralizer arguments and give the proofs in full.

Example E realizes the orthogonal cusp model of that paper’s Section 9.1 up to central isogeny and commensurability. [Koch and Schwermer](https://doi.org/10.1515/forum-2023-0422) describe the arithmetic boundary components. Section 14 gives the quaternion construction and computes the subgroup’s homological dimension directly.

## Reading the proof

Sections 3–4 establish localization by moving the lifted skeleton toward chambers at infinity. Sections 5–7 analyze the thin part through the poset of unipotent subgroups that meet the discrete group in uniform lattices. The dimension inequality in Lemma 7.2 is essential. Example 7.3 exhibits a radical inside a lattice span whose intersection with the lattice is too small.

Sections 8–11 prove the descent lemma. The rational structure is intrinsic to the unipotent lattice. The argument uses parabolic gradings, the bracket of two abelian ideals in type A and the action on a symplectic quotient in the remaining Heisenberg cases. Section 12 compares the full radicals with the unipotent poset and proves Theorems B and A. For Theorem F, it takes the span of translates of an intersection with the unipotent radical of the algebraic closure. This extends the intersection argument in Proposition 7 of the paper on ends. The extension spectral sequence then gives the formula with an orientation twist on the coefficients.

Section 13 uses the graded algebra of a maximal unipotent subgroup to detect the determinant restrictions on sums of root spaces. It gives an equality criterion for groups normalizing the maximal unipotent subgroup and constructs extremal lattices using diagram automorphisms and algebraic units. In general it recovers a rational model of the maximal unipotent algebra from the radical in Theorem F and the projected lattice. The determinant characters give a lower bound for the rational rank of an algebraic group containing the Levi projection up to finite kernel and finite index. Section 14 constructs Example E. The appendix gives an equivalent finite lifting criterion for the coefficient condition.

## Reproduction

From this directory, use Tectonic and Python 3.8 or newer.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The bibliography is included in the source. Tectonic may fetch TeX packages on first use. The verifier uses only Python's standard library, with exact integer, rational and finite-field arithmetic. A successful run ends with `PASS | exact finite and polynomial checks only`.

## What the checks cover

All conclusions are proved in the article without a computer. In particular, Lemma 9.2 separates the factors by spanning along paths in a Dynkin diagram. In Section 9.3, deleting nodes leaves just four larger candidates in Table 1 and its accompanying comparison. Subtracting simple roots from the highest root excludes them.

The function `check_diagram_table` counts the roots in the table by direct enumeration and checks the four root strings. The function `exceptional_profiles` generates roots by simple reflections, checks the marked sets and tests the dominant labels of the specified heights. Each test is a triple consisting of a marking set, a distinguished mark and a candidate label.

| Type | Positive roots | Marking sets | Tests | Retained | Strict right inequality among retained tests |
| --- | ---: | ---: | ---: | ---: | ---: |
| $F_4$ | 24 | 3 | 7 | 3 | 0 |
| $E_6$ | 36 | 7 | 53 | 20 | 0 |
| $E_7$ | 63 | 6 | 38 | 7 | 0 |
| $E_8$ | 120 | 7 | 33 | 7 | 0 |

As a separate check of the older quadratic-form argument, rational elimination gives five one-dimensional kernels of quadratic evaluation matrices. The associated Hessian ranks modulo 101 are 6, 4, 6, 6 and 7. These give lower bounds in characteristic zero. All other tested kernels are zero.

The remaining routines provide consistency checks for arguments proved in the text.

- The classical tests cover 165 comparisons through rank 12, a triality check in $D_4$ and two alternative labels in each of $D_{16}, D_{22}, D_{29}$.
- Polynomial coefficients check the type A dimension inequalities, including the case of a nonzero intermediate space, and a spin estimate. Three sample tensor spaces give 6,920 matrix-unit identities for the evaluation bracket.
- Independently of the derivation argument, the script sums restricted roots at each height in 364 marked diagrams, including classical samples through absolute rank 14. The ranks modulo 103 certify lower bounds for the number of independent determinant conditions in these samples. In split $A_8$ with the third node additionally marked, the two sets of height sums together have rank seven. An explicit null vector and a rank calculation modulo 103 verify this limitation of the height sums.
- The unit calculations test the quadratic norm and the cubic identities for the split and nonsplit triality cases. The octonion checks use all pairs of the eight standard basis vectors, including the identity. The argument for discreteness and the equality criterion in the normalizer are in the paper. The constructions with a prescribed radical are also proved in the paper.
- The quaternion tests check products, associativity, involution, the polarized norm and all 6,561 residue vectors modulo 9. Each of the 81 zeros has all four coordinates divisible by 3.

The program checks only the specified finite and polynomial identities. The geometric constructions, spectral sequences, Lie algebra cohomology, rational descent, arithmeticity and normal radical argument are proved in the text.
