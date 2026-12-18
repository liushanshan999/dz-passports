# Sources and priority notes

Primary-source checks, 2026-12-18. This is a targeted mathematical
comparison, not a systematic review or a priority search certificate.
The references below are linked, not redistributed. No permission
to relicense their text or figures is assumed. Version numbers refer
to the texts consulted, not to an assertion about the latest edition.

## Geometry and enumeration

1. F. Pakovich and A. K. Zvonkin, “Minimum degree of the difference of
   two polynomials over $\mathbb Q$, and weighted plane trees,”
   *Selecta Mathematica* 20 (2014), 1003–1065.
   DOI: `10.1007/s00029-014-0151-0`.
   https://pakovich.github.io/der.pdf
   Definition 1.1 defines the DZ triple. Propositions 2.11 and 2.12
   and Section 2.4 give the Belyi-map and weighted-tree correspondence.
   The paper explicitly distinguishes combinatorial and Galois orbits.

2. Q. Gendron and G. Tahar, “Isoresidual fibration and resonance
   arrangements,” arXiv:2007.14872v2.
   https://arxiv.org/abs/2007.14872
   Theorem 1.2 gives the generic one-zero degree $a!/(a+2-p)!$
   for $p$ poles (here $p$ is not the characteristic).
   This is the characteristic-zero input to [inertia.md](inertia.md).

3. D. Chen and M. Prado, “Counting differentials with fixed residues,”
   arXiv:2307.04221v1.
   https://arxiv.org/abs/2307.04221
   Theorem 1.2 gives the characteristic-zero arbitrary-resonance
   partition count, including simple poles. The extension of this
   formula to positive characteristic in [inertia.md](inertia.md)
   is not attributed to Chen and Prado.

4. S. Lu and Y. Song, “Enumeration of weighted plane trees by a
   permutation model,” arXiv:2601.07544v1.
   https://arxiv.org/abs/2601.07544
   Theorem 1.4 restates Kochetkov's formula for fully labelled
   vertices; the paper gives a bijective proof. This covers the
   enumeration part, not the root-distance products.

5. S. Lu and Y. Song, “Counting Weighted Bi-Colored Plane Trees and
   Their Geometric Applications,” arXiv:2606.21074v2.
   https://arxiv.org/abs/2606.21074
   Title and abstract checked for related enumeration with prescribed
   vertex data. Background only; no proof depends on this paper.

6. I. I. Bouw, S. Wewers and L. Zapponi, “Deformation data, Belyi
   maps, and the local lifting problem,” arXiv:0801.1418.
   https://arxiv.org/abs/0801.1418
   Definition 1.1, Proposition 1.4, Lemma 1.5 and Section 3.
   Definition 3.1 starts with $r\ge2$, and Problem 3.2 asks for
   existence of a good deformation datum of a specified type.
   Proposition 1.4 constructs some datum at small conductor, not
   necessarily one with prescribed representatives. See the phase
   convention in [rotation.md](rotation.md) and the range
   $2\le r\le p-2(p-1)/e,\ e\ge3,\ e\mid p-1$ in
   [character.md](character.md). Our count is labelled, not an
   enumeration under the type equivalence.

7. D. Chen, Q. Gendron, M. Prado and G. Tahar, “Finite isoresidual
   covers in strata of k-differentials,” arXiv:2510.01630v1.
   https://arxiv.org/abs/2510.01630
   Definition 1.4 gives the abelian number, and Theorem 1.6 counts
   arbitrary complex residue fibres. For orders
   $(er-e-1,1-e,(-e)^r)$ the phase choices in [rotation.md](rotation.md)
   are the abelian numbers for $R_i=a_i^e$. More generally a primitive
   character $l$ gives exceptional orders $er-e-l,l-e$ by pulling
   back along $z\mapsto z^e$. The complex count is prior work; the
   comparison between characters is a separate question.

8. Q. Gendron and G. Tahar, “k-Différentielles à singularités
   prescrites,” arXiv:2208.11654v3.
   https://arxiv.org/abs/2208.11654
   Théorème 1.6 gives the exceptions to complex surjectivity for
   simple $k$-poles when $k\ge3$. None of its thirteen entries
   has the exceptional order $1-e\le-2$ in our two-order family.
   Complex existence is therefore not a new claim here. Entries (12)
   and (13) account for the two exceptional complex auxiliary fibres
   of [sharpness.md](sharpness.md) at order six.

## Additive and analytic comparisons

9. É. Balandraud and B. Girard, “A Nullstellensatz for sequences
   over $\mathbb F_p$,” arXiv:1204.0373v2.
   https://arxiv.org/abs/1204.0373
   Theorem 1.1 concerns Boolean zero sets over the prime field.
   [support.md](support.md) studies the integer quotient and
   includes composite cyclic moduli with generating entries.

10. T. Cochrane, C. Pinner and J. Rosenhouse, “Bounds on exponential
    sums and the polynomial Waring's problem mod p,” author manuscript
    dated 2009-11-16.
    https://www.math.ksu.edu/~cochrane/research/waringexpsum.pdf
    Theorem 1.1, (1.6), (1.9)-(1.12): for the monomial in
    [weak-gap.md](weak-gap.md), the full deficit denominator is
    $L(\log L)^5p^{2/\varphi(e)}$, $L=\log p$.
    This is an input only to the alternative prime-field proof.

11. I. D. Shkredov, “Additive dimension and the growth of sets,”
    arXiv:2205.07296v1. https://arxiv.org/abs/2205.07296
    Section 1.1 gives the bounded-coefficient dissociation terminology
    in the alternative moment proof.

12. K. Betsumiya, M. Hirasaka, T. Komatsu and A. Munemasa, “Upper
    bounds on cyclotomic numbers,” arXiv:1109.6539v2.
    https://arxiv.org/abs/1109.6539
    Theorem 1.1(i)-(iii) gives general and diagonal translate
    bounds. Their $k$ is our subgroup order $e$, not the index.
    In particular the general bound is $\lceil e/2\rceil$ for
    $p>3e/2-1$, stronger than what [three.md](three.md) needs
    at $e\ge4$. Part (iii) gives $z\le e/2-1$ for even $e$
    and $p>3e/2$; the remark after the theorem includes the
    $2e+1$ prime-power example. [Sharpness](sharpness.md) studies
    necessity of the equality cases in that range.

13. I. D. Shkredov, “Differences of subgroups in subgroups,”
    arXiv:1508.03814v1. https://arxiv.org/abs/1508.03814
    Theorem 2 treats $A-A\subseteq \xi\Gamma\cup\{0\}$ for
    multiplicative subgroups of a prime field; the bound
    $|A|\ll|\Gamma|^{1/3+o(1)}$ assumes $|\Gamma|<p^{3/4}$.
    Theorem 5 assumes an equality and constant multiplicities;
    Theorem 6 discusses multiple translates under size restrictions.
    The exact prime-field shortcut needed here is item 14 instead.

14. B. Hanson and G. Petridis, “Refined estimates concerning sumsets
    contained in the roots of unity,” arXiv:1905.09134v3.
    https://arxiv.org/abs/1905.09134
    Theorem 1.2 and Corollary 1.5 give $|A|(|A|-1)\le d$
    for $A-A\subseteq\mu_d\cup\{0\}$ in the prime field when
    $d$ properly divides $p-1$. Applying this to $b^{-1}H$
    and $d=2e$ already excludes the odd-order equality in
    [three.md](three.md) for split prime-field lists with $e\ge5$.

15. T. Cochrane and J. Cipra, “Sum-product estimates applied to
    Waring's problem over finite fields,” author manuscript dated
    2011-06-08. https://www.math.ksu.edu/~cochrane/research/sumprodwarq.pdf
    Lemmas 2.1, 4.1-4.5 and Theorems 1.2-1.3. The proper ratio-set
    step of [growth.md](growth.md) is Lemma 4.2; the general
    iteration and Waring diameter problem predate this project.
    We use a coarse growth inequality to estimate the *distribution*
    of Fourier deficits before coverage.

## Search limits

The relevant text of items 6--8 and 12 was checked again from the
arXiv PDFs on 2026-12-18, using the numbered statements above.
Searches combined author/title queries with “good deformation data
type”, “positive characteristic isoresidual”, “differences of subgroups”,
“cyclotomic numbers” and “finite field Waring”. These checks identify
overlap and inputs, not the absence of other proofs. In particular
the priority of the character comparison, the positive-characteristic
count, the converse for the diagonal cyclotomic number, strict
specialization, and the prime-line correction is unresolved. No private
manuscript was submitted to a third-party reviewer. For the status
of the arguments and finite checks see [proof-audit.md](proof-audit.md).
