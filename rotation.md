# Counting prescribed cyclic residue types

Let $e\ge2,\ r\ge1,\ h=er-1$. Work over an algebraically closed
field of characteristic zero or characteristic $p>er-2$ with
$p\nmid e$. Let $\mu_e$ be the group of $e$-th roots of unity.
For $a=(a_1,\ldots,a_r)$ with nonzero entries, define $M_e(a)$
to count projective points $[x_1:\cdots:x_r]$ with the $x_i^e$
nonzero and pairwise distinct, satisfying
```math
 \sum_{i=1}^r a_i x_i^{ej-1}=0,\qquad 1\le j\le r-1.         \tag{1}
```
These are **labelled** representatives, modulo common dilation only.
The associated differential is
```math
 \sum_{i=1}^r\sum_{\xi\in\mu_e}\frac{\xi a_i\,dz}{z-\xi x_i}
     =\frac{c\,dz}{\prod_i(z^e-x_i^e)},\qquad c\ne0 .
```
Indeed all moments through degree $er-2$ except those in (1)
vanish by summing over the roots of unity. For $r\ge2,\ e\mid p-1$,
$a_i\in\mathbb F_p^\times$, and $h<p$, positivity of this
count decides the prescribed-type existence question of
Bouw, Wewers and Zapponi, Problem 3.2, in the primitive cyclic
case with rotation order $e$ (see [sources](sources.md)).
The differential is logarithmic because its poles are simple with
residues in the prime field. The unique zero has order $er-2$
at infinity if $er>2$. For $r=1$ the equations are empty and
$M_e=1$; this is outside their Definition 3.1, and $e=2,r=1$
has no positive-order zero. No enumeration of unlabelled
isomorphism classes is asserted.

Our phase convention fixes the pole **and** its residue: at
$\xi x_i$ the residue is $\xi a_i$. Indeed the single-orbit
summand is $e a_i x_i^{e-1}dz/(z^e-x_i^e)$; divide its numerator
by $e(\xi x_i)^{e-1}$. This agrees with the pullback character
$\sigma^*\omega=\xi\omega$ for $\sigma(z)=\xi z$. The inverse
exponent printed after the displayed differential in BWZ Section 3
does not give its literal residue at the displayed pole. One can
invert the indexing generator at both places, not at just one.
The additional common scaling of all residues used for comparisons
in [extremal.md](extremal.md) preserves the equations; it is not
part of the type equivalence in BWZ Definition 3.1.

For $r\ge2$ in characteristic zero this problem belongs to the scope of Chen,
Gendron, Prado and Tahar, Theorem 1.6. Indeed the $e$-th power
of the form descends by $z\mapsto z^e$ with orders
$(er-e-1,1-e,(-e)^r)$. The two exceptional orders are prime
to $e$, and the downstairs $e$-residues are $a_i^e$.
Conversely the cover $z\mapsto z^e$ gives a root of the downstairs
form, and the prescribed residue picks a representative in each
orbit. For $e\ge3,\ r\ge2$ these orders avoid all the exceptions
of Gendron and Tahar, Theorem 1.6: the order $1-e$ is negative,
whereas the listed exceptions have no negative exceptional order
other than $-1$. Thus existence over the complex numbers is already
known. Our concern is the direct computation in positive
characteristic, including resonance patterns which cannot be lifted
to characteristic zero. See [the character comparison](character.md)
for all-order existence when $e\ge3$, and [uniform bounds](positivity.md)
and [transfer](transfer.md) for estimates of the normalized count.

## 1. Formula

Put $G_d=\prod_{j=1}^d(ej-1)$, including $G_0=1$.
For a nonempty block $B\subseteq[r]$ set
```math
 z_B=\#\{(\xi_i)_{i\in B}\in\mu_e^B:\sum_{i\in B}\xi_i a_i=0\}
          /e,\qquad T_B=(|B|-1)!\,z_B .
```
The division takes the free quotient by common phase. Equivalently
the phase at the first index is 1. In particular $T_{\{i\}}=0$.
Sum over all subsets $C\subseteq[r]$ and unordered partitions
$\pi$ of the complement into $s$ nonempty blocks. Then
```math
 \boxed{\displaystyle
 h M_e(a)=\sum_{C,\pi} G_{|C|}(-h)^s \prod_{B\in\pi}T_B .}     \tag{2}
```
This is an identity of integers. The term $C=[r]$ gives generic
degree $G_{r-1}$ after division by $h$. For $r=2$ the answer
is $e-1-z_{\{1,2\}}$, in agreement with the single equation.
For $r=3$ the answer is
```math
 (e-1)(2e-1)-(e-1)\sum_{|B|=2}z_B-2z_{[3]} .
```

## 2. A generic degree with a central pole

We need an outer problem of total order $er$, with a central
pole of order $ed$ at 0 (absent if $d=0$) and $s\ge1$
orbits of orders $b_1,\ldots,b_s$, $d+\sum b_i=r$.
Prescribe residues $A_i$ at representatives $y_i$ in
```math
 \frac{c\,dz}{z^{ed}\prod_i(z^e-y_i^e)^{b_i}} .
 \tag{3}
```
At $\xi y_i$ the residue is $\xi A_i$; the central residue
is zero. If no nonempty phased subsum of $A$ is zero, the number
modulo dilation is
```math
 H_s=\prod_{j=1}^{s-1}(h-ej)=G_{r-1}/G_{r-s}.                \tag{4}
```

Here are details including the boundary of the projective equations.
Write $Q(z)=z^{ed}\prod_i(z^e-y_i^e)^{b_i-1}$. Take
```math
 f_j(0)=0,\qquad f'_j(z)=z^{ej-2}Q(z),\quad 1\le j<s .
```
Integration uses only degrees up to $e(r-1)-1$, invertible under
our hypothesis. Then $f_j(\xi z)=\xi^{-1}f_j(z)$.
The residue theorem applied to $f_j$ times (3) gives homogeneous
equations $\sum_i A_i f_j(y_i)=0$ of degrees $e(r-s+j)-1$.
Indeed at a nonzero pole the test function is constant modulo the
pole power, and at the centre it vanishes to sufficient order.

Conversely let the distinct nonzero orbits among the coordinates
number $t$. A polynomial of degree at most $er-2$ with
character $-1\bmod e$ and derivative divisible by $Q$ is in
the span of the displayed $f_j$: differentiate and compare degrees
and characters. There is no constant term or inseparable ambiguity.
At a boundary point $1\le t<s$, for each nonzero representative
one can prescribe its value arbitrarily and the corresponding
phase-related values on its orbit, with all higher jets through
order $\operatorname{ord}_y Q$ zero. At 0 prescribe the zero
jet through order $\operatorname{ord}_0 Q$. The total number of
conditions is
```math
 e(r-s)+et+1\le er-e+1 .
```
Hermite interpolation gives degree at most $er-e\le er-2$.
Uniqueness in degree below the number of conditions gives the
required character, so all phased sums on the nonzero orbits must
vanish, a contradiction. At an interior point the $s-1$ evaluation
rows have rank $s-1$: a linear combination vanishing on all orbits
would vanish to multiplicity $b_i$ on each and at least $ed$
at zero. Thus the residue vector of the unit-numerator form spans
their kernel, being nonzero by [the primitive argument](inertia.md).
The equations recover (3) with a unique numerator.

The Jacobian of the residue map in the numerator and the $s-1$
free representatives is invertible. Indeed a variation with zero
representative residues has all residues stationary. By the local
coordinate argument of [inertia.md](inertia.md), it is affine, and
compatibility with the rotation kills translation. Fixing a nonzero
representative kills dilation. The same argument works in characteristic
zero; the case of just two poles is immediate. The evaluation rows
have full rank locally, so their equations simply express proportionality
to the actual residue vector, also infinitesimally. This proves
reducedness. Projective Bezout gives (4), including $s=1$.

## 3. Positive collision recursion

For an ordinary block $B$ of size $b\ge2$, put
```math
 D_B=\sum_{\text{balanced phases mod common phase}}
     (b-1)\,M_{\rm ord}((\xi_i a_i)_{i\in B}),
```
where $M_{\rm ord}$ is the labelled simple-pole count in (7) of
[inertia.md](inertia.md), or the characteristic-zero formula of
Chen and Prado. Set $D_{\{i\}}=0$. Write
$A_C=(e|C|-1)M_e(a|_C)$ for nonempty $C$, $A_\varnothing=1$.
Then
```math
 G_r=A_{[r]}+
 \sum_{C,\pi:\,s\ge1} h^{\underline{s},e} A_C
                  \prod_{B\in\pi}D_B,\qquad
 h^{\underline{s},e}=\prod_{j=0}^{s-1}(h-ej).                \tag{5}
```

**Proof.** Deform $a_i$ to $a_i+\epsilon l_i$ over the
Laurent series field, choosing the $l_i$ so that no nonempty
phased subsum vanishes. The phases are constants. The generic
cardinality is $G_{r-1}$ by (4). Normalize a representative
of maximal absolute value to 1 and reduce. Either there are
no collisions, giving $M_e(a)$ simple branches, or the central
cluster consists of all $e$ translates of the indices in $C$,
and the nonzero clusters form $s$ free orbits. There is at least
one nonzero orbit. Inside each such orbit take the cluster containing
the unrotated first index of its block. It contains precisely one
translate per index in that block and determines its phase pattern.
Use in advance the first such representative to fix the outer scale.

The valuation and remainder argument of Sections 2-3 of
[inertia.md](inertia.md) works over this discretely valued field,
with uniformizer $\epsilon$. A collision makes the outer numerator
have positive valuation. Nonzero clusters therefore have balanced
phases and their sums have valuation one; the centre sum is identically
zero. Thus the outer numerator has valuation one and no inner level
can itself have a collision. The reduced outer residues at the
representatives are the corresponding phased sums of the $l_i$.
They have no phased resonance, by disjointness of blocks. Formula
(4) applies with $d=|C|,\ b_B=|B|$.

For clarity, the lifting multiplicities are as follows. At a nonzero
cluster use its chosen first leaf as moving centre and a second leaf
to set its inner scale. Fix the inner coordinates of these leaves
to $0,1$. All rotated clusters are then determined. For a nonempty
central cluster use zero as centre and its first representative as
scale, fixing that inner representative to 1. For each cluster of
mass $b$, including the centre of mass $e|C|$ if present,
the scale is $\epsilon^{1/(b-1)}$ times a unit. After a common
root extension, take the variables to be the outer numerator divided
by $\epsilon$, the $s-1$ free outer centres, and these scale units
and inner coordinates. At a nonzero cluster impose its residue sum
divided by $\epsilon$ and all but one of its leaf residues. At the
centre impose all representative leaf residues. The outer equations
are regular by taking remainders, as in Section 3 of the inertia
note; the leaf equations are regular after cancelling scale powers.
On reduction the first block of equations gives (3), and the other
blocks give the independent inner problems. Their numerators are
nonzero outer constants times the corresponding scale unit to
the power $1-b$. Each has $b-1$ simple choices, since
$1\le b-1\le er-2$. The block Jacobian is invertible by the
ordinary and rotating local coordinate arguments. Hensel lifting
thus gives exactly one solution per choice; recovery of the original
representatives recovers all parameters. In particular, there is
**one** scale factor per orbit of clusters, not $e$ independent
ones. This gives (5) after multiplication by $h$.

## 4. Inversion

Expanding the ordinary formula on the phases of one block gives
```math
 D_B=\sum_{\tau\vdash B} \big(e(1-|B|)\big)^{|\tau|-1}
                              \prod_{U\in\tau} T_U .         \tag{6}
```
Each phased refinement has $e^{|\tau|-1}$ choices of relative
phases. Formula (6) also gives zero for a singleton.

Substitute the proposed expression (2) for the $A$'s in (5)
and (6) for the $D$'s. Fix a final central subset $C_0$ and
$q$ other blocks of sizes $b_1,\ldots,b_q$; factor out
$G_{|C_0|}\prod T_B$. Let $S\subseteq[q]$ consist of those
blocks which came from noncentral blocks of (5) and put
$b_S=\sum_{i\in S}b_i$. Grouping them into their original
noncentral blocks contributes
```math
 \sum_{\sigma\vdash S} h^{\underline{|\sigma|},e}
      \prod_{U\in\sigma}\big(e-e b_U\big)^{|U|-1}
       =h(h-e b_S)^{|S|-1}.                                 \tag{7}
```
For the empty set both sides are 1. To prove (7), extract
$e^{|S|}$ and use the rooted-tree colouring identity of
[inertia.md, Section 4.1](inertia.md) with root weight $h/e$
and other weights $-b_i$. The identity first holds for positive
integer root weights and then as a polynomial.

The other $q-|S|$ blocks come from the central subset in (5),
so give $(-(h-e b_S))^{q-|S|}$. This convention includes the
empty central subset, when the exponent is zero. For $q\ge1$
the total coefficient is
```math
 h\sum_{S\subseteq[q]}(-1)^{q-|S|}(h-e b_S)^{q-1}=0 ,
```
the $q$-fold difference of a polynomial of degree $q-1$.
Only $q=0$ survives with contribution $G_r$. This proves
(2) by the triangular recursion.

## 5. Checks and scope

[rotation_check.py](rotation_check.py) compares (2) and (5) and
independently computes some affine degrees from (1) with $x_1=1$.
It inverts only $\prod_{i>1}(1-x_i^e)$. Any boundary solution
would have at most $r-1$ distinct nonzero powers, so Vandermonde
would force the isolated first orbit to have zero residue. Thus this
smaller saturation suffices. Results: [rotation.json](rotation.json).

**A pattern which cannot be lifted.** Take $e=3,\ p=13,\ r=4$,
$a=(1,2,4,7)$, with $\zeta=3\bmod13$. The phase counts
$\sum_{|B|=b}z_B$ for $b=2,3,4$ are $2,4,3$, with disjoint
balanced pairs. Thus (2) gives $80-20-16-18+11=37$, also the
degree of the saturated ideal. Already four of the relations,
writing $A,B,C,D$ for the entries, are incompatible in characteristic
zero:
```math
 A+\zeta C=B+\zeta^2D=A+B+\zeta^2 C=B+C+D=0.
```
The first three imply $B=(\zeta-\zeta^2)C,\ D=-\zeta B$;
the fourth then gives $(1-3\zeta^2)C=0$. The coefficient has
cyclotomic norm 13. Thus lifting this entire resonance pattern and
invoking only a complex count is not a valid proof of the example.

The alternating formula alone does not show nonvanishing. The
[positive comparison](character.md) requires $e\ge3$.
For example $e=2,\ r=3,\ p=5$ gives only empty
fibres; here $h=p$, outside the prime-to-$p$ conductor problem
but inside the counting theorem. For $e=2,\ r=4,\ p=11$, both
empty and nonempty fibres occur with $h<p$.
