# Large-prime inertia from balanced clusters

Here the labels, including labels on equal weights, are retained
unless indicated otherwise. The construction works even when some
proper partial sums vanish **over the integers**.

## 1. The local statement

Let $w_1,\ldots,w_n$ be nonzero integers of total sum zero, $n\ge2$.
Write $w_I=\sum_{i\in I}w_i$ and $F(w)$ for the labelled affine
classes of distinct points satisfying
```math
 \sum_i\frac{w_i}{z-x_i}=\frac{c}{\prod_i(z-x_i)}.
```
We study the Galois action on this finite set and on any equivariant
quotient of it. In particular one can forget the labels of repeated
weights to obtain the objects of a Davenport-Zannier passport.

**Large-prime theorem.** Suppose $p>n-2$. Inertia on $F(w)$ is
tame, of order dividing $\operatorname{lcm}(1,\ldots,n-2)$
(empty lcm one). It is trivial if every proper subset sum divisible
by $p$ is zero already in $\mathbb Z$. More precisely, the
following finite prescription gives the inertia cycles on labelled
objects. All valuation statements use $v(p)=1,\ v(0)=+\infty$.

Take unordered rooted trees with the given labelled leaves, no
unary nodes, and identify a node with the set of its leaves. Write
$n_v=|v|$. For every internal vertex $v$, let
```math
 C_v=\min_{u\text{ child of }v} v_p(w_u).
```
Discard trees with any infinite $C_v$, or with
$C_v\le C_u$ on any edge $v\to u$ between internal vertices.
For such an edge put
```math
 \lambda_u=\frac{C_v-C_u}{n_u-1}.
```
At each internal vertex solve over $\overline{\mathbb F}_p$
```math
 \operatorname{Res}_{Y=y_u}\frac{\gamma_v\,dY}
     {\prod_{t\text{ child of }v}(Y-y_t)^{n_t}}
       =\overline{p^{-C_v}w_u}.                              \tag{1}
```
The $y_u$'s must be distinct, $\gamma_v\ne0$; fix two ordered
child centres to $0,1$ by a deterministic rule on labels.
Write $M_v$ for the number of solutions. Then this tree contributes
```math
 \left(\prod_{v\ {\rm internal}} M_v\right)
 \left(\prod_{u\ {\rm internal,\ nonroot}}(n_u-1)\right)       \tag{2}
```
objects. All its labelled cycles have length
```math
 e=\operatorname{lcm}_{u\ {\rm internal,\ nonroot}}
                   \operatorname{den}(\lambda_u).             \tag{3}
```
For quotients one must take the action on equivalence classes;
merely dividing cycle counts by the order of a relabelling group
can fail. The explicit example below exhibits this issue.

**All-prime corollary.** The discriminant of each individual orbit
field (the fixed field of a point stabilizer) is supported on the
primes
```math
 \{p:p\mid w_I\text{ for some }0\ne w_I,\ \varnothing\ne I
                                      \subsetneq\{1,\ldots,n\}\}.
```
Indeed the existence of an orbit implies a nonempty fibre. The
[integer relations theorem](support.md) then supplies such a sum for
every $p\le n-1$; above this range use the large-prime theorem.
Since scaling does not affect the fibre, the weights may first be
divided by their common gcd. No assertion of tameness at the small
primes is needed.
This includes the moduli fields of the corresponding unlabelled
trees. It is an upper bound on support, not equality. The theorem
does not bound the index of a particular polynomial generator.

## 2. Two facts in residue characteristic

For a vertex of size $s\le n$ with $k\ge2$ children of orders
$a_i$ summing to $s$, consider the unit-numerator differential
$\eta=dY/\prod(Y-y_i)^{a_i}$.

First, its residues cannot all vanish. If a child is a singleton
this follows from its simple pole. Otherwise $a_i\le s-2<p$.
Partial fractions with zero residues would give a rational primitive
vanishing at infinity, with pole divisor of degree at most $s-k$.
Its vanishing order there would be at least $s-1$: any lower first
order $r$ satisfies $1\le r\le s-2<p$, so differentiation
cannot kill that leading term. This is impossible.

Second, the $k-1$ independent residues of $\gamma\eta$ have
invertible Jacobian in $\gamma\ne0$ and the $k-2$ free centres.
For $k=2$ this is the first fact. Otherwise $a_i\le s-2<p$.
A variation with zero residues has pole orders at most $a_i+1$;
it integrates by partial fractions, since $1,\ldots,a_i$ are
invertible. The same infinity argument puts the primitive in the
form $(A Y+B)/\prod(Y-y_i)^{a_i}$. Comparing the highest pole
coefficients gives $\dot y_i=-(A y_i+B)/\gamma$. The two fixed
centres force $A=B=0$, then $\dot\gamma=0$. Thus (1) has
finite reduced fibres. This proof also covers $p=n-1$; it never
divides by $n-1$.

## 3. Recovering the tree and the scales

Embed the algebraic solutions in $\overline{\mathbb Q}_p$.
Normalize a configuration to diameter one. Group leaves by equality
of reduction; inside each nonsingleton group normalize by its own
diameter and repeat. This gives a unique tree. In each internal
vertex choose a representative leaf recursively from the first
child, and use the representative of the second child to set the
scale $\rho_v$, the difference of their positions. Write $x_v$
for the first position, and normalize the root to $x_v=0,\rho_v=1$.
In the coordinate $Y=(z-x_v)/\rho_v$ the differential is
```math
 c_v\,
 \frac{E_v(Y)\,dY}{\prod_{i\in v}(Y-(x_i-x_v)/\rho_v)},\quad
 c_v=\frac{c\rho_v^{1-n_v}}{\prod_{j\notin v}(x_v-x_j)},\quad
 E_v(Y)=\prod_{j\notin v}
       \left(1+\frac{\rho_v Y}{x_v-x_j}\right)^{-1}.         \tag{4}
```
The exterior ratios have positive valuation. The sum of residues
in a child divided by $c_v$ is integral and reduces to the
corresponding residue of $\eta$. To justify this without using
complex contours, take the monic polynomial of that child's points
in the $Y$-coordinate. Modulo this polynomial all other denominator
factors are units, by disjoint reductions. The coefficient of degree
one below its degree in the reduced remainder of their inverse
is exactly the sum of the child's residues, by partial fractions
at infinity. This operation commutes with reduction even when all
points of the child become one multiple pole.

By the first fact in Section 2, at least one such normalized sum
is a unit. Hence $v_p(c_v)=C_v$ and its normalized reduction is
$\gamma_v$ in (1). For an internal child $u$, (4) gives
```math
 \frac{c_u}{c_v}=
 \left(\frac{\rho_u}{\rho_v}\right)^{1-n_u}
 \prod_{j\notin v}\frac{x_v-x_j}{x_u-x_j}
 \prod_{j\in v\setminus u}\frac{\rho_v}{x_u-x_j}.            \tag{5}
```
The two products are units. Thus $v_p(\rho_u/\rho_v)=\lambda_u>0$;
the prescribed constraints are necessary.

## 4. Reconstruction and inertia

Choose $\pi^e=p$ with $e$ as in (3), and a finite unramified
extension containing lifts of all the residue data used below and
the $e$-th roots of unity. The extension by $\pi$ is tame
since $n_u-1\le n-2<p$ at every proper internal vertex.
Write
```math
 c_v=p^{C_v}\Gamma_v,\qquad
 \rho_u/\rho_v=\pi^{e\lambda_u}T_u .
```
The free child centres in the parent coordinate and the units
$\Gamma_v,T_u$ are now variables. Starting at the root, each
child representative is obtained by adding its local centre
times the parent's scale. All differences between distinct leaves
are their least common ancestor's scale times a unit.

Impose (5) after cancellation of the powers of $\pi$, and all
but one of the child residue sums at each vertex from (4), divided
by $p^{C_v}$, with targets $p^{-C_v}w_u$. These are integral
regular equations in the indicated neighbourhoods: the exterior
ratios in (4) and (5) are products of scale ratios times units,
and the remainder construction in Section 3 inverts only unit
resultants. With (5) in force the omitted equations follow by
addition, from the root downwards. In reduction the targets at
each vertex sum to zero, since the parent has strictly larger
$C$, or the vertex is the root.

Modulo $\pi$ the residue equations become the independent systems
(1), and the remaining equations are
```math
 \overline T_u^{\,n_u-1}=
 \frac{\gamma_v}
 {\gamma_u\prod_{t\ne u}(y_u-y_t)^{n_t}}                    \tag{6}
```
with $t$ running over the siblings. Each right side is nonzero.
The Jacobian is block triangular, with the invertible residue
Jacobians followed by simple power equations. Hensel's lemma
therefore gives exactly one lift per choice, also uniquely in any
further finite extension. The positions recover the chosen centres,
scales and normalized numerators, so no two choices are identified.
Conversely Section 3 recovers such data from every solution.
This proves (2).

A tame generator acts by $\pi\mapsto\zeta_e\pi$ over the maximal
unramified extension. With the reference $\pi$ held fixed, the
reduced parameters of the conjugate have the same (1) and
$\overline T_u\mapsto\bar\zeta_e^{e\lambda_u}\overline T_u$.
The order of this simultaneous rotation is $e$; none of the
coordinates vanishes. This proves (3). It also gives the asserted
bound on inertia, including on all equivariant quotients. If
there is any internal edge, the root has $C_{\rm root}>0$,
so some child has a nonzero sum divisible by $p$. Otherwise
all cycles have length one. An orbit field is unramified when
inertia acts trivially on its embeddings, proving the large-prime
part of the support claim.

### 4.1. Evaluating the vertex counts without solving equations

Here is a positive-characteristic version of the characteristic-zero
count of Chen and Prado, Theorem 1.2 (see [sources.md](sources.md)).
Take $k\ge2$ labelled poles of orders $a_i$, total $s=\sum a_i$,
with residues $r_i\in\overline{\mathbb F}_p$ summing to zero,
and $p>s-2$. Allow zero entries. Normalize the unique designated
zero to infinity as in (1). For $B\subseteq\{1,\ldots,k\}$ put
$s_B=\sum_{i\in B}a_i$, $T_B=(s_B-1)!/(s_B-|B|)!$.
The geometric number of solutions, counted as an **integer**, is
```math
 M(a,r)=
 \sum_{\pi\ {\rm balanced}}
 (-1)^{|\pi|-1}(s-1)^{|\pi|-2}\prod_{B\in\pi}T_B,            \tag{7}
```
where balanced means every block sum of residues vanishes in the
residue field. In the one-block term the exponent $-1$ cancels
the factor $s-1$ in $T_{\rm all}$. The formula does not use
division in the residue field. In particular (1)-(3) reduce to
integer operations on weighted subsets and partitions.

**Proof.** First suppose there are no proper zero sums. Lift the
residues to an unramified characteristic-zero field with total sum
zero. The generic fibre has $H_k=(s-2)!/(s-k)!$ points by the
characteristic-zero degree theorem of Gendron and Tahar. The lifts
can be chosen algebraic over $\mathbb Q$ by using roots of unity
and their sums. The argument in Sections 2-4 applies also to
higher input pole orders: use $s_v=\sum_{i\in v}a_i$ in place
of $n_v$, and include each exterior factor in (4)-(5) with its
order as exponent. In the remainder argument take the child
polynomial with the same multiplicities. The leaf equations now
specify residues at higher poles. These are the only changes, since
there are still $k-1$ independent residue equations. A collision
would force all root child sums to vanish in reduction, impossible.
The local coordinate lemma lifts every reduced solution uniquely,
so the nonresonant count is $H_k$ also in characteristic $p$.

In general choose the lift so that **each** proper partial sum
vanishing modulo $p$ has valuation exactly one. After a first
lift, adding $p$ times an arbitrary sum-zero vector avoids finitely
many affine hyperplanes over the algebraic closure of the residue
field; a finite unramified extension suffices. This does not assume
that the original pattern of zero sums is realizable over $\mathbb C$.
Any collision has root value 1, and every internal child must have
value zero; no further internal levels can occur. For a balanced
partition into $t\ge2$ root children, the outer residues (divided
by $p$) are nonresonant, since partial unions are again proper
balanced subsets. The outer count is $H_t=(s-2)!/(s-t)!$.
Each nonsingleton child has its original reduced residues, with
count $M_B$ and scale multiplicity $s_B-1$. If those residues
are all zero, its count is zero by Section 2, as is required for
the impossible value-zero child. A singleton contributes 1, even
at a higher pole. Thus
```math
 H_k=M(a,r)+\sum_{\substack{\pi\ {\rm balanced}\\|\pi|\ge2}}
           H_{|\pi|}\prod_{B\in\pi}D_B,\qquad
 D_B=\begin{cases}1&|B|=1,\\ (s_B-1)M_B&|B|>1.\end{cases}    \tag{8}
```
This includes the case where every residue vanishes, for which
the uncollapsed contribution is zero. For proper internal children
$s_B-1\le s-2<p$, exactly what the scale equations need.

Induct on $k$, substituting (7) on all proper blocks of (8),
and the proposed (7) for the uncollapsed term. For a fixed balanced
refinement with $q$ blocks of masses $b_1,\ldots,b_q$, remove
its common product of $T$'s. Its coefficient on the right is
```math
 \frac{1}{s(s-1)}
 \sum_{\sigma\vdash [q]}s^{\underline{|\sigma|}}
 \prod_{U\in\sigma}\left(1-\sum_{i\in U}b_i\right)^{|U|-1},
 \qquad s=\sum_i b_i,                                      \tag{9}
```
where $\sigma$ ranges over set partitions and the underline is
a falling factorial. This uses $H_1=1/(s-1)$ for the
uncollapsed term, with the singleton convention $T_{\{i\}}=1$.

To evaluate the sum, take rooted trees on $0,1,\ldots,q$,
oriented towards 0, with each edge weighted by the variable of
its parent. Give the root weight $s$ and the other vertices
weights $-b_i$. By the Pruefer code their total weight is
$s(s-\sum b_i)^{q-1}$. Equivalently colour each edge entering
the root in one of $s$ ways instead of its weight factor $s$.
Give a vertex the colour of the last edge on its path to the root.
For a fixed nonempty colour class $U$, the possible subtrees
on $U\cup\{0\}$ have root weight 1, hence weight sum
$(1-\sum_{i\in U}b_i)^{|U|-1}$ by the same code. Assigning
distinct colours to the classes gives precisely the sum in (9).
It vanishes for $q>1$; for $q=1$ the coefficient is $1/(s-1)$.
Hence the sole surviving term is $H_k$. This proves (7).

**Sharpness for finite fibres.** At the excluded boundary $p=s-2$
the geometric fibre need not even be finite. For any prime $p$
take $p+2$ simple poles of residues $1^{p+1},-1$ in characteristic
$p$, distinguishing the last label also when $p=2$. Place that
label at zero and the others at the roots of
$F(X)=X^{p+1}+aX+1$. They are nonzero and distinct because
$XF'-F=-1$. In fact
```math
 \frac{F'}{F}-\frac1X=\frac{-1}{XF}.
```
An affine equivalence fixing the last pole is a dilation, and
the constant coefficient restricts it to a $(p+1)$-st root of
unity. Thus infinitely many inequivalent configurations occur as
$a$ varies. This is a sharpness assertion for (7), not an assertion
that all characteristic-zero specializations at smaller primes are wild.

## 5. The prime $p=2m+5$ in the two-triple family

Return to $w=(3,1,-3,-3,2^{m+1},(-2)^m)$, with exponents
denoting counts. Assume $p=2m+5$ is prime. The only subsets of
nonzero sum divisible by $p$ are
```math
 I=(3,2^{m+1}),\qquad J=(1,-3,-3,(-2)^m).
```
Indeed the total positive mass is $p+1$; to obtain $p$ one
must omit just the positive 1. Neither block has a proper nonempty
zero sum modulo $p$. In any collision the root needs both blocks,
so there is exactly one possible nontrivial tree: the two clusters
$I,J$ with singleton children. Their sizes are $m+2,m+3$,
and the two scale valuations are $1/(m+1),1/(m+2)$.

At the root the two-centre solution is unique. Each inner fibre of
size $s$ has $(s-2)!$ labelled solutions by the moment equations
and projective Bezout: the Vandermonde exclusion of coincidences
works by nonresonance, and $s-2<p$ gives invertible Jacobian.
Thus there are
$m!(m+1)!(m+1)(m+2)$ labelled colliding solutions. The number of
colliding unmarked objects is $c_m=(m+1)(m+2)/2$.

To take the quotient, place the black 3 and black 1 at $0,1$.
For each cluster put its distinguished black root at local zero.
Instead of fixing a second centre, absorb the scale root in (6)
into the reduced inner positions. This fixes the inner numerator
to a specified nonzero constant (the root numerator divided by
the exterior factors). Thus inertia rotates the positions by a
primitive root of order $m+1$ for $I$ and $m+2$ for $J$.
The two rotations are independent as the orders are coprime.
For $I$ the $m+1$ ordinary positions form one regular polygon:
their power sums of orders $1,\ldots,m$ vanish, so Newton's
identities give a polynomial $X^{m+1}-b$; the fixed numerator
determines $b$. Its rotation is invisible after forgetting labels.

Put $L=m+2$. For $J$ the action on **marked** objects is free
under the order-$L$ rotation, since a nonzero specified white
position must be fixed. On unmarked objects the only possible
nontrivial stabilizer is the order-two rotation interchanging the
two whites of weight $-3$. It requires $m=2r$. Up to scalar
there is then exactly one such inner configuration. Indeed the
positions are $0,\pm1,\pm z_1,\ldots,\pm z_r$, and the even
moments require
```math
 -6-4\sum_{j=1}^r (z_j^2)^l=0,\qquad 1\le l\le r .
```
Newton's identities determine the multiset of squares uniquely,
and give existence by taking the roots of the resulting polynomial.
They are nonzero, distinct and different from 1: otherwise the
moments including order zero for the collapsed list
$(1,-6,(-4)^r)$ at $0,1,z_j^2$ would force a proper vanishing
subsum by Vandermonde, impossible by nonresonance of $J$.
Adjusting scale to the prescribed numerator gives one orbit of
length $L/2$ in this case.

The noncolliding objects and their markings are unramified.
Consequently the action on the **colliding part only** is

| parameter | unmarked inertia cycles | marked inertia cycles |
|:--|:--|:--|
| $m$ odd | $(m+2)^{(m+1)/2}$ | $(m+2)^{m+1}$ |
| $m$ even | $(m+2)^{m/2},\,((m+2)/2)^1$ | $(m+2)^{m+1}$ |

Cycle exponents denote multiplicities. For the etale algebras of
objects and markings (products of orbit fields), tame discriminant
exponents are the dimension minus the number of inertia orbits.
They are respectively
```math
 c_m-\lceil(m+1)/2\rceil,\qquad (m+1)^2.
```
The first is always even. For even $m$ the marked permutation
is odd, so the flip sum is odd over an even base permutation.
If $G_m=S_{N_m}$, this forces $W(B_{N_m})$ for these even
indices. This last implication does not establish the base group.
The formula also recovers $v_p(\mathcal D_m)=m+1$ independently:
the white distance has valuation $1/(m+2)$ on all $c_m$
colliding objects and zero elsewhere in the chosen normalization.

## 6. Two polynomial checks

The certificates in [local.json](local.json) are recomputed by
[local_check.py](local_check.py) from polynomial coefficients.

**A nested tree at 5.** Take $w=(1,4,20,2,-27)$ and
$A=\{1,4\}, B=\{20\}, C=\{2,-27\}$, naming leaves by weight.
Their sums are $5,20,-25$. Over $\mathbb Q$ there is no proper
zero sum, so the labelled count is six. Three trees suffice to
account for this entire number:

* Root children $A,B,C$, splitting each pair into leaves.
  The root has $C_{\rm root}=1$. Put $A,C$ at $0,1$;
  the zero residue at $C$ forces $B$ to be at $3/2\bmod5$,
  since $2+1/(1-y_B)=0$. The simple residue fixes the numerator.
  The pair scales have integral valuations. This gives one fixed point.
* Root children $A\cup B,C$, with $A\cup B$ split into $A,B$.
  The root has value 2, the triple has value 1 and the pairs
  have value zero. Each two-centre problem has one solution.
  The triple has scale valuation $1/2$ relative to the root,
  and the remaining scales have integral relative valuations.
  This gives one 2-cycle.
* Root children $A\cup C,B$, splitting the four-leaf child into
  singletons. Its reductions have weights $1,-1,2,-2$; the first
  two moments give the unique positions $0,1,3/4,1/4\bmod5$
  after fixing the first two. The relative scale has valuation
  $1/3$, giving one 3-cycle.

Independently normalize the five positions to
$0,x,z,1,(4x+20z+2)/27$. Eliminating $x$ from the remaining
two moments gives the separable sextic
```math
 15120z^6-60480z^5+117900z^4-133976z^3+94194z^2-37800z+6615 .
```
The leading coefficients in $x$ are nonzero constants and
nonresonance excludes coincidences. Its lower Newton hull has
vertices $(0,1),(2,0),(3,0),(6,1)$. Each segment's horizontal
length equals the denominator of its slope, forcing one inertia
cycle per segment and recovering $2,1,3$.

**The passport polynomials.** For $m=0,1,3,4$ the prime $2m+5$
occurs in the table of available projections. The nonunit roots of
$H_m$ all have valuation $2/L$, with $L=m+2$, and their
number is $c_m$. The unit residual polynomial is squarefree.
Write $2/L=b/e$ in lowest terms and $\pi^e=p$. In the reduction
of $p^{-m-1}H_m(\pi^b Y)$ all roots are simple except at $m=4$.
There are then three simple and six distinct double roots. The
coefficient of $\pi$ is prime to the double-root factor, as
verified by the gcd in the script. At each double root translation
by an unramified lift therefore gives a constant term of valuation
one in $\pi$, a linear coefficient divisible by $\pi$, and
a unit quadratic coefficient. This gives two lifts separated at
order $\pi^{1/2}$, interchanged by inertia over the tame field.
Since the original valuation forces degree divisible by $e$,
the simple and double roots give lengths $e$ and $2e$. At 13
these are one 3-cycle and two 6-cycles. For the markings,
$\sqrt y$ has valuation $1/L$; a tame extension of degree
$L$ suffices since units have square roots over the maximal
unramified base. Thus all nonunit marked cycles have length $L$.
