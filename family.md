# Plane trees, conjugation and marked Galois groups

For $m\ge0$ put $d=2m+6$. Let $\Omega_m$ be the normalized
pairs of [pell.md](pell.md), over $\overline{\mathbb Q}$.
Write $N_m=|\Omega_m|$. A marking chooses one of the two white
triple roots $r,s$. There are three different groups here:

* the monodromy of **one map**, on its $d$ sheets;
* the arithmetic image $G_m$ on the $N_m$ pairs;
* the arithmetic image $\widetilde G_m$ on their $2N_m$ markings.

The first of these is not a substitute for the second.

## 1. Enumeration and the real place

The map $P/Q$ has fibres of types $(3,2^{m+1},1)$,
$(3,3,2^m)$, $(d-2,1,1)$ above $0,\infty,1$, respectively.
For the last type, the two remaining points have to be simple:
the ramification already used is
$(d-m-3)+(d-m-2)+(d-3)=2d-2$.
The point of index $d-2$ fixes infinity in the source, and the
black triple and black simple point fix $0,1$. Conversely these
normalizations give a unique such monic pair from a map up to
source isomorphism. Finiteness and algebraicity also follow from
the simple-pole equations in [residue-norm.md](residue-norm.md).

By the dessin correspondence, after exchanging the target values
$1,\infty$, these maps correspond to bicoloured plane trees with
positive integral edge weights and the indicated weighted vertex
degrees. The two small faces give the two extra edge units on
collapsing parallel edges; inflation reverses this operation.
See [the source notes](sources.md). Conjugation reverses all cyclic
orders. The unique black simple leaf roots the tree and rules out
any nonidentity orientation-preserving automorphism: fixing its edge
determines every cyclically ordered neighbour list in turn.

There are $2m+5$ vertices, hence $2m+4$ tree edges. The excess
of total weight over this is two. A weight-three edge would use up
both endpoints and disconnect the rest, so there are two weight-two
edges, necessarily disjoint. Neither can join two vertices of
weighted degree two. Denote the black triple vertex by $X$ and
the two white triple vertices by $Y,Z$, without ordering them.

1. **Path.** One double edge joins two triple vertices. The other
   joins the remaining white triple to a black double leaf. All
   ordinary degrees are at most two. Number positions on the path
   $0,\ldots,2m+4$ from the black simple leaf. The last edge is
   double and the internal double edge starts at one of
   $1,\ldots,2m+1$. All $2m+1$ paths are fixed by reflection,
   with both white triples fixed.
2. **Black centre.** Both double edges join white triples to black
   double leaves. The three chains of unit edges from $X$ to the
   black simple leaf and the two white triples have lengths
   $2i,2j+1,2k+1$ with $i\ge1,\ j,k\ge0,\ i+j+k=m$.
   Starting at the simple-leaf arm specifies the cyclic order; there
   are $m(m+1)/2$ ordered triples. Reflection fixes precisely
   $j=k$, giving $\lceil m/2\rceil$ trees, all exchanging the
   white triples.
3. **White centre.** The endpoints of the two double edges include
   $X$ and one white triple, each attached to an ordinary double
   leaf. The other white triple is the centre. The unit chains to
   the black simple leaf, $X$, and the other white triple have
   lengths $2i+1,2j+1,2k$, $i,j\ge0,\ k\ge1,\ i+j+k=m$.
   The three arm types are distinct. Both cyclic orders occur,
   giving $m(m+1)$ objects, none fixed by reflection.

Thus the total, the real count, and the real count exchanging the
two white roots are respectively

```math
 N_m=\frac{(3m+1)(m+2)}2,\qquad R_m=2m+1+\lceil m/2\rceil,\qquad
 C_m=\lceil m/2\rceil .
```

Nonreal pairs occur with their conjugates, whose product of
discriminants is positive. A fixed object has negative discriminant
exactly when the white triples are exchanged. Hence
$\operatorname{sgn}\mathcal D_m=(-1)^{C_m}$.
In particular $m=3$ gives $7+6+12=25$ pairs, nine real, two
of those with nonreal white triples. The independent rooted recursion
in [trees.py](trees.py) does not use the three cases to enumerate.

## 2. Monodromy on the sheets

Each map has geometric monodromy $S_d$. Indeed a nontrivial block
containing a fixed point of the $(d-2)$-cycle must be invariant
under that cycle. Its size is at most $d/2<d-2$, hence it consists
of the two fixed points, and all blocks are pairs. The involution
interchanging blockmates would commute with every permutation of
the group, in particular with the square of the black permutation,
a single 3-cycle. It would preserve its support, impossible for a
fixed-point-free involution on three points. Thus the action is primitive.

The supports of the conjugates of the 3-cycle form a connected
hypergraph: its components are permuted and cannot be singletons.
The cycles generate the alternating group. To see this, start with
one triple and adjoin an intersecting triple at a time. With one new
point, conjugating by the alternating group already obtained and
inverting gives the cycles on the new point and any two old points
(also for three old points). With two new points, say $(a\,u\,v)$,
conjugate to $(b\,u\,v)$ for another old point $b$; multiplying
by its inverse gives a cycle on $a,b,u$, reducing to the preceding
case twice. Finally the black and white permutations have signs
$(-1)^{m+1},(-1)^m$, proving the claim.

## 3. What forces the even flips?

Choose an ordering in each white pair and write $N=N_m$,
$V=\mathbb F_2^N,\ V^0=\ker(\sum:V\to\mathbb F_2)$.
The marked action is contained in $V\rtimes G_m$; write $K$
for its kernel over $G_m$. The sum of flip coordinates $\chi$
is independent of the initial orderings. The product $\prod(r-s)$
transforms by $(-1)^\chi$, with square $\mathcal D_m$.
Thus $\chi$ is the quadratic character of the square class in
[the Pell theorem](pell.md), **without any hypothesis on $G_m$**.

**Kernel lemma.** For $m\ge1$, if $A_N\subseteq G_m$ then
$V^0\subseteq K$.

Indeed conjugation $c$ fixes at least three objects with flip
bits $1,0,0$ by Section 1. Take a lift $g$ of a 3-cycle on
these three and trivial elsewhere in the base. The base permutations
commute, so $cgc^{-1}g^{-1}\in K$. On the three selected coordinates
the lift's bits cancel and the result is the difference of $(1,0,0)$
and its cyclic translate. Other coordinates need not vanish. Thus
$K$ contains a nonconstant vector $v$. As $K$ is stable under
the base permutations, subtracting from $v$ its translate by a
3-cycle on three coordinates with mixed bits gives a vector supported
on exactly two positions. The alternating group is transitive on
unordered pairs here ($N\ge6$), so all even flips are obtained.

Over the splitting field of the **objects** the square-class relation
space on $\Delta_i=(r_i-s_i)^2$ is $K^\perp$: an indexed product
is a square there exactly when the corresponding product of chosen
square roots is fixed by every element of $K$. Consequently the
total product is the only possible nonzero relation under this
large-base hypothesis. It is a relation for every Pell index.

For $G_m=S_N$ the possibilities are exactly
```math
 V\rtimes S_N=W(B_N),\quad V^0\rtimes S_N=W(D_N),\quad
 \{(v,\sigma):(-1)^{\sum v_i}=\operatorname{sgn}\sigma\}.
```
Indeed if $K\ne V$ the image modulo $V^0$ is the graph of a
homomorphism $S_N\to\mathbb F_2$, necessarily zero or parity.
Thus a square norm forces $W(D_N)$, but a nonsquare norm **alone**
does not force $W(B_N)$. An even base permutation with odd flip
sum suffices for the latter. For example conjugation works when
$m\equiv2\bmod4$: for $m=2u$ the number of transpositions in
the base is $3u^2+u$, even, and the flip sum is $u\bmod2$.
For $m=2u+1$ the number of transpositions is $3u^2+4u+1$.
Conjugate object pairs contribute even flip sum because $c^2=1$.

## 4. Six exact arithmetic computations

The following computations use [eliminate.py](eliminate.py), with
coefficients and complete cycle lists in [verification.json](verification.json).
They are independent of the residue-product formula.

| $m$ | $N$ | $\mathcal D_m$ | orbit | $1,N-1$ | transposition | odd over even | marked image |
|---:|---:|---:|---:|---:|---:|---:|:---|
|0|1|$5/2$|11| | |11|$C_2$|
|1|6|$-245/2$|11|23|37|29|$W(B_6)$|
|2|14|$-2646$|71|167|23|13|$W(B_{14})$|
|3|25|$(1089/8)^2$|131|101|29| |$W(D_{25})$|
|4|39|$5436100813/156250$|131|389|67|23|$W(B_{39})$|
|5|56|$-371293/24$|97|929|29|43|$W(B_{56})$|

**Projection.** In reversed coordinates let
$B(t)=(1-rt)(1-st)=1+2xt+(x^2-y)t^2$, so $\Delta=4y$.
For the reversed monic factors with constant term one, the difference
condition becomes
```math
 \widehat D(t)-\frac{B(t)^{3/2}}{\sqrt{1-t}}\widehat C(t)
 =O(t^{2m+4}).
```
Indeed after squaring the other factor is a unit at zero. Substitute
$t\mapsto4t$ to clear denominators and write $u_j$ for the
coefficients of the resulting series multiplying $\widehat C(4t)$.
The coefficient vector of $\widehat C(4t)$ is in the kernel of
$(u_{i-j})_{m+2\le i\le2m+3,\ 0\le j\le m}$. The lower rows
of the series product (degrees $0,\ldots,m+1$) determine
$\widehat D(4t)$.

Take the maximal minors in lexicographic order of row subsets.
Remove content and factors supported on $y(x^2-y)((x+1)^2-y)=0$.
Take the gcd of the resultants in $x$ of the first minor against
the second and, if present, the third. Removing content and powers
of $y,4y-1$ gives $H_m(y)$ of degree $N$.
These projections are used to obtain an orbit, **not** as an
assumption that all roots of an arbitrary resultant lift.

**Existence and exhaustiveness.** At the orbit prime $H_m$ has
full degree and is irreducible. At $y$ a root in the residue
field of size $p^N$, the two first **raw** minors have a common
simple point in the plane: their gcd as polynomials in $x$ is
linear and the two-variable Jacobian is invertible. The excluded
factors are nonzero, and the first $m$ rows restricted to the
last $m$ columns are invertible (empty determinant one when
$m=0$). All these tests use exact finite fields.

Multivariate Hensel lifting in the unramified extension gives a
characteristic-zero solution of the two raw equations. Their row
subsets are the common first $m$ rows plus either remaining row.
The invertible common square gives a unique kernel vector with
constant entry 1, and the minors force both remaining equations.
All minors thus vanish, and the omitted factors stay nonzero. The
resultants imply $H_m(y)=0$; at least one raw equation is nonzero
as a polynomial in $x$ at this $y$, by reduction. Hence $x$
also is algebraic, and so are the reconstructed coefficients.

The reconstructed monic pair has difference of degree at most two.
It cannot be identical, since the zero at 0 on the black side is
of odd multiplicity and $B$'s quadratic in the original coordinate
is nonzero there. Its logarithmic derivative decays at least as
$X^{-(2m+5)}$ and has at most $2m+5$ poles. Equality is
forced, proving distinctness, disjointness and exact degree two.
Irreducibility gives $N$ distinct $y$'s by conjugation; Section 1
leaves no additional objects. Thus the permutation action on the
objects is the action on the roots of $H_m$, and
$\mathcal D_m=(-4)^N H_m(0)/\operatorname{lc}(H_m)$.

**Cycle tests.** All witness primes preserve degree, are odd, and
give squarefree reductions with nonzero constant term. Factor degrees
therefore give Frobenius cycles. For $m\ge1$, transitivity and an
$(N-1)$-cycle imply double transitivity. At the transposition
prime the only even cycle has length 2; taking the least common
multiple of the odd lengths as a power isolates it. Hence $G_m=S_N$.
At an odd-over-even prime the base cycle sign is positive and the
norm has Legendre symbol $-1$. The square roots are unramified
there since all $y$'s are units at the prime. Section 3 proves
the table. For $m=0$ the single quadratic discriminant is nonsquare.

In degree twelve this gives $K=V^0$ of dimension 24. The 25
discriminants have exactly one independent relation over the
splitting field of the objects, and its rational value is a square.
No assertion about the arithmetic base group for $m\ge6$ is
needed for the norm theorem.
