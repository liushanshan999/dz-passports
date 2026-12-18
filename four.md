# Four labels: a sharp minimum by additive energy

Work in an algebraically closed field of characteristic zero or
characteristic $p>4e-2$, with $e\ge3$. Put $H=\mu_e$. The
coefficients can be arbitrary nonzero field elements; in particular
neither a prime-field hypothesis nor $e\mid p-1$ is needed.
Use the labelled count of [rotation.md](rotation.md), identifying
lists up to permutation, common scaling and a separate phase at each
label.

**Theorem.** For four labels the minimum is positive and unique:
```math
 a^*=(1,1,1,1)\quad(e\ {\rm even}),\qquad
 a^*=(1,1,-1,-1)\quad(e\ {\rm odd}).
```
In particular the three-way tie at order three in [length three](three.md)
does not persist. At $e=3$ the minimum in length four is $32$.
This proof uses the exact counting formula, not a large-order estimate.
Section 5 also derives the required formula without the general
partition inversion or the complex isoresidual degree theorem.

## 1. Counting and energy

Use cosets as labels. Put $A=e-1,\ B=2e-1=2A+1,\ C=4e-1=4A+3$.
Let $N$ be the number of opposite pairs, $m$ the number of
partitions into two opposite pairs, $Z$ the sum of the four triple
counts $z_{ijk}$, and $z$ the four-label count $z_{1234}$.
Each $z_I$ counts zero sums with one summand in each indicated
coset, divided by $e$. The five possible block profiles in
[the rotation formula, (2)](rotation.md) give
```math
 M=AB(3e-1-N)-2A Z-6z+C m.                                  \tag{1}
```
Write $t=z(H,H,-H)$, and let $T=z(H,H,-H,-H)$.
The reference values $(N_*,m_*,Z_*,z_*)$ are $(6,3,4t,T)$
for even orders and $(4,2,4t,T)$ for odd orders. Therefore
```math
 M-M_* = AB D-2A(Z-4t)-C(m_*-m)+6(T-z),\qquad D=N_*-N.       \tag{2}
```

For cosets $X,Y$ put $U_{XY}(s)=\#\{(x,y)\in X\times Y:x+y=s\}$
and $L_X=U_{X,-X}$. Equip finitely supported functions on the
additive group with the inner product $e^{-1}\sum_s f(s)g(s)$.
All these functions are constant on each nonzero $H$-coset, so
each such coset has weight one; the point zero has weight $1/e$.
Counting equal sums by their differences gives
```math
 \|U_{XY}\|^2=\langle L_X,L_Y\rangle\le T,
 \qquad \|L_X\|^2=T,
```
the second identity by scaling. For **any** split $ij\mid kl$ put
$U=U_{X_i X_j},\ V=U_{-X_k,-X_l}$. Then $z=\langle U,V\rangle$
and
```math
 \boxed{6(T-z)=3\big(T-\|U\|^2+T-\|V\|^2+\|U-V\|^2\big)
             \ \ge\ 3\|U-V\|^2.}                             \tag{3}
```
In particular $T-z\ge0$. If exactly one pair in this split is
opposite, the zero coordinate alone gives $6(T-z)\ge3e$.
At a nonzero coset $W$ we have $U_{XY}(W)=z(X,Y,-W)$.
Thus the same square also controls *differences of triple counts*.

Two elementary bounds suffice. By [three.md, Section 1](three.md),
every triple count is at most $e-2=A-1$ for $e\ge4$; at $e=3$
the same holds except on three equal cosets, where it is two.
For odd $e$, any triple containing an opposite pair has count
at most $A/2$: the $e(e-1)$ nonzero differences of two elements
of a coset have equal multiplicity on a coset and its negative.
Neither bound needs a prime field.

## 2. Even orders

Here $A\ge3$, and opposite means equal. A nonconstant list has
one of the following multiplicity profiles.

* **Three plus one.** Write the list $H,H,H,X$, and put
  $x=z(H,H,X)-t$. Then $D=3,\ m=0,\ Z-4t=3x$.
  Split $HH\mid HX$. At zero and $H$, (3) gives
  $6(T-z)\ge3(e+x^2)$. Consequently
  ```math
    M-M_*\ge 3(x-A)^2+3A^2-6A-6>0.
  ```
* **Two plus two.** Here $D=4,\ m=1$. Use $Z-4t\le4(A-1)$
  and drop the nonnegative energy difference. The lower bound is
  $4AB-8A(A-1)-2C=4A-6>0$.
* **All remaining profiles.** Now $D\ge5,\ m=0$. The same bound
  gives $5AB-8A(A-1)-3C=2A^2+A-9>0$.

## 3. Odd orders

Here $A\ge2$. The only way to have $N=4$ is the balanced
reference list. For the remaining cases the graph of opposite
pairs is a union of complete bipartite graphs.

* **Three edges.** The list is $H,H,H,-H$; put
  $x=z(H,H,H)-t$. Then $D=1,\ m=0,\ Z-4t=x$.
  Split $HH\mid H(-H)$ and inspect zero and $-H$. This gives
  $6(T-z)\ge3(e+x^2)$, so
  ```math
    M-M_*\ge 3(x-A/3)^2+5A^2/3-4A-3.
  ```
  For $A\ge4$ this is positive. For $A=2$ we have $t=0$
  and $x=2$ by [the cubic calculation](three.md), giving at least 1.
* **Two edges meeting.** The list is $H,-H,H,X$ with
  $X\ne\pm H$. Put $x=z(H,H,X)-t,\ y=z(H,-H,X)-t$.
  Then $m=0,\ Z-4t=x+2y$. Split $H(-H)\mid HX$.
  At zero and the two disjoint cosets $H,-H$, (3) gives
  $6(T-z)\ge3(e+x^2+y^2)$. Thus
  ```math
   M-M_*\ge 3(x-A/3)^2+3(y-2A/3)^2+7A^2/3-3A-3>0 .
  ```
  The constant term is already $1/3$ at $A=2$.
* **Two disjoint edges.** Write $H,-H,X,-X$ with $X\ne\pm H$.
  Put $x=z(H,-H,X)-t,\ y=z(X,-X,H)-t$.
  Here $m=1,\ Z-4t=2x+2y$. Split into the opposite pairs:
  the vectors are $L_H,L_X$. The four distinct cosets
  $X,-X,H,-H$ give $6(T-z)\ge6(x^2+y^2)$. Consequently
  ```math
    M-M_*\ge 6(x-A/3)^2+6(y-A/3)^2+8A^2/3-2A-3>0 .
  ```
* **One edge.** Two triples contain the opposite pair, and the
  other two are not all equal: three equal labels would give either
  zero or three edges. Hence $Z\le A+2(A-1)$. Split off the
  opposite pair. With the contribution at zero we get
  $M-M_*\ge3AB-2A(3A-2)-2C+3e=2A-3>0$.
* **No edges, $e\ge5$.** Here $Z\le4(A-1)$, giving
  $M-M_*\ge4AB-8A(A-1)-2C=4A-6>0$.

It remains to check no edges at $e=3$. The six nonzero differences
of $H$ are distinct and fill $\pm(1-\zeta)H$, where $\zeta$
is a primitive cube root. Thus $T=3+2=5$. If at most two labels
are equal, $Z\le4$ and (2) is at least $18-16=2$.
For three equal labels $H,H,H,X$ with $X\ne\pm H$, $Z\le5$.
The nonzero supports of $L_H,L_X$ are disjoint, so
$\|U_{HX}\|^2=3$. Splitting $HH\mid HX$ in the equality of
(3) yields $6(T-z)\ge6$, hence $M-M_*\ge18-20+6>0$.
Finally four equal labels have $Z=8$ but $z=0$. Indeed a sum
of four cube roots has multiplicities $4$, $3+1$, $2+2$
or $2+1+1$; only $3+1$ could require checking a prime, and
$(-3)^3=1$ would imply $p\mid28$. Thus the gap is
$18-32+30>0$.

## 4. Positivity of the minimum

The nonzero values of $L_H$, one per nonzero coset, sum to $A$.
For even $e$ they are at most $A-1$, so $T\le e+A(A-1)$.
With $t\le A-1$, (1) gives
```math
 M_*\ge 6A^3-19A^2+16A+3
       =6(A-3)^3+35(A-3)^2+64(A-3)+42>0.
```
For odd $e$ use $t\le A/2,\ T\le e+A^2/2$; then
$M_*\ge 6A^3-8A^2>0$. At order three, $T=5,\ t=0$
in (1) gives $M_*=32$.

## 5. Direct geometric derivation of (1)

We give the four-label calculation because two simultaneous opposite
pairs can give a curve of boundary points: counting those points with
an assumed isolated multiplicity would not work. The argument uses
the elementary local residue facts of [inertia.md, Sections 2-3](inertia.md),
not its general counting formula.

Perturb $a_i$ to $a_i+\epsilon l_i$ over the Laurent series field,
choosing $l$ off all phased subsum hyperplanes. The generic three
moment equations in projective three-space have no boundary solution:
at a boundary there are at most three distinct nonzero powers, and
Vandermonde forces the phased sum at each to vanish. In the interior
the Jacobian has rank three, since after column and row scaling its
rows are powers $0,1,2$ of the four distinct $e$-th powers.
Bezout gives $AB(3e-1)$ simple points. Those specializing to interior
points count $M$, each once by the same Jacobian.

Normalize a largest representative to 1 and reduce. For each nonzero
orbit of limits group together the leaves with the same limit, rooting
the representative cluster at the first label of this block. This fixes
the relative phases, since one translate per label lies there. The
central cluster, if present, contains all translates of the labels
tending to zero. Use the differential with constant numerator $c$
in [rotation.md](rotation.md), and normalize $v(\epsilon)=1$.

Here are the valuation details. A collision gives $v(c)>0$ by the
simple residue formula at a colliding leaf. The sum of the residues
of each cluster, divided by $c$, is integral and reduces to the
residue for the merged pole with numerator 1. Indeed reduce the
inverse of the exterior denominator modulo the monic cluster
polynomial: its coefficient one below the degree is the required
sum by partial fractions. The merged form has at least two poles and
not all its residues vanish. Otherwise, in the absence of a simple
pole, partial fractions would give a primitive vanishing at infinity
to order at least $4e-1$, but of pole degree at most $4e-2$.
This uses only invertibility through $4e-2$, since any lower first
order at infinity survives differentiation. The centre has zero
residue by rotation. Thus every nonzero cluster is balanced and its
sum has valuation one by the choice of $l$; at least one sum
divided by $c$ is a unit, so $v(c)=1$.

For a cluster of mass $b$ (number of leaves), let $\rho$ be a
scale of its diameter. In the scaled coordinate the numerator has
valuation $1-(b-1)v(\rho)$, since all exterior distances are units.
This valuation is nonnegative by any leaf residue and is strictly
less than one. If a further collision occurred it would be positive.
All subcluster sums would then vanish in reduction, hence have
valuation at least one because they are linear in $\epsilon$.
The same remainder and primitive argument for the scaled cluster,
with the exterior factor reducing to a nonzero constant, rules this
out. Thus $v(\rho)=1/(b-1)$, and the inner leaves have distinct
reductions in their scaled coordinates.

At a nonzero cluster fix the first two inner points to $0,1$;
at the centre fix the first inner representative to 1. The normalized
inner problem is respectively ordinary or cyclic. A prescribed
nonzero numerator in the normalized problem fixes the scale unit
to one of $b-1$ simple roots: its dependence is a nonzero constant
times $(\rho/\epsilon^{1/(b-1)})^{1-b}$. There is just one scale
per orbit. For a single nonzero orbit normalize its first leaf to
1. The outer numerator divided by $\epsilon$ is determined uniquely
by the residue sum there, since the merged form has a nonzero residue.
For two nonzero orbits both blocks must be pairs. Write the two
centres as $1,y$. For the form
```math
 \frac{dz}{(z^e-1)^2(z^e-y^e)^2}
```
the ratio of the residues at $y$ and 1, by differentiating at each
double pole, is
```math
 \frac{(3e-1)y^e-A}{y^{2e-1}(A y^e-(3e-1))}.
```
The ratio of the two prescribed first-order sums can be chosen
generic simultaneously for all the finitely many pairings and phase
choices: each is a ratio of nonzero linear forms on disjoint labels.
The rational function has degree $3e-1$, since $(3e-1)^2-A^2
=4e(2e-1)\ne0$. Its degree is below the positive characteristic,
so it is separable. A generic ratio gives $3e-1$ simple choices,
none on the boundary, and the first sum fixes the numerator.

For precision about lifting, adjoin a common root of $\epsilon$
clearing the scale denominators. The variables are the outer
numerator divided by $\epsilon$, the possible free outer centre,
the scale units, and the remaining inner coordinates. Impose the
representative nonzero cluster sums divided by $\epsilon$, all
but one leaf residue per such cluster, and the representative leaf
residues at the centre. All equations are regular at the proposed
reductions by the remainder formula and the scale cancellations.
The outer block has invertible Jacobian by the preceding paragraph.
Each inner block has invertible Jacobian: its residue equations
in numerator and free coordinates have this property by the
primitive variation argument of [inertia.md, Section 2](inertia.md)
(in the cyclic case rotations kill translations), and the change
from numerator to scale unit is separable. The reduced Jacobian is
block triangular. Hensel lifting thus gives exactly one configuration
per choice, even allowing further extensions. The chosen centres and
scales are recovered from the leaf positions, so no identification
is left over.

The elementary inner counts now give the following losses from the
generic degree:

| Nonzero blocks | Central labels | Loss summed over all choices |
|:--|:--|:--|
| one pair | two | $ABN-2Bm$ |
| one triple | one | $2AZ$ |
| one quartet | none | $6z-3em$ |
| two pairs | none | $(3e-1)m$ |

For the first row the inner cyclic two-label equation gives $A$
minus the indicator that the complementary pair is opposite, and
the central scale gives $B$. Each perfect matching is subtracted
twice. The second row uses the unique ordinary three-point shape
and scale factors $2,A$. For the third row fix the first ordinary
leaf at zero. In the projective plane of the other three positions,
the first two moment equations with the balanced residues are a line
and a conic. Their gradients are independent at every intersection:
proportionality would make the three coordinates equal, contrary
to the linear equation and the nonzero first residue. Each of the
two intersections is interior or a partition into two cancelling
pairs, by Vandermonde. A perfect matching allows exactly $e$
relative phase choices between the two pairs. Multiplying by the
scale factor 3 gives the third row. The last row is the outer ratio
calculation. Subtracting all losses gives (1), since
$2B+3e-(3e-1)=4e-1$.
