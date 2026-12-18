# Changing the character of a cyclic residue problem

## 1. Statement

Fix an algebraically closed field $k$, an integer $e\ge 3$, and
a labelled list $(a_i)_{i\in I}$ in $k^\times$, with $|I|=r\ge1$.
For $1\le l<e$, let $M_l(S)$ be the number of
projective solutions on a nonempty subset $S\subseteq I$ of
```math
   \sum_{i\in S}a_i x_i^{ej-l}=0\quad(1\le j<|S|),
   \qquad x_i^e\ne0,\quad x_i^e\ne x_j^e\quad(i\ne j).
   \tag{1}
```
Only common dilation is factored out. In particular a singleton has
count 1. The subscript here is the **character**, not the order:
$M_1(I)$ is the $M_e(a)$ of [the rotation note](rotation.md).
Call a character admissible if the characteristic is zero, or if
```math
 p>r,\qquad p\nmid e,\qquad p\nmid(ej-l)\quad(1\le j<r).
 \tag{2}
```
There is no condition on $er-l$. For $r=1$ the count needs no
characteristic hypothesis.

**Character comparison.** If $u<l$ are both admissible and prime
to $e$, the fibres are finite and reduced, and
```math
 \boxed{\displaystyle
 M_u(I)=\sum_{\pi\vdash I}
   \prod_{j=1}^{|\pi|-1}(lj-u)\prod_{B\in\pi}M_l(B)
 \ \ge\ \prod_{j=1}^{r-1}(lj-u)>0.}
 \tag{3}
```
Partitions are unordered and empty products are 1. In particular
in characteristic zero or $p>er-2$, take $u=1,\ l=e-1$ to obtain
```math
  M_1(I)\ge\prod_{j=1}^{r-1}((e-1)j-1).
 \tag{4}
```
For $r\ge2$, (2) then holds for every character considered here, since
$e(r-1)-1\le er-2$. The result is for arbitrary nonzero coefficients,
not just coefficients in a prime field. No lifting of their resonance
pattern to characteristic zero is assumed. Section 4.2 removes the
coprimality condition on the auxiliary character by phase averaging.

The proof has two ingredients. In a degeneration, all **noncentral**
clusters have the same total weight for every primitive character.
The change in the **central** scale then turns the recursion into a
fractional power. In particular the proof does not need a formula
for the ordinary isoresidual counts, the partition inversion of
[rotation.md](rotation.md), or an analytic positivity estimate.

## 2. The outer calculation

For a single admissible $l$ prime to $e$ consider a list of
length $n\le r$. Section 4.2 will use this proof also for the
smaller order 2, where Sections 2--4 still apply to $l=1$.
Write $h=en-l$ and $G_m(l)=\prod_{j=1}^m(ej-l)$.
The differential belonging to (1) is
```math
 \sum_i\sum_{\xi\in\mu_e}\frac{\xi^l a_i\,dz}{z-\xi x_i}
       =\frac{c z^{l-1}dz}{\prod_i(z^e-x_i^e)},\qquad c\ne0 .
 \tag{5}
```
Indeed the moments of degree $m$ are automatically zero unless
$m\equiv-l\bmod e$; those below $h$ are precisely the equations
in (1), up to a factor $e$. This bounds the numerator degree by
$l-1$, and the character forces the displayed monomial. The
converse follows by expansion at infinity.

Allow a central mass $d\ge0$ and $s\ge1$ nonzero orbits of
masses $b_i\ge1$, with $d+\sum_i b_i=n$. Put
```math
 Z(z)=z^{ed}\prod_{i=1}^s(z^e-y_i^e)^{b_i},\qquad
 \eta=\frac{c z^{l-1}}{Z(z)}\,dz .
 \tag{6}
```
The $y_i^e$ are nonzero and distinct. The residues at $\xi y_i$
are $\xi^l A_i$ if those at $y_i$ are $A_i$; the central
residue is zero. Fix one $y_i=1$ and keep $c$ as a variable.

**Local assertion.** The residues are not all zero, and the map
from $c\ne0$ and the $s-1$ free centres to the $s$ representative
residues has invertible differential.

To see both assertions, suppose either $\eta$, or a first variation
$\dot\eta$, has all residues zero. It has a rational primitive
vanishing at infinity. In fact at a nonzero pole the largest divisor
needed to integrate the partial fractions is $b_i\le n<p$ in
positive characteristic. At zero the centre is fixed: the only
polar terms are proportional to $z^{-m-1}dz$ with
$m=ej-l,\ 1\le j\le d\le n-1$, allowed by (2).
There is no polynomial part. Project the primitive to character
$l$ by averaging over $\mu_e$; this preserves its derivative and
the pole bounds. Its order at infinity is at least $h$: a smaller
leading order would be $ej-l$ for $1\le j<n$, so differentiation
would not kill it, whereas the differential has order at least
$h-1$ there. This argument does not divide by $h$.

For $\eta$ itself the degree of the primitive's pole divisor would
be at most $ed+e\sum_i(b_i-1)=e(n-s)<h$, impossible. For
$\dot\eta$ the denominator divides $Z$, so the primitive has
numerator of degree at most $l$ and character $l$, hence is
$A z^l/Z$. Comparing coefficients of $(z-y_i)^{-b_i-1}dz$
gives $\dot y_i=-Ay_i/c$. The fixed centre gives $A=0$,
then all velocities and $\dot c$ vanish. This proves the assertion,
including $d=0$ and $s=1$.

**Nonresonant degree.** If no nonempty phased subsum of the $A_i$
vanishes, the number of normalized solutions of (6) is
```math
 H_s=\prod_{j=1}^{s-1}(h-ej)=G_{n-1}(l)/G_{n-s}(l).
 \tag{7}
```
The ratio denotes an integer, not division in $k$.
Set $Q=z^{ed}\prod_i(z^e-y_i^e)^{b_i-1}$ and choose
```math
 f_j(0)=0,\qquad f'_j(z)=z^{ej-l-1}Q(z),\qquad 1\le j<s .
```
Use termwise integration with no extra terms. Only powers $em-l$
with $1\le m<n$ occur after integration. The $f_j$ have
character $-l$. The residue theorem on $f_j\eta$ gives
$\sum_i A_i f_j(y_i)=0$, homogeneous of degree $e(n-s+j)-l$:
at a nonzero pole $f_j$ is constant modulo the pole power, at
zero it vanishes to order at least $ed$, and there is no residue
at infinity. For the first claim about jets, $b_i<p$ suffices.

The span of the tests is precisely the polynomials of character
$-l$, degree at most $e(n-1)$, with derivative divisible by
$Q$. Indeed differentiation is injective on these characters
in this degree range by (2); division by $Q$ leaves a linear
combination of the indicated monomials. This remains true at
coincident or zero coordinates.

If only $1\le t<s$ distinct nonzero orbits remain, prescribe
arbitrary values on their representatives, extend by character
$-l$, and prescribe zero at the origin. At every such point
including zero impose constant jets through the local order of
$Q$, using congruences modulo powers of the local parameter.
There are $e(n-s)+et+1\le e(n-1)+1$ conditions. Hermite
interpolation and uniqueness in degree below their number give a
polynomial of the required character, with derivative divisible by
$Q$. Thus every nonzero orbit has vanishing phased sum, a
contradiction. This proof does not use ordinary factorials for
the jets at zero.

In the interior the evaluation rows have rank $s-1$: a linear
combination vanishing on all representatives vanishes to order
$b_i$ throughout each orbit and at least $ed$ at zero, hence
is zero. The actual nonzero residue vector at $c=1$ spans the
kernel. Locally a nonzero component determines $c$ uniquely;
an invertible minor identifies the test equations with proportionality
to that vector, including over dual numbers. The local assertion
therefore gives reduced isolated points. Projective Bezout gives
(7), with the empty intersection in $\mathbb P^0$ counted once.
In the simple case the same local argument proves finiteness and
reducedness of the interior of (1) **without** nonresonance.

## 3. One degeneration shared by all characters

For $|B|=b\ge2$ let
```math
 D_B=(b-1)\sum_{\substack{\rho_i\in\mu_e,\ \rho_{\min B}=1\\
                            \sum_{i\in B}\rho_i a_i=0}}
           M_{\rm ord}((\rho_i a_i)_{i\in B}), \qquad D_{\{i\}}=0.
 \tag{8}
```
Fix an ordering of the labels once. Here $M_{\rm ord}$ counts
labelled distinct points modulo affine changes with differential
$\gamma\,dz/\prod_i(z-z_i)$ of the indicated residues.
For ordinary clusters of total mass $b\le r$, the two local facts
in [inertia.md, Section 2](inertia.md) apply over $k$: a constant
numerator form with at least two distinct centres cannot have all
residues zero, and fixing two centres makes its independent residue
Jacobian invertible. Indeed a zero-residue primitive would vanish to
order $b-1$ at infinity but have pole degree at most $b-2$;
for a variation the numerator of the primitive is at most linear,
and the two fixed centres kill it. All needed divisors are $<p$
under (2). In particular the counts in (8) are finite. No evaluation
of them is needed.

Put $A_l(C)=(e|C|-l)M_l(C)$ for nonempty $C$, $A_l(\varnothing)=1$.
For every nonempty $S$, writing $n=|S|,\ h=en-l$, the recursion is
```math
 G_n(l)=\sum_{C\subseteq S,\ \pi\vdash S\setminus C}
   \left(\prod_{j=0}^{|\pi|-1}(h-ej)\right)
          A_l(C)\prod_{B\in\pi}D_B .
 \tag{9}
```
In particular $D_B$ is independent of $l$. The only use of
primitivity in comparing these weights is that
$\xi\mapsto\xi^l$ permutes $\mu_e$.

**Proof of (9).** Work over the algebraic closure of $k((\epsilon))$
with $v(\epsilon)=1$. Perturb to $a_i+\epsilon L_i$ where no
nonempty phased sum of the $L_i$ vanishes, possible by avoiding
finitely many hyperplanes. Thus each nonempty phased sum in the
perturbed list has valuation 0 or 1. The generic degree is
$G_{n-1}(l)$ by (7).

Normalize so that $\min_i v(x_i)=0$. Indices with $v(x_i)>0$
make up $C$. Among the others, group by equal reductions of the
$e$-th powers. For each resulting block $B$, its first leaf
is the representative, and unique phases $\xi_i$, first phase 1,
put $\xi_i x_i$ in its cluster. There are $e$ translates of
each such cluster. Fix the first representative of the first
noncentral block to 1. This choice is canonical within the projective
class. If all powers have nonzero distinct reductions, each reduced
solution lifts uniquely by the local assertion.

Otherwise the numerator $c$ in (5) has positive valuation. Indeed
the residue at $x_i$ gives
```math
 v(c)=(e-l)v(x_i)+\sum_{j\ne i}v(x_i^e-x_j^e),
 \tag{10}
```
and some right hand side is positive. The sum of the residues in
any one cluster, divided by $c$, is integral and reduces to the
corresponding residue of (6) with unit numerator. To see this, let
$P$ be the monic polynomial of the leaves in that cluster and
$V$ the product of the remaining linear factors. The coefficient
of degree $\deg P-1$ of $z^{l-1}V^{-1}\bmod P$ gives this sum
by partial fractions, also at a multiple pole after reduction.
The resultant of $P,V$ is a unit. The central residue sum is
identically zero. Thus every noncentral block is balanced, with
$\rho_i=\xi_i^l$, and has size at least two. The local assertion
gives a nonzero reduced residue somewhere, so $v(c)=1$.
The outer targets after division by $\epsilon$ are
$\sum_{i\in B}\rho_iL_i$, nonresonant by disjointness of blocks.
Hence there are $H_{|\pi|}$ outer choices.

For a noncentral cluster of $b$ leaves take its first leaf as
centre and let $\delta>0$ be the minimum valuation of its
pairwise differences. Rescale by an element of valuation $\delta$.
The normalized numerator has valuation $1-(b-1)\delta$; all
exterior factors and the original $z^{l-1}$ reduce to nonzero
constants in this chart. For $C\ne\varnothing$ instead rescale
about 0 by valuation $\delta=\min_{i\in C}v(x_i)>0$. The
normalized numerator has valuation $1-(e|C|-l)\delta$ and the
power of the inner coordinate is still $l-1$.

In either chart the normalized valuation equals the minimum valuation
of the residue sums at the distinct reduced child centres. This follows
from the same remainder argument (the exterior factors are units on
reduction) and the ordinary or cyclic nonvanishing assertion, respectively.
The ordinary chart has at least two centres; the cyclic chart has
at least one nonzero orbit. The minimum is 0 or 1, since a noncentral
child has at most one phase per label and a central child has sum zero.
It is strictly below 1, hence zero. No further collision is possible:
in the ordinary chart another collision forces a positive normalized
valuation by the simple-pole residue formula, and in the cyclic chart
it does so by (10) applied to the inner variables with unit exterior
factors. This proves both scale exponents and excludes nested levels.

For completeness, take a common root of $\epsilon$ clearing these
scale denominators. In a noncentral block set
$\xi_i x_i=y_B+\epsilon^{1/(b-1)}t_B u_i$, with first two
$u_i=0,1$ in order. For the centre set
$x_i=\epsilon^{1/(e|C|-l)}t_C u_i$, first $u_i=1$.
The scale units $t$, remaining $u_i$, free $y_B$ and
$c/\epsilon$ are the variables. For each noncentral block impose
its residue sum divided by $\epsilon$ and all but one individual
leaf residues in the chosen translate. At the centre use all
representative residues. These equations recover all the prescribed
residues by subtraction and rotation. They are regular locally:
use the remainder formula for sums, and cancel the scale powers
in individual residues. On reduction the sums are the outer equations;
the leaf systems are independent inner systems with numerator a
nonzero outer constant times $t_B^{1-b}$ or $t_C^{l-e|C|}$.
These power maps are etale by $b-1<p$ and (2) for the proper
centre. The Jacobian is block triangular with invertible diagonal
blocks by the local assertions. Hensel lifting yields exactly one
solution for each choice, uniquely even after further finite extension.
The coordinates recover the chosen units and inner points; rotated
translates have no independent scales. This gives $D_B$ per
noncentral block and $A_l(C)$ at the centre. Multiplying the
generic count by the **integer** $h$ proves (9), including the
uncollapsed term $A_l(S)$.

## 4. A common fractional power

This step takes place over the rationals, even for counts in
characteristic $p$. Work in $\mathbb Q[X_i:i\in I]/(X_i^2:i\in I)$
with $X_S=\prod_{i\in S}X_i$, $X=\sum_i X_i$, and set
```math
 F_l(t)=\sum_{S\ne\varnothing}M_l(S)X_S t^{|S|},\quad
 P(t)=1+e\sum_{B\ne\varnothing}D_B X_B t^{|B|},\quad
 V(t)=P(t)-eXt .
```
All fractional powers of units with constant term 1 use their
binomial expansions. We claim
```math
 \boxed{1-lF_l(t)=V(t)^{l/e}.} \tag{11}
```
Write $\theta=t\,d/dt,\ \alpha=l/e$. The series for $A_l$
including the empty set is
$A=(1-\theta/\alpha)(1-lF_l)$. Formula (9) says precisely
```math
 [t^n] A P^{n-\alpha}=[t^n](1-eXt)^{\alpha-1}.
 \tag{12}
```
Indeed each unordered family of $s$ blocks contributes $s!$
orderings in the binomial expansion, and $X^n=n!\sum_{|S|=n}X_S$.
This determines $A$ coefficient by coefficient, and then $F_l$
since $0<\alpha<1$.

For the proposed right hand side of (11),
```math
 (1-\theta/\alpha)V^\alpha=(P-\theta P)V^{\alpha-1}.
```
Substitution into the left of (12) gives
```math
 [t^n](1-\theta P/P)P^n(1-eXt/P)^{\alpha-1}.
```
For a term of degree $j$ in the last binomial the extra coefficient
is $[t^m](1-\theta P/P)P^m,\ m=n-j$. This is 1 for $m=0$
and 0 for $m>0$, since $[t^m]\theta(P^m)=m[t^m]P^m$.
Thus (12) holds. This proves (11) without evaluating (8).

The same $V$ works for $u$ and $l$, so
```math
  F_u=\frac{1-(1-lF_l)^{u/l}}{u}.
```
The coefficient of $F_l^s$ is
$\prod_{j=1}^{s-1}(lj-u)/s!$. Taking the squarefree coefficient
gives (3). Every term is nonnegative because the inner counts are
geometric cardinalities. The singleton partition alone gives the
stated bound. It is not asserted to be the minimum.

### 4.1. A finite check of the two coefficient steps

For the cancellation in (12) with $m>0$, expand the $m$ copies
of $P$ as ordered slots. A tuple of degrees $b_i$ of total
degree $m$ has weight $\prod_i [t^{b_i}]P$. Marking slot $i$
multiplies this by $1-b_i$. All marked sums are equal by permuting
slots, and their sum over the mark is zero termwise. This also works
coefficient by coefficient on the integral squarefree algebra.

For the second step write $W_{a,b}(s)=\prod_{j=1}^{s-1}(aj-b)$.
For any nonempty finite set of $s$ labels,
```math
 \sum_{\pi\vdash [s]} W_{l,u}(|\pi|)
               \prod_{B\in\pi} W_{e,l}(|B|)=W_{e,u}(s).
```
Indeed, adding a label as a new singleton contributes a factor
$l|\pi|-u$; inserting it into a block of size $b$ contributes
$eb-l$. Summing the choices gives $es-u$, independent of the
partition. Deleting the last label recovers the previous partition
and its insertion choice. Starting with one label proves the identity.
Apply it to the blocks of a fixed refinement with singleton weight
1 and nonsingleton weight $-D_B$. It composes the expansion of
$M_l$ from (11) into the analogous one for $M_u$, giving (3)
without the fractional-power composition rule.

[Character.lean](Character.lean) checks the marked-slot implication,
the insertion recursion on lists of block sizes, and the positive
lower bound for sums containing the singleton partition. The
identification of the sums with the geometry is not formalized.

### 4.2. Removing primitivity by averaging

For an arbitrary admissible character $l$, write
$d=\gcd(e,l),\ E=e/d,\ L=l/d$. Denote counts at a specified
order by $M_l^{(e)}$. The substitution $y_i=x_i^d$ gives
```math
 M_l^{(e)}(a|_S)=d^{|S|-1}M_L^{(E)}(a|_S).
```
Indeed, after one coordinate is normalized to 1 the other coordinates
have independent $d$-th roots. The map is etale on the torus
and $L$ is admissible and primitive at order $E$.

Choose independent uniform phases $\xi_i\in H=\mu_e$, and put
$\bar M_l(S)=\mathbb E M_l^{(e)}((\xi_i a_i)_{i\in S})$.
For primitive $l$ this is $M_l(S)$, by changing representatives.
For general $l$ it is an integer: phases in the subgroup
$\mu_E$ can be absorbed individually and a common phase is
irrelevant. Fixing one coset representative to 1, the average is
the **sum** of the $d^{|S|-1}$ reduced-order counts over the
remaining coset choices, by the displayed covering degree.

Let $D_B^{(E)}$ be (8) at order $E$. Then
```math
   \mathbb E D_B^{(E)}((\xi_i a_i)_{i\in B})
           = d^{1-|B|}D_B^{(e)}(a|_B).
```
Indeed each of the $E^{|B|-1}$ normalized relative choices in
the smaller group becomes uniform on the $e^{|B|-1}$ choices
in the larger group. The ordinary count is invariant under common
scaling. Use (11) at order $E$, replacing $X_i$ by $dX_i$.
Each coefficient in its binomial expansion uses only **disjoint**
blocks, so averaging the product factors. The linear coefficient
becomes $-Ed=-e$, and each block coefficient becomes
$Ed^{|B|}d^{1-|B|}D_B^{(e)}=eD_B^{(e)}$. As $L/E=l/e$,
this gives
```math
     1-l\sum_{S\ne\varnothing}\bar M_l(S)X_S t^{|S|}
                  =V(t)^{l/e}.
```
Consequently (3) holds for **any** admissible $u<l$ with both
counts replaced by their phase averages. In particular for $u=1$
the left hand side is still the original count, not an average.
Replacing a nonprimitive auxiliary average by the untwisted count
would in general be incorrect.

## 5. Prescribed types and the characteristic boundary

Suppose $p=ek+1$ is prime, $e\ge3$, and the $a_i$ belong to
$\mathbb F_p^\times$. For $1\le l<e$ the first positive $j$
such that $p\mid ej-l$ is $p-lk=(e-l)k+1$. Consequently, for
any $1<l<e$,
```math
  2\le r\le(e-l)k+1
    \quad\Longrightarrow\quad M_1(I)\ge\prod_{j=1}^{r-1}(lj-1).
 \tag{13}
```
Indeed $r<p$ and $r<(e-1)k+1$, so even the conductor
$er-1$ is prime to $p$. Taking $l=e-1$ covers all small
conductors $er-1<p$ and also $r=k+1$. By Section 4.2 one
can always take $l=2$, giving $r\le(e-2)k+1=p-2k$ with
the lower bound $(2r-3)!!=\prod_{j=1}^{r-1}(2j-1)$.
For example $e=6,\ p=31$ gives
$r\le21$ instead of $r\le6$ from the primitive comparison.
The stronger bound in (4) still applies in its original range.

At $l=1$ in (5) the poles are simple with residues in
$\mathbb F_p^\times$, so the form is logarithmic (take integer
lifts as exponents). It has its unique zero at infinity of order
$er-2$, transforms under $z\mapsto\xi z$ by $\xi$, and has
the specified representative residues. This answers the prescribed
type question in [Bouw, Wewers and Zapponi, Problem 3.2](sources.md)
in the range (13). The poles need not be rational over $\mathbb F_p$.
The auxiliary forms need not be good deformation data. This is not
a classification for $e=1,2$ or arbitrary large conductors.

The characteristic restriction is substantive: at $r=(e-l)k+1$
the auxiliary logarithmic form would have order $er-l-1$ at
infinity with $p\mid er-l$, which is impossible for a logarithmic
form regular there. Indeed in a local unit remove the $p$-th
power terms by factoring out the series in the $p$-th power of the
parameter; the first nonconstant remaining exponent is prime to $p$.
Thus the auxiliary count can be zero **at** the endpoint even though
the original count is positive. Past it an equation can become a
Frobenius power and (2) no longer justifies the geometry.
For $e=3,\ p=7,\ r=4$ and four ones the formal value obtained
by continuing (11) at $l=2$ is $-12$: the second equation is
the seventh power of the first. Hence the formal continuation
cannot simply be treated as a nonnegative count.

See [the checks](character_check.py) and [their record](character.json)
for primitive comparisons, and [the phase-average checks](average_check.py)
with [their record](average.json) for Section 4.2. For equality in
(4) see [sharpness.md](sharpness.md); for strict specialization see
[rigidity.md](rigidity.md). The proof is a research draft; neither
priority nor independent full verification is claimed.
