# The minimum in length three, including the exceptional order

Let $e\ge3$, and $H=\mu_e$ over an algebraically closed field
of characteristic zero or characteristic $p>3e-2$.
Use the equivalences and labelled geometric count of
[the extremal theorem](extremal.md). In length three the minimizing
type is unique for every $e\ge4$: it is $(1,1,1)$ for even $e$
and $(1,1,-1)$ for odd $e$. At $e=3$ the minimum is **six**
and there are exactly three minimizing classes:
```math
            (1,1,-1),\qquad (1,1,1),\qquad (1,-1,1-\zeta)
```
for either primitive cube root $\zeta$. This result uses no
asymptotic estimate.

Write $N$ for the number of opposite pairs of cosets, allowing a
coset to be its own opposite. Put $z=z_{\{1,2,3\}}$ as in
[rotation.md](rotation.md). The formula to minimize is
```math
  M_e(a)=(e-1)(2e-1)-(e-1)N-2z .                             \tag{1}
```
It also follows directly by intersecting the two moment curves in
$\mathbb P^2$. Indeed the first has degree $e-1$ and is smooth,
hence irreducible. The interior intersections are transverse by the
two distinct rows of the Vandermonde Jacobian. At the boundary,
Vandermonde forces every nonzero orbit to be balanced, so there
are only the following finitely many possibilities. If one coordinate
is zero the two others give one point per opposite pair. Fix the first
nonzero coordinate to 1; write the other two as $u,v$, with
$u=u_0,\ u_0^e=1,\ v=0$ at the point. The first equation solves
for $u-u_0$ to order exactly $e-1$ in $v$; the derivative of
the second in $u$ is nonzero and its pure $v$ term has order
$2e-1$, giving multiplicity $e-1$. Otherwise all three powers
coincide, giving $z$ points. Absorb the phases into the coefficients,
so the point is $(1,1,1)$ with coefficients $A+B+C=0$. In
the chart $(1,1+s,1+t)$ the common linear equation is $Bs+Ct=0$.
Divide each equation by its exponent and subtract: the quadratic
term is $e(Bs^2+Ct^2)/2$, nonzero on that line since $ABC\ne0$.
This gives multiplicity two. These local computations also exclude
a common component; Bezout proves (1).

## 1. Two translates cannot agree almost everywhere

Fix the phase at the third label and rescale so the other two terms
sum to 1. Then $z$ is the number of common roots of $X^e-c$
and $(X-1)^e-d$ for nonzero $c,d$. It is less than $e$
by the coefficient of $X^{e-1}$. If it is $e-1$, the two
remaining roots $\alpha,\beta$ give
```math
       (X^e-c)(X-\beta)=((X-1)^e-d)(X-\alpha).
```
Comparison at degrees $e,e-1$ gives $\beta=e+\alpha$ and
$\alpha=-(e-1)/2$. For $e\ge4$ the coefficient of $X^{e-2}$
on the right is then $e(e-1)(e+1)/12\ne0$, a contradiction.
Thus $z\le e-2$. For $e=3$, comparison at degrees 1 and 0
gives $2-d=-c,\ 2c=-1-d$, hence $c=-1,\ d=1$.
This says all three terms belong to $-H$ in the normalization
with third term $-1$. Conversely the two orders of the other
cube roots give $z=2$ for the all-equal class.

For even $e$ the maximum $N=3$ occurs just in the all-equal
class. Any other list has $N\le1$, so the loss in $(e-1)N$
strictly exceeds any gain in $2z$. For odd $e$ the maximum
is $N=2$, just in the balanced class. The same argument excludes
$N=0$ when $e\ge5$.

## 2. Differences inside an odd subgroup

When $e$ is odd and $N\ge1$, write the list as $(1,-1,b)$.
Then $z$ counts ordered differences of elements of $H$ equal
to $b$. Rotation and interchange give the same number at every
element of $bH\cup(-bH)$, two disjoint cosets. Thus
$2ez\le e(e-1)$. Equality requires every nonzero difference to
lie in this union, so
```math
         (1-x)^{2e}=b^{2e}\quad(x\in H,\ x\ne1).             \tag{2}
```
We show equality impossible for odd $e\ge5$. Reduce $(1-X)^{2e}$
modulo $X^e-1$. By (2) its remainder is
$b^{2e}(1-e^{-1}\sum_{j=0}^{e-1}X^j)$, by evaluation at the
$e$ distinct roots. In particular its coefficients at degrees
$1,2,3$ are equal. With $T=\binom{2e}{e}$ these coefficients are
```math
 A_j=(-1)^j\left(\binom{2e}{j}
      -T\prod_{k=0}^{j-1}\frac{e-k}{e+k+1}\right).
```
Now $A_2-A_1=e(2e+1)((e+1)(e+2)-T)/((e+1)(e+2))$.
Substituting the forced $T=(e+1)(e+2)$ gives
```math
              A_3-A_1=-\frac{2e^2(e+1)(2e+1)}{3(e+3)}\ne0.
```
All divisions and nonvanishings are valid since $2e+1$ and $e+3$
are at most $3e-2$ here.
It follows that $2z<e-1$, ruling out $N=1$ at a minimum.

For $e=3$, all six nonzero ordered differences fill
$\pm(1-\zeta)H$ once each. These cosets are disjoint from
$\pm H$ since $(1-\zeta)^6=-27\ne1$ outside characteristics 2 and 7.
Thus $N=2$ gives $z=0$, and $N=1$ gives $z=1$ exactly
in the stated difference class, up to swapping the first two labels
and common negation. Section 1 handled $N=0$. Maximizing $N+z$
in (1) now gives precisely the three classes.

**Prior results and scope.** In the prime-field version $e\mid p-1$,
$3e\le p-1$, equality in Section 2 already contradicts
[Hanson and Petridis, Corollary 1.5](sources.md) for $e\ge5$:
take $A=b^{-1}H$, so $A-A\subseteq\mu_{2e}\cup\{0\}$;
their bound gives $e(e-1)\le2e$. Here $2e$ properly divides
$p-1$ since $e$ is odd. The coefficient proof above needs no
splitting hypothesis. Over finite fields the stronger translate
bounds of Betsumiya et al. also overlap Section 1. The formal check
[Three.lean](Three.lean) concerns the folded coefficients, not these
geometric reductions.
