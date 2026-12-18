# Uniform counts beyond the prime field

Let $k$ be algebraically closed of characteristic zero or of
characteristic $p>er-2$, with $p\nmid e$ in the latter case.
For $e\ge3,\ r\ge1$ and $a\in(k^\times)^r$, use
the labelled geometric count $M_e(a)$ of [rotation.md](rotation.md),
$R=M_e(a)/G_{r-1}$, and the fraction $\rho$ of resonant pairs
when $r\ge2$. In positive characteristic put
```math
                 H=\mu_e,\qquad K=\mathbb F_p(H),\quad q=|K|.
```
In particular $q\ge er+1$, since $q\equiv1\bmod e$ and
$q\ge p>er-2$. We call a list scalar if it lies in a common
one-dimensional $K$-subspace, so it can be scaled into $K^\times$.

**Transfer theorem (proof draft).**

1. There exists an absolute $e_0$ such that $M_e(a)>0$ for every
   input with $e\ge e_0$. As $e,r\to\infty$, with no restriction
   on their relative growth,
   ```math
                (e/r)\log R=-\rho/2+o(1) .                    \tag{1}
   ```
   This holds for arbitrary coefficients, not just scalar lists.
2. In positive characteristic the minimum over all lists equals
   the minimum over $K^\times$, **for every** $e,r$ as above.
   For all sufficiently large $e$ the minimizer is unique up to
   the equivalences of [extremal.md](extremal.md), in all the fields
   above. It is one coset for even $e$, one balanced pair of
   opposite cosets for odd $e$. For $r\ge2,\ D>0$, uniformly,
   ```math
      \log(M_e(a)/M_e(a^*))\ge(1-o(1))\,D/(e(r-1)).
   ```
3. The relative formula of [saddle.md](saddle.md) holds for scalar
   lists when $e,r\to\infty$, with $p$ replaced by $q$ in
   Fourier averages and background terms. The relative gap (A) of
   [extremal.md](extremal.md) holds for scalar lists if $K=\mathbb F_p$,
   $p>e^{4/3}$, or $r\to\infty$, and for all characteristic-zero
   lists. A [short-list correction](lines.md) is necessary in general.

These are statements about moment equations, not about logarithmic
differentials with residues outside the prime field.

## 1. Scalar lists

Use any nontrivial additive character of $K$ in place of the prime
character. Fourier inversion on $K$ gives
```math
 P_B-1/q=q^{-1}\sum_{t\in K^\times}\prod_{i\in B}\phi(ta_i).
```
The background parameters are now $\alpha=1-1/e,\ g=r-1/e$,
$\theta=\alpha-g/q$; in particular $1-2/e<\theta<\alpha$.
The cycle and Gamma identities of [fourier.md, Section 1](fourier.md)
are unchanged with this substitution. Separate the field size $q$
from the characteristic $p$, which still controls the geometric
count and the auxiliary-polynomial multiplicities.

Here are the precise changes needed in [moving-cutoff.md](moving-cutoff.md)
(MC), to ensure that the substitution does not assume a prime field.

* Instead of MC Section 1 use [growth.md](growth.md). The frequency
  gap is $q^{-o(1)}$ and the averaged moment (4) is stronger by
  $1/e$ for $b\ge2$. In MC (5) replace $e^{-7/6}$ by
  $\delta/e$, where $\delta=\min(e,r)^{-1/6}$. The original
  factor holds unchanged for $p>e^{4/3}$ or $K=\mathbb F_p$.
* In MC Sections 2-8 every field denominator, frequency range and
  atom mass uses $q$. The measure of the positive zero atom is
  $(q-1)/q$. In (16) use $\chi(t a_i\xi_i)$; the product is
  one on balanced phases by additivity. The zero vector is realized
  by averaging on **all** of $K$, since every $a_i\ne0$.
  The gap is uniform in the label because each $a_i$ permutes
  $K^\times$. In particular $M/(q\eta)=o(1)$ for $M=r^{1/12}$.
  The sums in (10), (12), (14) and (22) need only the stated moments
  and $q>er$. In (17) the error $r/e^{7/6}$ becomes $r\delta/e$.
  The bounds for the empty and translated paths and the central
  Gaussian in [saddle.md](saddle.md) therefore still apply. The
  interpolation and minimization there use only (5), (10) and the
  background inequalities above.
* For bounded $r/e$ and growing lengths, use (8) of
  [positivity.md](positivity.md) directly. For $b\ge3$ one can
  take $v_b=e/q+O(\delta b^{-200})$. Thus its large-block
  parameter is $O((r/e)(\log r/r+\delta))=o(r/e)$.
  The harmonic factor differs from 1 by $O(\log r/e)=o(r/e)$,
  and $\lambda^2/r=o(r/e)$. This proves (1) also when the
  $O(1)$ log error of MC alone would be insufficient.

For the gap theorem, if $e\le r^2$, the large-block estimates
in Sections 3-4 of [extremal.md](extremal.md) use $\delta/e$
in place of $e^{-7/6}$; in particular the right side of (7) there
becomes $O((d/r)(\delta/e+e^{-2}))=o(d/(er))$. The cutoff tail
remains $o(r^{-3})$. If $e>r^2$, the one- and two-coordinate
errors in its Section 2 use $O(\delta/e)$ and
$O(\delta/(er))$ for the single large block. Both suffice for
growing $r$. For bounded $r$ use the stronger saving from the
last paragraph of [growth.md](growth.md) in the two stated field
ranges. The proof by sequences gives absolute simultaneous lower
bounds on $e,r$ for the unbounded-length assertion. For positivity
alone any bounded $r$ is covered by $e\ge3r$.

## 2. Specialization to the phase field

In positive characteristic let $V$ be the $K$-span of all labels.
For every $K$-linear form $f:V\to K$ nonzero at every label,
```math
                   M_e(f(a))\le M_e(a).                      \tag{2}
```
Indeed the list $f(a)+s(a-f(a))$ over $k((s))$ has exactly
the phased zero sums of $a$. Each sum vanishing on $a$ also
vanishes on $f(a)$, and the converse for the pencil follows at
$s=1$. By the exact formula the generic count equals $M_e(a)$.
At $s=0$ every interior solution lifts uniquely into the pencil:
fix $x_1=1$ and use the invertible Vandermonde Jacobian on the
remaining coordinates, with row factors $ej-1$ invertible.
Distinct reductions give distinct lifts. This proves (2).

Uniform random $f$ misses the required nonvanishings with probability
at most $r/q<1$. Thus (2) proves equality of the two minima,
because lists in $K^\times$ are themselves allowed. Conditional
on nonvanishing we can also arrange
```math
            \rho(a)\le\rho(f(a))\le\rho(a)+e/(q-r).          \tag{3}
```
For each nonresonant pair there are $e$ possible new equations
$f(a_i+\xi a_j)=0$, each of probability $1/q$ before conditioning.
Average their indicators. The error in (3) tends to zero with $r$.

For uniqueness, suppose the scalar minimizer is unique of the
specified type. For $r=2$ the explicit two-label formula suffices.
If the given list lies in a common $\pm H$-orbit, a nonvanishing
projection preserves its type. Otherwise select two labels not in
the same such orbit. We may avoid every zero label and also the at
most $2e$ equations forcing this pair into one orbit, since
$r+2e<q$ for $r\ge3,\ e\ge3$. The projected list then fails
to minimize, so the original fails by (2). This proves the claim.

## 3. Characteristic zero and the upper bound

First, every fixed characteristic-zero list has exactly the same
phased zero-sum pattern as a list over a sufficiently large split
prime field, identifying the roots by a chosen generator. Indeed
the required equations and forbidden equations are finitely many
linear forms over $\mathbb Q(\mu_e)$. The common solution space
of the required ones is defined there, and the forbidden hyperplanes
are all proper in that space by the given list. Over this infinite
field choose a point outside their union; include the coordinate
hyperplanes among the forbidden ones. Clear denominators and reduce
at any split prime avoiding the finitely many nonzero norms involved.
There are arbitrarily large such primes: take $n$ divisible by
$e$ and any finite set of excluded primes, then a prime divisor
of $\Phi_e(n)>1$ for large $n$ is new and has $n$ of order
$e$ modulo it. The same construction works simultaneously for
the reference list $a^*$. By [rotation.md](rotation.md), counts
and pair statistics are preserved. Thus all uniform scalar
prime-field statements about these quantities transfer to
characteristic zero, including the relative gap.

For the opposite inequality to (2), take any positive-characteristic
list. We can first realize its exact pattern in a finite extension
of $K$: use the same linear-space argument over $\overline K$,
then take a field containing the finitely many chosen values. Lift
those values multiplicatively by Teichmuller representatives in
the corresponding unramified extension of $\mathbb Q_p$.
All pair resonances persist and no new ones can appear, since the
lifts preserve the phases and negation ($p$ odd for $r\ge2$).
Higher relations need not persist. The same smooth lifting argument
as in (2), enlarging the residue extension for the finitely many
interior points if necessary, gives
```math
               M_e(a)\le M_e(\widetilde a),\qquad
                         \rho(\widetilde a)=\rho(a).          \tag{4}
```
The right side is a characteristic-zero count. This does not lift
the full resonance pattern, which would in general be impossible.

Apply the scalar lower bound to (2)-(3) and the characteristic-zero
upper bound to (4). After taking logs and multiplying by $e/r$,
the two sides differ by $o(1)$. This proves (1). Positivity for
all sufficiently large $e$ follows from (2) and the scalar result,
using [Theorem A](positivity.md) if $r$ is bounded. The proof
provides no numerical threshold.

## 4. A lower bound for the gap, down to one pair

Suppose $r\to\infty$ and $e\to\infty$. In (3), count only
potential new resonances between distinct $\pm H$-orbits:
within one such orbit a nonvanishing projection preserves all
relationships. Write $U$ for the number of cross-orbit pairs.
For even $e$, $U=D$. For odd $e$ let $s_j$ be the orbit
populations. Then $4N\le\sum s_j^2$, so
```math
              2U=r^2-\sum s_j^2\le 4D+1 .
```
For $D>0$, choose a nonvanishing projection gaining at most
$Ue/(q-r)=o(D)$ new pairs by the same averaging as in (3).
The scalar gap theorem in Section 1 and (2) give the lower bound
with relative error $o(1)$ even for $D=1$. The comparison list
$a^*$ is itself scalar. For bounded lengths use
[lines.md, (1)](lines.md), whose extra term is nonnegative and
whose error is $o(1)$ after multiplication by $e$.
In characteristic zero use Section 3. A sequence violating the
uniform lower bound has either a constant-length subsequence or a
subsequence of diverging lengths, contradicting these two arguments.
Since $D=0$ exactly for the stated types, this proves uniqueness.
