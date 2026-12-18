# Root-distance products on an arbitrary resonance stratum

Research note, 18 December 2026. AI-assisted mathematical derivation.
This is a proposed proof, not a claim of priority. All poles in the
input are labelled. A pair of labels is unordered because distances
below are absolute values. The recursion gives **absolute products**;
the sign of a real algebraic norm needs a separate argument.

## 1. Statement

Let $w=(w_i)_{i=1}^n$ be nonzero complex numbers summing to zero,
$n\ge2$. Let $F(w)$ consist of distinct points $x_i$ on the
affine line, modulo complex affine maps, with

```math
 \sum_i \frac{w_i}{z-x_i}=\frac{c}{\prod_i(z-x_i)},\qquad c\ne0.
```

Equivalently the moments of orders $0,\ldots,n-2$ vanish.
Put $L(w)=|F(w)|$ and

```math
 S_e(w)=\sum_{F(w)}
 \log\left(\frac{|x_i-x_j|}{|c|^{1/(n-1)}}\right),\quad e=\{i,j\}.
```

The summand is affine invariant. Write $w_I=\sum_{i\in I}w_i$.
All sums over subsets below use nonempty proper subsets. Define

```math
 B_e(w)=\sum_{w_I\ne0}
 \left[
 {\bf1}_{e\subset I}(|I|-2)!(n-|I|-1)!
 -\frac{(|I|-1)!(n-|I|-1)!}{2(n-1)}
 \right]\log|w_I|.                                      \tag{1}
```

The first term is zero when $|I|=1$. In particular $B_e$ just
omits vanishing partial sums: it is *not* in general the answer.

**Distance recursion.** Start with $L=(n-2)!$ and $S_e=B_e$.
For every unordered partition $\pi=\{I_1,\ldots,I_k\}$ of the
labels into $k\ge2$ zero-sum blocks, put

```math
 a_s=|I_s|,\quad L_s=L(w|_{I_s}),\quad
 H=\frac{(n-2)!}{(n-k)!},\quad
 A=\prod_s(a_s-1)L_s .
```

Skip the partition when $A=0$. Form a list $v$ of length $n$
with one distinguished entry $1-a_s$ for each $s$ and $n-k$
entries equal to 1. For distinct distinguished labels put

```math
 K_{st}=\frac{B_{\{s,t\}}(v)}{(n-k)!}.                    \tag{2}
```

Subtract $AH$ from $L$. From $S_e$ subtract the following:

```math
 \begin{cases}
 A K_{st}, & i\in I_s,\ j\in I_t,\ s\ne t,\\[2mm]
 A\left(\displaystyle\frac{H S_e(w|_{I_s})}{L_s}
      -\frac{\sum_{t\ne s}a_t K_{st}}{a_s-1}\right),
      & e\subset I_s .
 \end{cases}                                               \tag{3}
```

After all subtractions the outputs are $L(w),S_e(w)$. This uses
only subset sums and partitions of smaller sets. In particular, for
integer data all primes in a rational product of distance ratios
come from nonzero input subset sums or from the auxiliary lists (2).
No polynomial for an individual solution is needed.

The count by itself is not the point of this formula. Compare
Gendron and Tahar, *Isoresidual fibration and resonance arrangements*,
Theorem 1.2 and Proposition 1.3, and the labelled tree count recalled
by Lu and Song, *Enumeration of weighted plane trees by a permutation
model*, Theorem 1.4. We include the geometric details needed for the
additional distance factors.

## 2. Local coordinates and compactness

For $k\ge2$ distinct centres $y_s$ and positive integer orders
$a_s$, let $n=\sum a_s$. Use differentials

```math
 \omega=\frac{c\,dz}{\prod_s(z-y_s)^{a_s}},\qquad c\ne0 .
```

Modulo affine maps, the $k-1$ independent residues give local
coordinates. Indeed an infinitesimal variation preserving residues
is a rational differential with zero residues, hence exact by partial
fractions. Its primitive, made zero at infinity, is $O(z^{1-n})$
and has poles of orders at most $a_s$. It is therefore
$(u z+v)/\prod(z-y_s)^{a_s}$. Comparing leading pole coefficients
in its derivative gives $\dot y_s=-(u y_s+v)/c$.
Fixing two centres kills $u,v$, then also $\dot c$. The dimensions
agree. In particular each fibre is a zero-dimensional algebraic set
and is finite, even on a resonance wall.

We will repeatedly use the following observation. A nonzero
differential of this form with at least two centres cannot have all
residues zero. Otherwise its primitive as above would have pole
orders at most $a_s-1$, total at most $n-k<n-1$, impossible for
a nonzero rational function vanishing to order at least $n-1$
at infinity.

Off the hyperplanes of vanishing partial sums the residue map is
proper over compact subsets. To see this, take a sequence and normalize
a pair realizing the largest distance to $0,1$; pass to a subsequence
so all positions converge. Suppose a group of centres collapses.
Rescale that group by its diameter $\rho$ (with a complex factor
of that modulus), obtaining at least two limiting subcentres. If
the sum of orders in the group is $a$, then the rescaled differential
divided by $c\rho^{1-a}$, using the complex scale, converges off its
subcentres to a nonzero constant times a differential of the displayed
form. The constant comes from all other groups. Some subcentre has a
nonzero limiting residue, by the observation. Contour integration
around it and boundedness of the given residues imply
$|c|=O(|\rho|^{a-1})$, hence $c\to0$. Integrating around each whole
group now gives vanishing limiting group sums, a contradiction.
Without collisions at least one residue of the unit-numerator limit
is nonzero; the convergent, nonzero residue vector thus gives a finite
nonzero limit for $c$.

In consequence over the nonresonant locus this is a finite covering
(possibly empty at this point of the argument), algebraic and locally
unramified. Its degree is constant by connectedness. Products of
$(y_s-y_t)^{n-1}/c$ over a generic fibre are rational functions of
the residues, by the field norm, or by symmetric elimination. They
have no zeros or poles there by the local description. Unique
factorization in the polynomial ring on the residue hyperplane shows
that each is a constant times integral powers of partial sums. This
argument does not assume any formula for the constant.

For simple poles the generic count is $(n-2)!$: set $x_1=0$
and use homogeneous coordinates $[x_2:\cdots:x_n]$. The moments
of orders $1,\ldots,n-2$ have no coincident-point solution, since
the Vandermonde matrix of the distinct positions would force every
cluster sum to vanish. All points are simple by the local coordinates
above (or the Vandermonde Jacobian after setting $x_2=1$).
Projective Bezout gives the count, including the trivial $n=2$
case.

## 3. A transverse perturbation and all of its branches

Take simple residues $w_i+\epsilon\lambda_i$, where
$\sum\lambda_i=0$ and no proper nonempty partial sum of $\lambda$
vanishes. We first take $\epsilon\to0$ with fixed $\lambda$.
Uncollapsed solutions give exactly one branch per element of $F(w)$.
For a collapsing sequence normalize as in Section 2. The distinct
limiting centres give a partition $\pi$ into zero-sum groups,
each of size $a_s\ge2$. Put $\Lambda_s=\sum_{i\in I_s}\lambda_i$.
Taking residues on circles around the clusters gives

```math
 c/\epsilon\longrightarrow c_0\ne0,\qquad
 \operatorname{Res}_{y_s}
 \frac{c_0\,dz}{\prod_t(z-y_t)^{a_t}}=\Lambda_s .          \tag{4}
```

Indeed at least one unit-numerator residue has nonzero limit, and
all $\Lambda_s$ are nonzero. The degree of this auxiliary map
is denoted by $H(a_1,\ldots,a_k)$ for now.

**No further levels.** Rescale the points in $I_s$ by a complex
diameter $\rho_s$ and take a subsequence. If there are any further
collisions then $c\rho_s^{1-a_s}\to0$: evaluate the individual
simple-pole residue at a colliding point, multiplying by the product
of its rescaled differences and the exterior differences. Hence
every subcentre has limiting residue sum zero by integration. Its
actual sum is then $O(\epsilon)$. But after dividing by
$c\rho_s^{1-a_s}$ all these sums tend to zero by (4), impossible by
Section 2 since at least two subcentres remain. Thus the inner
positions are distinct and give members of $F(w|_{I_s})$.

Normalize two chosen inner points in each block to $0,1$; let
$c_s$ denote its inner numerator. With this new complex scale,

```math
 \rho_s^{a_s-1}\sim
 \frac{\epsilon c_0}{c_s\prod_{t\ne s}(y_s-y_t)^{a_t}}.     \tag{5}
```

**Exact multiplicity.** Pick the first point of each block as its
moving centre, fix two such centres to $0,1$, and put
$\epsilon=t^M,\ c=t^M C,\ \rho_s=t^{M/(a_s-1)}h_s$, with $M$
a common multiple of the $a_s-1$. For each block impose all but
one of its individual residue equations; in addition impose all but
one of the block sums divided by $t^M$. These are equivalent to
the original equations for $t\ne0$. The divided sums are analytic
at zero by contour integration, and the individual equations are
analytic there by cancellation of the scale powers. At zero the
first diagonal block, in the centres and $C$, is (4); the other
diagonal blocks are the inner residue maps with numerator
$C h_s^{1-a_s}/\prod_{t\ne s}(y_s-y_t)^{a_t}$. All are invertible
by Section 2 and $h_s\ne0$. The implicit function theorem gives
one solution per choice of each root in (5) for a **fixed** small
nonzero $t$. The normalized variables are recovered from that
solution; no quotient by roots of unity remains. Conversely the
subsequence argument forces every branch into one of these finitely
many charts. The partition contributes exactly $A H$ labelled
solutions.

The same proof works on a generic single resonance with two groups
if a group is a singleton with weight zero: there are no inner
variables or inner equations for it and its multiplicity is 1.
The other group has nonresonant inner data. For $n=2$ use
$|x_1-x_2|/|c|=1/|w_1|$ directly.

## 4. The generic product

Consider the product of two distance coordinates as a ratio, oriented
temporarily to apply the rational-function argument of Section 2.
Near a general point of just one hyperplane $w_I=0$, write
$a=|I|,\ b=n-a$. There are $(a-1)!(b-1)!$ collapsing solutions
by Section 3: the two-centre map has degree one, since for fixed
centres its unit residues are nonzero and opposite. In the chart
where the centres stay apart each distance in $I$ has valuation
$1/(a-1)$ if $a>1$; use the analogous rule in its complement.
All cross distances have valuation zero. This gives exactly the
difference of the first terms of (1), including contributions from
both $I$ and $I^c$, which represent one hyperplane.

The remaining multiplicative constant in absolute value is one:
a permutation exchanging the two label pairs inverts the ratio
and the indicated monomial, without altering the constant. To pass
to an individual canonical distance, sum over edges incident to a
label $i$. The sum is $-(n-2)!\log|w_i|$ by the residue equation.
For a complementary pair of subsets of sizes $a,b\ge2$ the first
terms contribute $(a-1)!(b-1)!$ to every incidence sum. Subtracting
the common offset in (1) cancels this, and in the singleton case
leaves precisely the required negative coefficient at the singleton.
Thus (1) equals $S_e$ off resonance.

## 5. The constant from an empty fibre

For each order list with all $a_s\ge2$, sum the logarithm of
$|y_s-y_t|/|c_0|^{1/(n-1)}$ over (4). By Section 2 this sum is a
constant plus rational multiples of $\log|\Lambda_J|$ for proper
nonempty $J$. Call the constant $K_{st}$, using subset forms
with coefficients 0 and 1, so complementary choices differ only
by sign.

Here and below the constant can be extracted without any independence
assumption on logarithms. After taking the asymptotic expansion through
the constant in $\epsilon>0$, discard the $\log\epsilon$ term.
Then set $\lambda_i=u^{i-1}$ for $1\le i<n$ and
$\lambda_n=-\sum_{i<n}\lambda_i$. As $u\to0^+$, every proper
nonempty sum has leading coefficient $1$ or $-1$, so all these
logarithms have zero constant term. These are **successive** limits.
This operation on the generic left side gives $B_e(w)$.

In a cross distance the collapsed contribution per outer solution
has constant extracted from $\log|y_s-y_t|-\log|c_0|/(n-1)$.
For an inner distance, (5) gives the inner canonical logarithm minus

```math
 \frac{1}{a_s-1}\sum_{t\ne s} a_t
 \left(\log|y_s-y_t|-\frac{\log|c_0|}{n-1}\right)
```

after dropping the multiple of $\log\epsilon$. Summing over the
inner choices and roots in (5) gives (3), once $H,K$ are known.

To find both, use the auxiliary list $v$ in (2). For integral
simple residues of positive mass $d=\sum_{w_i>0}w_i$, the function
$\prod_i(z-x_i)^{w_i}$ would have degree $d$ and local degree
$n-1$ at infinity, by its logarithmic derivative. Thus $d<n-1$
forces an empty fibre. In particular $F(v)$ is empty for $k\ge2$.
Any balanced block with two or more distinguished negative entries
also has empty fibre by the same inequality. Consequently the only
contributing partitions are stars: one negative entry $1-a_s$ and
$a_s-1$ unit entries per block. Each has $(a_s-2)!$ labelled
inner solutions by nonresonance. The number of assignments of labels
times the inner and scale multiplicities is exactly

```math
 \frac{(n-k)!}{\prod_s(a_s-1)!}
 \prod_s (a_s-1)(a_s-2)!=(n-k)! .
```

All generic solutions must collapse, giving
$(n-2)!=(n-k)!\,H$. Two distinct negative entries always belong to
different stars. Hence their constant term is
$B_{\{s,t\}}(v)=(n-k)!\,K_{st}$, proving (2). This determines the
otherwise unknown constants without presupposing the distance
recursion for a second list of the same size. Equations (1)-(3)
follow by induction on the number of simple poles.

## 6. Computation

[norms.py](norms.py) aggregates unordered partitions by multiplicity,
keeping the labelled multiplicities. `finite_part` stores
$(n-1)B_e$, and `macro` stores $(n-1)K_{st}$.
`fiber` checks the incidence equation at every computed node.
The code uses integral inputs only; the preceding argument allows
complex nonzero residues. The proof concerns fibre products, not
individual fields of definition or the sign of a rational norm.
