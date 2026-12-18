# The discriminant norm and a Pell equation

Let $m\ge0$. Consider the two degree-$2m+6$ partitions
$(3,2^{m+1},1)$ and $(3,3,2^m)$. Take all the normalized monic
pairs with disjoint roots and difference of degree two:

```math
 P=X^3(X-1)D^2,\qquad Q=((X-r)(X-s))^3 C^2,\qquad
 \deg D=m+1,\quad\deg C=m.
```

Here the powers in the partitions denote repetitions, and $r,s$
are unordered. Put $\mathcal D_m=\prod (r-s)^2$, once per pair.
The pairs form a finite Galois-stable set, so the norm is in
$\mathbb Q^\times$, whether or not the action is transitive.

**Theorem (square class).** In $\mathbb Q^\times/\mathbb Q^{\times2}$,

```math
 [\mathcal D_m]=[(-1)^{\lceil m/2\rceil}]
 \begin{cases}
 [2(m+1)(2m+5)]&m\ \text{even},\\
 [(m+1)(2m+3)]&m\ \text{odd}.
 \end{cases}                                                    \tag{1}
```

Consequently the total flip character on the two white triple roots
is trivial **exactly** for

```math
 m=X^2-1,\qquad Y+X\sqrt2=(3+2\sqrt2)^l,\qquad l=1,2,\ldots .
```

The first indices are $3,143,4899,166463$. This is a statement about
a character, not a determination of all the permutation groups.
The sign and the group-theoretic implications are in
[family.md](family.md). We give an absolute norm formula before
reducing it modulo squares.

## 1. Deforming the four special weights

Use the simple-pole fibres and normalized log distances of
[residue-norm.md](residue-norm.md), with weights

```math
 w_m(t)=(t,t-2,-t,-t,\underbrace{2,\ldots,2}_{m+1},
                     \underbrace{-2,\ldots,-2}_{m}).
```

Write $W$ for the pair of labels of weight $-t$, $B$ for
the first two labels and
$F_m(t)=(S_W-S_B)/(m!(m+1)!)$.
At $t=3$ the rational function $P/Q$ has logarithmic derivative
with constant nonzero numerator over the product of the distinct
linear factors, and conversely. Indeed there are $n=2m+5$ poles,
and order $n-1$ of $P/Q-1$ at infinity is equivalent to that
numerator condition. Each normalized pair corresponds to
$2m!(m+1)!$ labellings, with the positions of the two black
special labels fixed. Thus $F_m(3)=\log|\mathcal D_m|$.

Take $t$ near but not equal to 3, avoiding all nonpersistent
resonances. Let $B_m(t)$ denote the same normalized difference
using the *finite parts* in (1) of the residue note. We first show
that

```math
 B_m(t)=\sum_{j=0}^m
 \frac{2j+4}{2m+4}\binom{2m+4}{m-j} F_j(t).                   \tag{2}
```

Every contributing zero-sum block without special labels is a single
$(2,-2)$ pair: divide a larger such block by 2 and use the
degree obstruction in Section 5 of the residue note. The coefficient
of $t$ in each block sum must vanish. If the special labels split,
each part contains one black and one white special label; both
distances then cross the same two blocks, with equal contributions.
Otherwise a block $w_j(t)$ contains all four, and there are $m-j$
pairs. Its two inner distances have the same outer correction.
The number of label assignments is
$m!(m+1)!/[j!(j+1)!(m-j)!]$; the scale multiplicity of the
large block is $2j+4$, and the outer degree is
$(2m+3)!/(m+j+4)!$. This gives (2), including the uncollapsed
term $j=m$. If an inner fibre is empty its term is zero.

Let $C(z)=1+zC(z)^2$ be the Catalan series. By Lagrange inversion
the coefficient in (2) is $[z^{m-j}]C(z)^{2j+4}$; hence

```math
 \sum_{m\ge0}F_m(t)x^m=(1+x)^{-4}
 \sum_{m\ge0}B_m(t)\left(\frac{x}{(1+x)^2}\right)^m .          \tag{3}
```

These identities can be read coefficientwise: only finitely many
exceptional $t$'s need be avoided for any given coefficient.

## 2. A two-walk calculation

For a subset containing exactly two specified special labels and
no other special labels, let $i,j$ count its ordinary $+2,-2$
labels, $r=i-j,\ R=m+1-i,\ S=m-j$. The coefficient in the first
term of the finite part, including choices and normalization, is

```math
 \binom{i+j}{i}\binom{R+S}{R}(R+S+1).
```

Let $G_m(r)$ sum this over $i-j=r$. With three specified
special labels instead, the factorials in (1) of the residue note
are $(i+j+1)!\,(R+S)!$, so the final factor becomes $i+j+1$.
Exchanging $(i,j)$ with $(R,S)$ then gives $G_m(1-r)$;
only the ordinary labels are complemented. The distance-independent offsets cancel.
Subsets containing all four or neither complete pair also cancel.

For a walk of steps $+1,-1$, the series by length at endpoint
$r$ is $A_r(z)=(zC(z^2))^{|r|}/\sqrt{1-4z^2}$, as follows
from $A_r=\mathbf1_{r=0}+z(A_{r-1}+A_{r+1})$ and uniqueness
coefficient by coefficient. Thus

```math
 \sum_m G_m(r)z^{2m+1}= A_r(z)(1+z\partial_z)A_{1-r}(z).
```

Divide by $z$, put $z=\sqrt x/(1+x)$, and multiply by
$(1+x)^{-4}$ as in (3). Writing $L=(1+x)/(1-x)$, we have
$A_r=x^{|r|/2}L,\ z\partial_z=2xL\partial_x$, so the transformed
series is

```math
 g_r=\frac{x^{\max(-r,r-1)}}{(1-x)^3}(L+|1-r|).
```

The coefficients of $\log|2t-2r|$ and $\log|t-2r|$ in (3)
are respectively

```math
 g_r-g_{1-r},\qquad g_{1-r}+g_{-r}-2g_r.
```

Indeed the white pair has sum $-2t$ and the black pair $2t-2$;
adding one special label gives $-t,-t-2$ and twice $t-2$,
respectively. For $u\ge0$, substituting $r=-u,u+1$ gives the
following particularly useful form. Set

```math
 T_j=\begin{cases}\binom{j+2}{2}&j\ge0,\\0&j<0,\end{cases}
 \qquad U_m(u)=uT_{m+1-u}-(u+1)T_{m-u}.
```

Then

```math
 \exp F_m(t)=\prod_{u=0}^{m+1}
 \left|\frac{t+u}{t-1-u}\right|^{T_{m-u}}
 \frac{|t+2u|^{U_m(u)}}{|t-2-2u|^{U_{m-1}(u)}}.             \tag{4}
```

In particular at $t=3+\epsilon$ the exponent of $|\epsilon|$
is $-T_{m-2}$. Call the positive leading coefficient $G_m^*$:
in (4) set $t=3$ and replace the sole vanishing base
$|t-1-u|$ at $u=2$ by 1.

## 3. Which solutions are lost?

Use the cluster construction of Sections 2 and 3 of the residue
note, now with the **specific** perturbation $t=3+\epsilon$.
Normalize the largest distance to 1. If there is a collision, the
numerator $c$ tends to zero, and each limiting cluster is balanced
at 3. Its residue sum is exactly $\epsilon\Lambda_s$, where
$\Lambda_s$ is the number of black minus white special labels in it.
Some $\Lambda_s$ must be nonzero: otherwise all outer unit-numerator
residues, obtained by integrating around the clusters and dividing
by $c$, vanish even in the limit. This contradicts the primitive
argument in Section 2 of the residue note. Since at least one limiting
unit-numerator residue is nonzero, its corresponding $\Lambda_s$
is nonzero, so $c/\epsilon\to c_0\ne0$.

This also rules out second-level collisions even when an individual
$\Lambda_s=0$. In a cluster of size $a$ with diameter $\rho$,
a further collision would force $c\rho^{1-a}\to0$. Each subcluster
sum would then be zero at 3, hence $O(\epsilon)$. Dividing by
$c\rho^{1-a}$, all rescaled sums tend to zero, again impossible.
The implicit-function argument in the residue note only needs the
local coordinate property at a distinct-centre solution with
nonzero numerator; individual outer residues need not be nonzero.
Consequently all the scale-root multiplicities there apply here.

At 3 a balanced cluster has an even number of special labels by
parity. Thus the nonzero slope forces the two black labels together
in one cluster and both white labels together in another. The
remaining clusters are separate cancelling pairs. The list is exactly

```math
 \begin{array}{c|c|c}
 \text{cluster}&\text{weights (superscripts denote counts)}&\text{size}\\ \hline
 A&(3,1,2^{p-2},(-2)^p)&a=2p\\
 B&(-3,-3,2^{h+1},(-2)^{h-2})&b=2h+1\\
 k\text{ pairs}&(2,-2)&2\text{ each}
 \end{array}
 \qquad p,h\ge2,\quad k\ge0,\quad p+h+k=m+2 .               \tag{5}
```

The outer residues are $2,-2,0,\ldots,0$. In (5) $B$ names
a cluster, not the earlier pair of black labels.

### The two inner maps

For $A$ put the distinguished points at $0,1$, respectively.
The numerator and denominator are $X^3(X-1)D^2,C^2$ of degree
$2p$, and their difference has degree 1. Write
```math
 X=(2+z+z^{-1})/4,\quad Y=(z-z^{-1})/4,\quad
 V=C+YX D.
```
Then $Y^2=X(X-1)$ and $V(z^{-1})=C-YX D$.
The product has degree 1 in $X$; since $V\sim2(z/4)^p$ at infinity,
the lowest Laurent exponent of $V$ is $p-1$. The factor $X$
requires $V'(-1)=0$, giving
```math
 V=\frac{2}{4^p}\left(z^p+\frac{p}{p-1}z^{p-1}\right),\qquad
 c_A=\frac{(2p-1)p}{(p-1)16^{p-1}}.                          \tag{6}
```
Here and below $c_A,c_B$ denote **absolute** inner numerators.
Indeed the coefficient of $X$ in $V(z)V(z^{-1})$ is
$16^{1-p}p/(p-1)$; multiply by $2p-1$ for the logarithmic
derivative.

For $B$ put the ordered white points at $1,-1$, respectively.
The two polynomials are $D^2,(X^2-1)^3 C^2$ of degree $2h+2$,
with difference of degree 2. Put
```math
 X=(z+z^{-1})/2,\quad Y=(z-z^{-1})/2,\quad V=D+Y^3 C .
```
As before only exponents $h-1,h,h+1$ are possible. Now
$V'(1)=V'(-1)=0$, so
```math
 V=2^{-h}\left(z^{h+1}-\frac{h+1}{h-1}z^{h-1}\right),\qquad
 c_B=\frac{2h(h+1)}{(h-1)4^{h-1}}.                           \tag{7}
```
The leading coefficient of the difference has absolute value
$4^{1-h}(h+1)/(h-1)$, and the local degree at infinity is $2h$.

Conversely the symmetric and antisymmetric Laurent parts recover the
monic polynomials in both formulas: the antisymmetric part divided
by $Y$ is a polynomial in $X$, and the derivative conditions
give its required factors $X$ or $X^2-1$. There can be no further
collisions. A logarithmic derivative decaying as $X^{-n}$ needs
at least $n$ distinct finite poles, the maximum available here.
Thus each normalized inner problem has exactly one solution before
labelling the ordinary roots. The labelled counts are
$(p-2)!p!$ and $(h+1)!(h-2)!$; in the second count the two
white labels already specify the coordinate normalization.

### The outer problem

Place the centres of $A,B$ at $0,1$. The other $k$ centres
are the roots of a monic polynomial $J$. Vanishing of their
residues in

```math
 \frac{c_0\,dz}{z^a(z-1)^b J(z)^2}
```

is equivalent, at simple roots away from $0,1$, to

```math
 z(1-z)J''+[a-(a+b)z]J'+k(k+a+b-1)J=0.                   \tag{8}
```

Indeed the equation at a root is $J''/J'+a/z+b/(z-1)=0$;
the leading coefficient supplies the last term of (8). The monic
solution is unique by triangularity. Existence with simple roots
follows by maximizing
$\prod_i z_i^a(1-z_i)^b\prod_{i<j}(z_i-z_j)^2$
on $0\le z_1\le\cdots\le z_k\le1$: the maximum is positive,
interior, and its critical equations are exactly the root equations.
For $k=0$ use $J=1$. There are therefore $k!$ assignments.

Set
```math
 R_B=\binom{k+b-1}{b-1}\binom{k+a+b-2}{b-1},\qquad
 R_A=\binom{k+a-1}{a-1}\binom{k+a+b-2}{a-1}.
```
Then
```math
 \frac{|c_0|}{|J(1)|^2}=\frac{2}{R_B},\qquad
 \frac{|c_0|}{|J(0)|^2}=\frac{2}{R_A}.                      \tag{9}
```
To check the first identity put $x=1-z,\ f=J(1-x)/J(1)$.
The coefficient of $x^{-1}$ in
$x^{-b}(1-x)^{-a} f^{-2}$ is $R_B$. In fact a second
solution of (8) in the new coordinate is $f$ times an integral
of that function, by reduction of order. Write its singular part as
$\sum_{j=1-b}^{-1}d_j x^j+R f\log x$. Substitution gives
```math
 d_{1-b}=\frac1{1-b},\qquad
 j(j+b-1)d_j=(j-1-k)(j+k+a+b-2)d_{j-1}\quad(2-b\le j\le-1),
```
```math
 (b-1)R=(-1-k)(k+a+b-2)d_{-1}.
```
Multiplying yields $R=(k+1)_{b-1}(k+a)_{b-1}/((b-1)!)^2=R_B$,
where $(v)_q$ is the rising factorial. The other endpoint is
symmetric. The two residues have opposite signs and sum zero, so
one choice of numerator realizes the prescribed vector.

### The lost factor

For each $(p,h,k)$ in (5) the number of partitions of the labels is
```math
 \frac{m!(m+1)!}{(p-2)!\,p!\,(h+1)!\,(h-2)!\,k!}.
```
After inclusion of the inner labellings, outer assignments and
scale choices, this leaves $(a-1)(b-1)$ branches after division by
$m!(m+1)!$, the normalization of $F_m$. By the scale equation
(5) of the residue note and (9), the two distances are asymptotic to
```math
 \left(\frac{2|\epsilon|}{R_A c_A}\right)^{1/(a-1)},\qquad
 2\left(\frac{2|\epsilon|}{R_B c_B}\right)^{1/(b-1)}
```
for black and white respectively. Thus the product of their ratios
contributes the power $|\epsilon|^{a-b}$ and leading coefficient
```math
 M_{p,h,k}=
 \left(\frac{R_Ac_A}{2}\right)^{b-1}
 \left(\frac{2^b}{R_Bc_B}\right)^{a-1}.                     \tag{10}
```
Summing $a-b=2p-2h-1$ over the triples gives $-T_{m-2}$
by symmetry, as required in (4). Uncollapsed branches persist
with multiplicity one. Equality of leading coefficients proves
the **exact product**
```math
 \boxed{\displaystyle |\mathcal D_m|=
 \frac{G_m^*}{\prod_{p+h+k=m+2,\ p,h\ge2,\ k\ge0} M_{p,h,k}}.} \tag{11}
```
All factors are positive rationals. In particular, if $2m+5$
is prime its valuation is $m+1$: only $u=m+1$ in the odd
numerator of (4) contributes. The largest factorial argument in
(10) is at most $2m+3$.

## 4. Cancelling square factors

Work additively in the square-class group of positive rationals,
writing $e_q=[q]$ and $f_q=[q!]$, with $e_1=f_0=0$.
All series in this section are over $\mathbb F_2$. We may treat
the $e_q$, $q\ge2$, as separate symbols until the last step.
The case $m=0$ gives $5/2$ from (4); take $m\ge1$ below.

Since $b-1$ is even and $a-1$ odd, (7) and (10) give
```math
 [M_{p,h,k}]=e_{h-1}+e_h+e_{h+1}+[R_B].
```
Fix $2\le h\le m$, write $l=m-h$, and vary $0\le k\le l$.
Here $R_B=\binom{k+2h}{2h}\binom{2m+3-k}{2h}$. In factorial
notation the sum of its classes is
```math
 \sum_{k=0}^l(f_{2h+k}+f_k+f_{2m+3-k}+f_{2l+3-k})
 =e_{m+h+2}+e_{l+2}
  +\sum_{v=h}^{m+1} e_{2v+1}+\sum_{v=0}^{l+1}e_{2v+1}.       \tag{12}
```
Indeed the first and third terms fill $[2h,2m+3]$ except for
$m+h+1,m+h+2$; the others fill $[0,2l+3]$ with an analogous
gap. Use $f_{2v}+f_{2v+1}=e_{2v+1}$. The two final sums in
(12), summed over $h$, contribute $m-1$ copies of each
$e_{2v+1}$, $1\le v\le m+1$.

**Ordinary indices.** Combine $(u+3)/|2-u|$ in the leading
coefficient of (4) with the non-odd-indexed sums (that is, all
terms of (10) other than the last two sums in (12)). For a fixed
$q\ge3$ the generating series in $m$ for the coefficient of
$e_q$ is
```math
 \frac{x^{q-3}+x^{q+2}}{(1+x)^3}
 +\frac{x^{q-1}+x^q+x^{q+1}}{(1+x)^2}
 +\frac{x^q}{1+x}
 +\sum_{h=2}^{\lfloor(q-2)/2\rfloor}x^{q-h-2}.              \tag{13}
```
The four terms correspond, in order, to (4), the three consecutive
indices from $c_B$ with multiplicity $m-h+1$, and the two gaps
$l+2,\ m+h+2$. The first three terms simplify to
$x^{q-3}(1+x+x^2)$. For $q=2$ they are instead
$(1+x^4)/(1+x)^3+(x^2+x^3)/(1+x)^2+x^2/(1+x)=1+x$.
Thus for $m\ge1$ (13) and this exceptional case give exactly
```math
 \sum_{q=m+1}^{2m+2}e_q .
```

**Odd indices.** For $v\ge1$ the contribution of the other two
factors of (4) to $e_{2v+1}$ is
$U_m(v-1)-U_{m-1}(v+1)$. Its series in $m$ is
```math
 x^{v-2}\big((v+1)+vx\big)\frac{1+x+x^2}{(1+x)^2}.
```
This follows by extracting $1+x^3$ from the numerator over
$(1+x)^3$; the apparent negative power for $v=1$ cancels.
The final quotient has coefficient 1 at zero and all positive
odd degrees, and zero elsewhere. Thus for $v\le m$ the coefficient
is $m\bmod 2$; for $v=m+1,m+2$ it is $1,m+1\bmod2$
respectively, and it vanishes later. Adding the $m-1$ copies from
(12) gives
```math
 \sum_{v=1}^m e_{2v+1}+m e_{2m+3}+(m+1)e_{2m+5}.
```
Finally
```math
 \prod_{q=m+1}^{2m+2}q\,\prod_{v=1}^{m}(2v+1)
 =2^{m+1}(m+1)
 \left(\frac{(2m+2)!}{2^{m+1}(m+1)!}\right)^2 .
```
Together with the mirror sign this proves (1).

## 5. The Pell criterion

For even $m$ the positive representative in (1) has precisely
one factor of 2. For odd $m$, the two positive factors are coprime
since $2m+3=2(m+1)+1$. A square requires and, subject to the
sign, is equivalent to
```math
 m+1=X^2,\qquad 2m+3=Y^2,\qquad Y^2-2X^2=1 .
```
Here $X$ is even by reduction modulo 4, so $m\equiv3\bmod4$
and the sign is automatically positive. For completeness, if
$X\ge2,\ Y>0$, replace $(Y,X)$ by $(3Y-4X,3X-2Y)$.
The first entry is positive and the second lies in $[0,X)$
because $4/3<Y/X\le3/2$. This preserves the equation and descends
to $(1,0)$. The inverse step is multiplication by $3+2\sqrt2$,
proving the asserted parametrization.

The calculation in [product.py](product.py) implements (11), retaining
the binomial factors until after collecting factorial exponents.
It does not use (1) to compute the norm.
