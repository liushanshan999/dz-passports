# An explicit stability range without a moving cutoff

Assume $e\mid p-1$, $2\le r\le(p-1)/e$, and
```math
                      \gamma=\sqrt p/e\le 1/25.
```
Allow arbitrary nonzero coefficients over an algebraically closed
field of characteristic $p$. Write $R=M_e/G_{r-1}$, and let
$a^*$ be the all-equal type for even $e$ or the balanced
opposite type for odd $e$. Use $D=N(a^*)-N(a)$ as in
[extremal.md](extremal.md). Let $\omega_b$ be the fraction of
size-$b$ subsets of coefficients on a common $\mathbb F_p$-line.
Set
```math
 K=\frac{er-1}{e^2},\quad F_t=\prod_{j=r-t+1}^r\frac j{j-1/e},
 \quad c=\frac{KF_2}{r(r-1)}=\frac1{e(r-1)-1},\qquad
 B=\frac{Ke}p\sum_{b=3}^r\frac{F_b(1-\omega_b)}b .
```

**Explicit theorem (proof draft).** For every such list,
```math
 \begin{split}
 |R-1|&\le3\gamma^2,\\
 |R-R_* -cD-B|&\le20\gamma\,cD,\\
 |\log(M_e(a)/M_e(a^*))-cD-B|&\le21\gamma\,cD .              \tag{1}
 \end{split}
```
In particular the minimum is positive and unique up to phase,
permutation and common scaling. This is a sufficient range, not
an evaluation of the absolute threshold in [moving-cutoff.md](moving-cutoff.md).
The proof needs only the exact [rotation count](rotation.md),
its [sampling expansion](positivity.md) and Parseval.

## 1. Absolute bounds

In the sampling expansion write $u_I=eP_I$ for independent uniform
phases. A pair has $u_I=1$ precisely when it is resonant and
zero otherwise. If all its coefficients lie on one prime-field
line, a block of size $b\ge3$ has
```math
                    |u_I-e/p|\le\gamma^{b-2}.
```
Indeed scale into the prime field, use the normalized Fourier
second moment $1/e$ and the maximum $\sqrt p/e$ off zero by
invariance on size-$e$ orbits. If the block spans at least two
dimensions, fixing all but two independent coefficients determines
both remaining phases, so $u_I\le1/e$.

Take $v_2=1$ and $v_b=e/p+\gamma^{b-2}+1/e$ for $b\ge3$.
Then $0\le u_I\le v_b$. Since $r/e<\gamma^2$ and $e>1250$,
```math
 \begin{split}
 V=\sum_{b=2}^r v_b&\le2+\gamma/(1-\gamma)+\gamma^2<2.05,\\
 F_t&\le\exp(r/(e-1))<1.01,\quad K<\gamma^2,\\
 \exp(KV)-1&\le2.1\gamma^2 .
 \end{split}                                                  \tag{2}
```
Use $\exp(x)\le1/(1-x)$ on $0\le x<1$. Summing absolutely over
ordered block sizes after division by the factorial of the number
of blocks gives $|R-1|\le1.01(\exp(KV)-1)<3\gamma^2$.

## 2. A first difference with the background retained

For lists $a,a'$ differing on at most $h$ labels, write
$\Delta$ for value on $a$ minus value on $a'$, and use the
same $c$ and the functional $B$ above. We claim
```math
              |\Delta R+c\Delta N-\Delta B|
                              \le 3\gamma K h/r.              \tag{3}
```
The one-pair term is $-c\Delta N$. For a single larger block
subtract the common-line approximation $ (e/p){\bf1}_{\rm line}$
from each $u_I$. The difference of errors is bounded by
$2\gamma^{b-2}+1/e$: if both blocks are mixed, their values
belong to $[0,1/e]$. The difference is zero unless the block
hits a changed position, of probability at most $bh/r$.
The removed terms give exactly $\Delta B$.

For two or more blocks of total size $t$, use the hit probability
$th/r$ and the product bound $\prod v_{b_i}$ for the absolute
difference, since both products are nonnegative. Summing with weight
$t=\sum b_i$ marks one block and cancels its $1/b_i$.
The resulting total error, divided by $Kh/r$ for $h>0$, is at most
```math
  1.01\left(\frac{2\gamma}{1-\gamma}+\frac re+
                  V(\exp(KV)-1)\right)<3\gamma
```
by (2). This proves (3).

## 3. A second difference for opposite signs

When $e$ is odd and all entries belong to $H,-H$, let $R_j$
be the value with $j$ plus signs. For $0\le j\le r-2$,
```math
        |R_{j+2}-2R_{j+1}+R_j-2c|\le10\gamma c.              \tag{4}
```
The left difference is the mixed difference of two specified signs.
The pair term is exactly $2c$ because $N=j(r-j)$.
In every block the line background is constant under sign changes.
Put $w_b=\gamma^{b-2}$, including $w_2=1$.
An individual first or mixed difference of $u_I$ has absolute
value at most $2w_b$ or $4w_b$, respectively.

For ordered sampled blocks, both labels must be covered. In one
specified block of size $b$ the probability is $b(b-1)/(r(r-1))$.
In two specified different blocks of sizes $b,d$, in the given
order, it is $bd/(r(r-1))$. In the first case the changed factor
costs $4w_b$, in the second $4w_bw_d$; use $v$ for all
unchanged factors. Summing marked blocks as before and excluding
the isolated pair gives the error bound
```math
 \frac{4\cdot1.01 K}{r(r-1)}
    \left[T-1+T(\exp(KV)-1)+K Z^2\exp(KV)\right],
 \quad T=\sum_{b\ge2}(b-1)w_b=Z^2,\quad Z=(1-\gamma)^{-1}.
```
Here the two different blocks are ordered, so their marking cancels
two factors in the factorial. Since $T<1.09,\ T-1\le2.13\gamma$
and $\exp(KV)\le1.01$, (2) bounds this by $10\gamma c$.

By $R_j=R_{r-j}$, the first difference between $j$ and $j-1$
for $j>(r+1)/2$ is half the sum of $2j-r-1$ consecutive
second differences. This many pairs are gained by switching one
plus to minus. Summing until balance, and using global negation if
necessary, proves
```math
                  |R_j-R_*-cD_j|\le5\gamma cD_j .           \tag{5}
```

## 4. Arbitrary lists

Take a most populated orbit under $\pm H$, and let $h$ be the
number of labels outside it. With orbit sizes $s_i$, the number
of cross-orbit pairs is $(r^2-\sum s_i^2)/2\ge rh/2$.
It equals $D$ for even $e$. For odd $e$, $4N\le\sum s_i^2$,
so $rh\le4D+1$. Thus $rh\le5D$ whenever $D>0$.
For $D=0$ the list already has the reference type, by the
pair maximum argument in [extremal.md, Section 1](extremal.md).

Move all $h$ labels into this orbit. For odd orders give the
incoming labels balanced signs among themselves. Their new mutual
pair count is $\lfloor h^2/4\rfloor$, at least their previous
count, and cross pairs can only increase. For even orders the
completed list is the reference. In both cases $D'\le D$ and
$B'=0$. Combine (3) and (5), noting $Kh/r\le c rh\le5cD$.
This proves the second estimate of (1). As $20\gamma<1$ and
$B\ge0$, it proves strict minimality.

Finally $1-\omega_b\le bh/r$, whence $B\le1.01 Kh/r\le5.05cD$.
Thus $0\le R-R_*\le7cD$. Replacing this difference by the log
ratio costs at most $7cD\cdot3\gamma^2/(1-3\gamma^2)\le\gamma cD$
by the mean value theorem. This proves (1).

For split scalar lists $B=0$. For general lists this proves the
corrected gap [outliers.md, (8)](outliers.md) when $p=o(e^2)$:
$c=(1+O(1/e))/(e(r-1))$, and replacing $KF_b$ by $r/e$
costs a relative $O(\gamma^2)$ in the nonnegative background
term by (2) and $1/(er)\le\gamma^2$. This conclusion does not
depend on the moving cutoff, the projection argument, or the
prime-line resultant.
