# A direct gap estimate by deleting marked blocks

Assume [the rotation formula](rotation.md) in positive characteristic
$p>er-2$. Put $H=\mu_e,\ K=\mathbb F_p(H),\ q=|K|,\ g=r-1/e$
and $\kappa=g/e$. Allow any list of nonzero coefficients over the
algebraic closure, not necessarily in $K$. Let $\omega_b^K$
be the fraction of size-$b$ subsets lying on a common $K$-line,
and define
```math
 B_K=\frac gq\sum_{b=3}^r\frac{1-\omega_b^K}{b},\qquad
 \ell=\frac{\kappa}{r(r-1)} .
```
Use $N,D=N_*-N,a^*$ from [extremal.md](extremal.md).

**Theorem (proof draft).** As $r,e\to\infty$ with
$r/e\le(\log r)/8$, uniformly over these fields and lists,
```math
 R=\frac{M_e}{G_{r-1}}=(1+o(1))\exp(-\kappa\rho/2),\qquad
 \log(M_e/M_e^*)=\ell D+B_K+o(\ell D)\quad(D>0).              \tag{1}
```
Here $\rho=N/\binom r2$. In particular the minimum is positive
and unique up to the usual equivalences for all sufficiently large
parameters in this range. This is the growing-length correction of
[outliers.md](outliers.md), including dependent exceptions, with a
different proof in a restricted range. No Gamma integrals, moving
cutoff, deformation of the exceptional coefficients or joint
realizability of putative zero-sum probabilities is used after the
initial count. The analytic inputs are the elementary Fourier
estimates of [growth.md](growth.md).

## 1. Blocks on several lines

Write $u_I=e\Pr(\sum_{i\in I}a_i\xi_i=0)$ for independent uniform
phases. For $b=|I|\ge3$, put $\delta=\min(e,r)^{-1/6}$. We have
```math
 u_I=(e/q){\bf1}_{I\text{ on one line}}+E_I,\qquad
 |E_I|\le C\big(\delta b^{-100}+1/q\big).                    \tag{2}
```
On one line this is [growth.md, (3)](growth.md). Otherwise choose a
least populated occupied line of the block, of population $s\le b/2$,
and quotient the span by it. All $m=b-s\ge b/2$ remaining labels
have nonzero images. Compose with a $K$-linear functional avoiding
these $m$ kernels; this is possible since $m\le r<q$.
Vanishing of the projected sum is necessary. Conditional on all
outside phases satisfying this constraint, exposing the phases on
the selected line still costs a factor at most $1/e$ for the
original equation. Thus
```math
        u_I\le 1/q+A_m\le 1/q+O(e^{-1}m^{-100})
```
by Fourier inversion, Holder and [growth.md, (1)](growth.md);
here $m\ge2$. This proves (2). In particular the summable error
is stronger than applying $u_I\le1/e$ separately at all sizes.
Recall $q\ge er+1$, so $e/q\le1/r$.

## 2. Complement estimates at the original conductor

For a subset $S$ of size $n$, define $R_S$ by the sampling
expansion [positivity.md, (2)](positivity.md) with population $n$
but with the parameter **$\kappa$ unchanged**. In particular,
$R_\varnothing=R_{\{i\}}=1$. Equivalently the contribution of a
fixed disjoint unordered family of total size $t$ is
```math
 \frac{F^{(n)}_t}{n^{\underline t}}\prod_I
             [-\kappa(|I|-1)!\,u_I],\qquad
 F^{(n)}_t=\prod_{j=n-t+1}^n\frac j{j-1/e}.
```
Only the full set is required to be a geometric count.
Let $\rho_S$ be its pair density when $n\ge2$, and let
```math
 \epsilon=\exp(\kappa)(1+\kappa)^2
           \left(\delta+\frac{\log r}{r}+\frac{\log r}{e}+r^{-1/4}\right).
```
Every fixed power of $1+\kappa$ times $\epsilon$ tends to zero:
$\exp(\kappa)\le r^{1/8}$ and $e\ge8r/\log r$.

For all $S$, $|R_S|\le C\exp(\kappa/2)$. More precisely, for
$n\ge2$,
```math
 |R_S-\exp(-\kappa\rho_S/2)|\le
 C\exp(\kappa/2)\left(\frac{\log r}e
     +\kappa(\delta+\log r/r)+\frac{\kappa^2}n\right).        \tag{3}
```
Indeed $F^{(n)}_t=1+O(\log r/e)$. By (2) the sum over $b\ge3$
of the size majorants divided by $b$ is $O(\delta+\log r/r)$.
The absolute series with at least one such block costs at most
$F^{(n)}_n\exp(\kappa/2)(\exp(O(\kappa(\delta+\log r/r)))-1)$.
For pairs only, condition independent pairs on disjointness as in
[positivity.md, Section 5](positivity.md): at order $j$ the error
is at most $4\binom j2/n$, also covering missing terms $2j>n$.
This gives (3) and the absolute bound follows directly from the
absolute series. In particular (3) proves the first part of (1)
and gives $R\ge\exp(-\kappa/2)/2$ eventually.

Write $F_t=F^{(r)}_t$. For every removed set $U$ of size $t$,
```math
 |F_tR_{[r]\setminus U}/R|\le C\exp(\kappa).
```
For $t\le4$ this ratio is $1+O(\epsilon)$, since the density
changes by $O(1/r)$. We also need the following **averaged**
version: when $U$ is uniform of size $t$ conditioned to contain
a fixed $i$, and $n=r-t\ge\sqrt r$,
```math
              \mathbb E|F_t R_{[r]\setminus U}/R-1|
                           \le C\epsilon .                  \tag{4}
```
Indeed the complement is a uniform sample of $n$ vertices from
the graph excluding $i$. Its edge density has mean within $O(1/r)$
of $\rho$ and variance $O(1/n)$. To check the variance, two
edge indicators on a random ordering of the sample have covariance
at most 1 in absolute value for intersecting positions, and $O(1/r)$
for disjoint positions by conditioning two independent edges of the
population on not meeting. The former pairs are a fraction $O(1/n)$.
Thus the mean absolute change is $O(n^{-1/2})$. Apply (3) and
the Lipschitz bound $\kappa/2$ for the exponential on densities
in $[0,1]$, dividing by the lower bound for $R$. This proves (4).

## 3. One marked label

Let $\Delta_i$ change just label $i$, new minus old, and use
the old value in denominators. Selecting the block containing $i$
gives the exact identity
```math
 \frac{\Delta_iR}{R}=-\frac{\kappa}r
       \sum_{b=2}^r \mathbb E_{U\ni i,\,|U|=b}
          \left[(\Delta_i u_U)\frac{F_bR_{[r]\setminus U}}R\right]. \tag{5}
```
An uncovered $i$ gives zero. For a specified $U$, the factors
on its complement telescope since $F_bF^{(r-b)}_t=F_{b+t}$;
$\binom{r-1}{b-1}(b-1)!/r^{\underline b}=1/r$.

The pair term gives $-\ell\Delta_i N+O(\kappa\epsilon/r)$.
In (2) the errors for $b\ge3$ cost
$O(\exp(\kappa)(\delta+r/q))=O(\epsilon)$ inside the sum.
For the line indicator replace the complement ratio by 1 using
(4) for $n\ge\sqrt r$, and the absolute bound on the last
$\sqrt r$ sizes. Since $e/q\le1/r$, this costs $O(\epsilon)$.
The probability of selecting $i$ in an unconditioned block is
$b/r$, so the remaining term is precisely $\Delta_i B_K$.
The whole difference is $O(\kappa/r)$ and $\kappa/r=O(\epsilon)$;
hence
```math
     \Delta_i\log R=-\ell\Delta_i N+\Delta_i B_K
                                   +O(\kappa\epsilon/r).      \tag{6}
```

## 4. Two marked signs

Suppose $e$ is odd and the list consists of signs. Change two
specified minus signs $i,j$ to plus, writing $R_{00}=R$ for
the starting value. Put $x_i=\Delta_iR/R,\ x_j=\Delta_jR/R$
and $z=\Delta_i\Delta_jR/R$. Let $m_i=\Delta_i N/(r-1)$
and likewise for $j$. From (5),
$x_i=-(\kappa/r)(m_i+O(\epsilon))$.

For $z$, a single marked block of size $b$ containing both
positions has prefactor $-\kappa(b-1)/(r(r-1))$ times the
conditional expectation of $\Delta_i\Delta_j u_U$ multiplied
by the complement ratio. The pair yields $2\ell(1+O(\epsilon))$.
All larger blocks together cost $O(\ell\epsilon)$, since on
one line the constant background cancels and the sharper bound
$C\delta b^{-100}$ in (2) has no $1/q$ term.

Two distinct marked blocks of sizes $b,d$ have prefactor
$\kappa^2/(r(r-1))$ times the expectation of the product of
their respective first differences and the complement ratio at
their union. This follows by first marking the block of $i$
and then that of $j$, so there is no factor of two. Terms
with $b>2$ or $d>2$ cost $O(\kappa\ell\epsilon)$ in total
by the same summable bound. For two pairs the partners are
uniform distinct labels outside $i,j$; independent partners in
the definitions of $m_i,m_j$ violate these restrictions with
probability $O(1/r)$. The ratio for four removed positions is
$1+O(\epsilon)$. Thus
```math
       z=2\ell+\frac{\kappa^2}{r(r-1)}m_i m_j
                         +O((1+\kappa)\ell\epsilon).
```
The second term is not negligible just because $e$ is large.
It cancels in the exact logarithmic difference:
```math
 \Delta_i\Delta_j\log R
 =\log\left(1+\frac{z-x_ix_j}{(1+x_i)(1+x_j)}\right)
 =2\ell+O((1+\kappa)\ell\epsilon).                           \tag{7}
```
Here the mismatch of $r^{-2}$ and $1/(r(r-1))$ is absorbed
since $1/r\le\epsilon$.

## 5. Summation

As in [explicit.md, Section 4](explicit.md), at most $h\le5D/r$
labels lie outside the largest $\pm H$-orbit. Move these into
that orbit with balanced incoming signs in the odd case. The
remaining deficit is at most $D$ and the line term vanishes.
Summing (6) over the moves costs $O(\ell D\epsilon)$. In the odd
case the log counts on a single orbit are symmetric in the two
populations. Summing (7) between opposite first differences as in
[explicit.md, Section 3](explicit.md) costs at most another
$O((1+\kappa)\ell D\epsilon)$. This proves (1).

For $k$ labels outside a largest line of the whole list, the sum
in $B_K$ equals $H_k+O(k/r)$ if $k=o(r)$, by the
[harmonic identity](Harmonic.lean) and the calculation in
[outliers.md, Section 5](outliers.md). Otherwise on any subsequence
with $k\gg r$, both are $O(\log r)=o(k)$. Since $k\le5D/r$
and $g/q\le1/e$, replacing $B_K$ by $(g/q)H_k$ in (1)
costs $o(\ell D)$. Also $\ell=(1-1/(er))/(e(r-1))$.
The argument gives no unrestricted-ratio result; in particular
it does not use an absolute error as a relative error when
$\exp(\kappa)$ can be arbitrarily large.

[sampling_check.py](sampling_check.py) compares the one-mark and
two-mark identities with direct cycle sums on signed rational block
weights. The [finite checks](sampling.json) test the prefactors
and ratio algebra, not the asymptotic error bounds.
