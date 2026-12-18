# A uniform prescribed-type theorem over prime fields

Let $p$ be prime, $H=\mu_e\subset\mathbb F_p^\times$ of order
$e\ge3$, $1\le r\le(p-1)/e$, $h=er-1$. For any list
$a\in(\mathbb F_p^\times)^r$, count the labelled configurations
of [rotation.md](rotation.md) **over the algebraic closure**. Put
```math
 \beta=\max_{t\ne0}\left|\frac1e\sum_{\xi\in H}
                           \exp(2\pi i t\xi/p)\right|,
 \qquad R=\frac{M_e(a)}{\prod_{j=1}^{r-1}(ej-1)} .
```

**Theorem.** If $e\ge1024$ and $\beta\le1/10$, then
```math
                 R\ge \tfrac12\exp(-40r/e)>0.               \tag{1}
```
Moreover, as $r\to\infty$, uniformly under these hypotheses,
with $\rho=\#\{i<j:-a_i/a_j\in H\}/\binom r2$,
```math
 \log R=-\frac{h}{2e^2}\rho+
 O\left(\frac{1+\log r}{e}+\frac{r\beta}{e}
                    +\frac{r}{e^2}+\exp(-r/25)\right).      \tag{2}
```
The constants do not depend on the list, the field or its subgroup.

**Consequence for prescribed types.** For $r\ge2$ the explicit
test (1) gives existence in Bouw, Wewers and Zapponi, Problem 3.2.
The case $r=1$ has count 1 by definition. For regimes not requiring
a small maximum $\beta$, see the [weak-gap argument](weak-gap.md)
and [moving cutoff](moving-cutoff.md). The latter gives an absolute,
not numerically evaluated, threshold on $e$; neither argument
changes the explicit constants of (1).

## 1. Move the constant Fourier term into the background

For nonempty $B\subseteq[r]$, write $b=|B|$ and
$P_B=\Pr(\sum_{i\in B}a_i\xi_i=0)$ for independent uniform
$\xi_i\in H$. Define
```math
 \alpha=1-1/e,\qquad g=h/e=r-1/e,\qquad \theta=\alpha-g/p .
```
In particular $1-2/e<\theta<\alpha$. Write $(u)_k$ for a
rising factorial. The cycle form of the exact count is
```math
 (\alpha)_r R=\sum_{\sigma\in S_r}\ \prod_{B\text{ cycle of }\sigma}
                                (\alpha-gP_B).              \tag{3}
```
To see this, expand each factor and call the union of cycles
using $\alpha$ the central set $C$. Their total weight is
$(\alpha)_{|C|}=G_{|C|}/e^{|C|}$, by inserting one label at
a time. For any other cycle the weight, summed over cyclic orders,
is $-gP_B(b-1)!=-hT_B/e^b$. This is exactly (2) of the rotation
note divided by $e^r$. Singleton cycles have $P_B=0$.

Split each cycle factor instead into $\theta$ and
$-g(P_B-1/p)$. Define
```math
 c_B=-g(b-1)!(P_B-1/p),\qquad
 Z_S(y)=\sum_{\mathcal B}\prod_{B\in\mathcal B} c_B y^{-b},
```
where $\mathcal B$ runs over unordered families of disjoint
nonempty subsets of $S$, including the empty family. Singletons
are now included. Let $Y$ have gamma density
$y^{r+\theta-1}\exp(-y)/\Gamma(r+\theta)$ on $y>0$. Then
```math
 R=\frac{(\theta)_r}{(\alpha)_r}\,\mathbb E Z_{[r]}(Y).
 \tag{4}
```
Indeed $\mathbb E Y^{-t}=(\theta)_{r-t}/(\theta)_r$
for $0\le t\le r$. A family covering $t$ labels leaves exactly
the factor $(\theta)_{r-t}$ from the remaining cycles. This is
a finite expansion, including at $t=r$ because $\theta>0$.

With $\phi(t)=e^{-1}\sum_{\xi\in H}\exp(2\pi i t\xi/p)$,
orthogonality gives
```math
 P_B-1/p=p^{-1}\sum_{t\ne0}\prod_{i\in B}\phi(ta_i).
```
For $b\ge2$, Cauchy-Schwarz on two factors and
$\sum_t|\phi(t)|^2=p/e$ give the essential bound
```math
 |P_B-1/p|\le \beta^{b-2}/e.                                \tag{5}
```
For $b=1$ the left side is $1/p$. Removing $1/p$ before
estimating the cycles is essential: it eliminates a term independent
of $b$.

## 2. Positivity on the main interval

For Sections 2 and 3 first assume $r\ge64$. For $y\ge r/4$,
set $d=32/e\le1/32$. For every nonempty $S$
and $i\in S$,
```math
  1-d\le Z_S(y)/Z_{S\setminus\{i\}}(y)\le1+d.              \tag{6}
```
Induct on $|S|$, starting with $Z_\varnothing=1$. The recursion
according as $i$ is uncovered or belongs to $B$ gives
```math
 Z_S=Z_{S\setminus\{i\}}+\sum_{i\in B\subseteq S}c_By^{-b}Z_{S\setminus B}.
```
Dividing by the first term, the ratio multiplying each activity
is positive and at most $(1-d)^{1-b}$ by the preceding cases.
Since $g<r$ and $\binom{r-1}{b-1}(b-1)!\le r^{b-1}$, the
absolute sum of the corrections is at most
```math
 \frac4p+\frac{16}{e(1-d)}\sum_{j\ge0}
      \left(\frac{4\beta}{1-d}\right)^j
 \le\frac1e\left(\frac4{64}+\frac{16}{1-1/32-2/5}\right)<d .
```
Thus $Z_{[r]}(y)\ge(1-d)^r\ge\exp(-34r/e)$ throughout this
interval.

## 3. The lower tail still matters

Let $A_t$ be the sum of the absolute values of the terms of
$\mathbb E Z_{[r]}(Y)$ covering exactly $t$ labels (absolute
value after termwise integration). For $x=1,2$,
```math
 \sum_{t=0}^r A_t x^t\le
 \exp\left(\frac{3r}{e}+\frac{rx}{p}
               +\frac r e\sum_{b\ge2}\frac{x^b\beta^{b-2}}b\right).
 \tag{7}
```
In fact, for ordered sizes of total $t$, counting disjoint blocks
as in [positivity.md](positivity.md) gives
$r^{\underline t}\mathbb E Y^{-t}
 =\prod_{j=r-t+1}^r j/(j-1+\theta)\le\exp(3r/e)$.
Use (5) and the singleton bound, divide by the factorial of the
number of blocks, then drop the total size restriction. This proves
(7), which is at most $\exp(5r/e)$ for $x=1$ and
$\exp(8r/e)$ for $x=2$.

In the integral over $Y<r/4$, each term covering $t\le r/2$
has an additional factor at most
```math
 \Pr(\operatorname{Gamma}(r+\theta-t,1)<r/4)
 \le \exp(r/4)2^{-r/2}
```
by the Laplace transform at 1. For $t>r/2$ use the $x=2$
bound times $2^{-r/2}$. Therefore
```math
 \left|\mathbb E[Z_{[r]}(Y){\bf1}_{Y<r/4}]\right|
 \le \exp(r/4)2^{-r/2}\exp(5r/e)+2^{-r/2}\exp(8r/e)
 \le 2\exp(-0.09r).                                         \tag{8}
```
The probability of the discarded interval itself is at most
$\exp(r/4)2^{-r}$. For $r\ge64$ the expectation in (4)
is thus at least $\tfrac12\exp(-34r/e)$: indeed
$\exp(-0.44r)+2\exp(-(0.09-34/1024)r)<1/2$.
The ratio of rising factorials in (4) is at least
$\exp(-2H_r/e)$, since $g/p<1/e$, $\theta>1/2$, and
$\log(1+x)\le x$. This proves (1) when $r\ge64$.
For $r<64$, use (4) of [positivity.md](positivity.md)
with $v_b=1,\ H_r<6,\ K<1/16,\ F_r\le\exp(6/1023)$.
It gives $R>1/2$.

## 4. The logarithmic main term

Uniformly for $y\ge r/4$, the same recursion yields
```math
 \log Z_{[r]}(y)=\sum_{\varnothing\ne B\subseteq[r]}c_By^{-b}
                         +O(r/e^2).
```
Indeed, telescope (6) along any deletion order. The error in
replacing each log by the increment is $O(d^2)$. Replacing
the smaller-set ratio by 1 costs at most
$(1-d)^{1-b}-1\le (b-1)d(1-d)^{1-b}$ per absolute activity.
Summing by the convergent geometric bound of Section 2 (with an
extra factor $b-1$) costs $O(d/e)$ at each step. Each block
is counted once at its first deletion.

Singletons contribute at most $4r/p$. The blocks of size at
least three cost $O(r\beta/e)$ by (5). Since
$P_{\{i,j\}}={\bf1}_{-a_i/a_j\in H}/e$, the pairs contribute
$-g\binom r2(\rho/e-1/p)y^{-2}$. Thus with $L=h\rho/(2e^2)$,
```math
 \log Z_{[r]}(y)=-L(r/y)^2+O(1/e+r\beta/e+r/e^2).
```
For the upper bound on the integral use concavity:
$-L(r/y)^2\le -L+2L(y-r)/r$.
The gamma moment generating function at $2L/r\le1/e$ gives
an upper log bound $-L+O(1/e+r/e^2)$ for the integral of
the main exponential. For the lower bound, Jensen's inequality
on the full gamma law gives at least
```math
 \exp\!\left(-\frac{L r^2}{(r+\theta-1)(r+\theta-2)}\right)
       =\exp(-L+O(1/e)).
```
Restricting this last integral to $Y\ge r/4$ loses at most
$\exp(-0.44r)$. For the actual signed integral, (8) divided by
the main-interval lower bound from (6) is $O(\exp(-r/25))$.
Finally the log of the prefactor in (4) is $O(H_r/e)$. This
proves (2).

This argument does not cover fixed $e$ with arbitrarily large
$p$. It does not bound the field of definition of the solutions,
nor determine the arithmetic Galois group of a DZ passport.
