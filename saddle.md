# A relative formula on the probability simplex

Use the notation and estimates of [the moving cutoff](moving-cutoff.md).
In particular $e\mid p-1,\ er\le p-1,\ a_i\in\mathbb F_p^\times$.
The count is geometric, not a count of $\mathbb F_p$-rational points.

**Theorem (proof draft).** On the open simplex
$\mathcal S=\{w_i>0,\ \sum w_i=1\}$ put
```math
 \begin{split}
 \Phi(w)&=\frac gp\sum_{t\ne0}\log\left|1-\sum_iw_i\phi(ta_i)\right|,\\
 \mathcal L(w)&=\Phi(w)-\sum_{i=1}^r\log(rw_i),\qquad
 g=r-1/e,\quad \alpha=1-1/e,\quad \theta=\alpha-g/p .
 \end{split}                                                   \tag{1}
```
As $e,r\to\infty$, uniformly in $p$ and the list, there is a
unique minimizer $w_*$, with $rw_{*,i}=1+O(1/e)$, and
```math
 \boxed{\displaystyle
  R=(1+o(1))\,\frac{(\theta)_r}{(\alpha)_r}
                    \exp\big(\min_{w\in\mathcal S}\mathcal L(w)\big).}
                                                               \tag{2}
```
Here $(x)_r$ denotes a rising factorial. Its ratio in (2) should
not be dropped: the log of that ratio can be of order $(\log r)/e$.
In contrast to an $o(r/e)$ error in the log, (2) is a relative
estimate even for $r$ arbitrarily large compared with $e$.

When labels belong to the same multiplicative coset $a_iH$,
the minimizing weights coincide by uniqueness. Thus one variable
per occupied coset suffices. For a single coset $w_*={\bf1}/r$;
the exponent in (2) is then simply
$g p^{-1}\sum_{t\ne0}\log|1-\phi(t)|$.

## 1. The central Gaussian

In this note numbers prefixed by MC refer to the moving-cutoff note.
Take its $M=r^{1/12}$, $u_0,d_i,B_0$, and put $w_i^0=d_i/u_0$.
We first sharpen MC Sections 7-8:
```math
       I=(\sqrt{2\pi}+o(1))B_0 r^{\theta-1}\sqrt r .            \tag{3}
```
Indeed the translated paths, the near paths with $K<M$ and the
far paths already cost $o(B_0 r^{\theta-1}\sqrt r)$ in absolute
value. On the empty path at $y=u_0+v\sqrt r$, for each bounded
real $v$ we have $K=M$ eventually. The integral of MC (14) as
in MC (13) gives
```math
 \log\frac{\exp(-y)D_M(y{\bf1})}{B_0}
 =u_0\log(y/u_0)-(y-u_0)+o(1)=-v^2/2+o(1).
```
The error is uniform for bounded $v$ since $\sqrt r M/p=o(1)$
and $u_0/r=1+O(1/e)$. Also $(y/r)^{\theta-1}\to1$.
MC (23) supplies an integrable majorant $C\exp(-cv^2)$ on this
whole layer, extending its integrand by zero. This proves (3).

## 2. A finite polynomial and its stationary point

For nonempty $B$, let $w_B=\prod_{i\in B}w_i$, $b=|B|$, and
define three multiaffine polynomials
```math
 F_-(w)=-\sum_B g(b-1)!\ell_b(M)P_B w_B,\qquad
 U(w)=\sum_B\frac{g(b-1)!}p\ell_b(M)w_B,\qquad F=F_-+U .
```
Subscripts $i$ on a polynomial denote partial derivatives. MC (9)
is precisely
```math
                 1/w_i^0=u_0+(F_-)_i(w^0).                   \tag{4}
```
Our claim for the value of the finite partition function is
```math
 \log B_0=-r-\sum_i\log w_i^0+F(w^0)+o(1).                   \tag{5}
```
It matters here that replacing deletion ratios by 1 directly gives
only $O(r/e^2)$ accuracy. Instead we change the monomer weights
at the same time as we switch on the negative block weights.

Write $w=w^0$ in this section, let $f_B$ be the coefficients of
$F_-$ and $h_B$ those of $U$. For $0\le t\le1$ take the
disjoint-block partition function $D_t^-(S)$ on $S\subseteq[r]$
with monomer weights $1/w_i-t(F_-)_i(w)$ and block coefficients
$t f_B$. The empty-set value is 1. Put
```math
         L_i(S)=\frac{D_t^-(S-i)}{w_iD_t^-(S)} .
```
For every $S\ni i$, uniformly in $t$, with $m=r-|S|$,
```math
       D_t^-(S)>0,\qquad 0<L_i(S)\le1,\qquad
                  1-L_i(S)\ll (m+1)/(er).                    \tag{6}
```
Indeed, order $B-i$ arbitrarily and write $S_j$ for $S$ with
$i$ and all earlier labels in that order removed. Deletion gives
```math
 \frac1{L_i(S)}
 =1-t\sum_{B\ni i} f_B w_B
    +t\sum_{i\in B\subseteq S} f_B w_B\prod_{j\in B-i}L_j(S_j).
                                                               \tag{7}
```
Formally the left side is first read as $w_iD_t^-(S)/D_t^-(S-i)$.
By induction $0<L_j(S_j)\le1$ and $f_B\le0$, so this is at least
1. Missing blocks cost $O(m/(er))$ by the two-label version of
MC (10), using $w_i=d_i/u_0$. If the last bound of (6) holds
with constant $C$ on smaller sets, the product differs from 1 by
at most $Cb(b+1)(m+1)/(er)$. MC (10) bounds its total cost by
$O(C/e)(m+1)/(er)$. Choose $C$ large, then $e$ large.
This proves (6), including the initial singleton case.

Differentiate the log of the full partition function. Removing a
block $B$ gives a ratio $w_B$ times a product of $b$ successive
$L_i$'s. On the full set this product differs from 1 by
$O(b^2/(er))$ by (6). Removing a monomer gives $w_iL_i([r])$.
Using $\sum_B b^2|f_B|w_B=O(r/e)$ from MC (10) yields
```math
 \frac{d}{dt}\log D_t^-([r])
       = F_-(w)-\sum_i w_i(F_-)_i(w)+O(1/e^2).
```
At $t=0$ the log is $-\sum_i\log w_i$; at $t=1$ all monomers
are $u_0$ by (4). Also $\sum_i w_i(F_-)_i(w)=r-u_0$.

Next keep these monomers fixed and switch on block coefficients
$f_B+t h_B$. The same proof of (6) works unchanged: in (7)
replace the last $t f_B$ by $f_B+t h_B$, and the first
$t f_B$ by $f_B$. The additional term is nonnegative and at
most $\sum_{B\ni i}h_B w_B=O(M/p)$ by the Poisson sum. Thus the
new ratios are still in $(0,1]$, with error
$O((m+1)/(er)+M/p)$ by the same induction. The log derivative
in this second interpolation is therefore
```math
 U(w)+O\left(\sum_B h_Bw_B\left(\frac{b^2}{er}+\frac{bM}p\right)\right)
   =U(w)+O\left(\frac{M^2}{ep}+\frac{rM^2}{p^2}\right).
```
Here $\sum b^j h_B w_B\le (g/p)\sum b^{j-1}\ell_b(M)
=O(r M^j/p)$ for $j=1,2$. Both errors vanish by $p>er$.
Integrating the two derivatives and subtracting $u_0$ proves (5).

## 3. Passing from distinct labels to independent sampling

The Fourier gap makes the Taylor expansion in (1) absolutely
convergent. Pairing $t$ with $-t$, Fourier inversion gives
```math
 \Phi(w)=-g\sum_{b\ge1}\frac1b
     \mathbb E_w\left(P_{I_1,\ldots,I_b}-1/p\right),           \tag{8}
```
where the $I_j$ are independent labels of law $w$, and each draw
uses an independent phase, even for repeated labels. MC (5) applies
to these lists. Inserting $\ell_b(M)$ and restricting the expectation
to distinct labels (without renormalizing it) gives exactly $F(w)$:
the $b!$ orderings leave the factor $(b-1)!$.

Restrict now to the closed convex region $\mathcal C$ of the
simplex with $1/2\le rw_i\le2$. A repetition has probability at
most $\binom b2\sum_iw_i^2\le b^2/r$. Consequently, uniformly on
$\mathcal C$,
```math
 \begin{split}
 |F-\Phi|&\le g\sum_{b\ge1}\frac{q_b}b
                (1-\ell_b(M)+b^2/r)
        \ll rM^{-60}/e+1/e=o(1),\\
 |U-C_M|&\le\frac g{pr}\sum_{b\ge1}b\ell_b(M)
                     \ll M^2/p=o(1),\qquad
 C_M=\frac gp\sum_{b\ge1}\frac{\ell_b(M)}b .
 \end{split}                                                 \tag{9}
```
The first tail bound follows by splitting at $M/2$ as in MC (14).
The second estimate removes only the dependence of $U$ on $w$;
the constant $C_M$ itself need not be small.

## 4. Minimization

The derivatives of $\Phi$ on the simplex satisfy
```math
 |\Phi_i|\le g\sum_{b\ge1}q_b=O(r/e),\qquad
 |\Phi_{ij}|\le g\sum_{b\ge2}(b-1)q_b=O(r/e).
```
These follow by differentiating the homogeneous polynomials in (8)
and fixing one or two ordered draws, including equal labels. For
fixed parameters termwise differentiation near the simplex is
justified by the strict Fourier gap. The same bounds for $F_-$
follow by restricting to distinct labels and using
$\sum b^j(q_b+1/p)\ell_b(M)=O(1/e)$ for $j=0,1$.
For either function, adding $-\sum_i\log(rw_i)$ gives strict
convexity on $\mathcal C$: for a real vector $v$ the diagonal
term is at least $r^2\|v\|_2^2/4$ while the other quadratic form
is at most $O(r/e)\|v\|_1^2$ in absolute value.

Since $\Phi$ extends continuously to the closed simplex, the log
barrier forces a minimum of $\mathcal L$ in its interior.
Every stationary point there satisfies $1/w_i=\lambda+\Phi_i$,
where $\lambda=r-\sum w_i\Phi_i=r+O(r/e)$. Hence all lie in
$\mathcal C$ eventually, proving uniqueness and the asserted
coordinate bounds. Similarly (4) and $d_i=1+O(1/e)$ show that
$w^0$ minimizes $F_- -\sum_i\log(rw_i)$ on $\mathcal C$.
By (9) this last objective plus $C_M$ differs uniformly from
$\mathcal L$ there by $o(1)$. Therefore
```math
       F(w^0)-\sum_i\log(rw_i^0)=\min_{\mathcal S}\mathcal L+o(1).
```
Combining this with (5), (3), MC (6) and
$\Gamma(r+\theta)\sim\sqrt{2\pi}\exp(-r)r^{r+\theta-1/2}$
proves (2).
