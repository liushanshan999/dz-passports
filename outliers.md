# A harmonic correction for coefficients outside one line

This is a proposed refinement of [transfer.md](transfer.md), conditional
on the geometric and analytic arguments there. Write $q=|K|$ for
the phase-field size, $H=\mu_e$, and $D=N_*-N>0$.
Let $k$ be the number of labels outside a most populated
one-dimensional $K$-subspace. Write $H_k=\sum_{j=1}^k 1/j$,
including $H_0=0$. The letter $H$ without subscript denotes the
subgroup, not a harmonic number.

**Growing-length formula (proof draft).** As $e,r\to\infty$ in
characteristic $p>er-2$, uniformly in all lists,
```math
 \boxed{\displaystyle
  \log\frac{M_e(a)}{M_e(a^*)}
    =\frac{D}{e(r-1)}+\frac{g}{q}H_k+
                         o\!\left(\frac{D}{er}\right),\qquad
                         g=r-1/e.}                            \tag{1}
```
A uniform statement including bounded lengths is given in Section 5.
For example, let $e$ be even, $p=er+1$ prime, and take $r-1$
ones and a single coefficient outside $\mathbb F_p$. Then $D=r-1$
and $e\log(M/M_*)\to2$, not 1. Such sequences exist by taking
arbitrarily large primes $1\bmod 2r$ for each $r$.

## 1. The exact identity for independent exceptions

Scale the largest line to $K$. Denote its label set by $S$, the
other labels by $F$, $|F|=k$. First replace those other labels
by elements linearly independent modulo $K$ over $K$, writing
$M_{\rm free}$ for the resulting count. Such elements exist in the
algebraic closure. There are no balanced blocks meeting $F$.

Keep $\alpha=1-1/e,\ \theta=\alpha-g/q$ and $Y$ of Gamma shape
$r+\theta$. For $B\subseteq S$, $B\ne\varnothing$, put
$c_B=-g(b-1)!(P_B-1/q)$, $b=|B|$. Use the disjoint-block
polynomial $Z_S$ of [fourier.md](fourier.md) with these activities,
and put $J_S=\mathbb E Z_S(Y)$. Then
```math
 \boxed{\displaystyle
 \frac{M_{\rm free}}{G_{r-1}}=
       \frac{(\theta)_r}{(\alpha)_r}\,
       \frac{(\alpha)_k}{(\theta)_k}\,J_S .}                 \tag{2}
```
In fact work modulo $X_i^2=0$, write $X=\sum_{i\in S}X_i$,
$W=\sum_{i\in F}X_i$, and use $X_B=\prod_{i\in B}X_i$.
By the cycle formula $(\alpha)_r M_{\rm free}/G_{r-1}$ is the
full squarefree coefficient of
```math
        (1-X-W)^{-\alpha}(1-X)^{g/q}
                       \exp\left(\sum_{B\subseteq S}c_B X_B\right).
```
Here and below block sums omit the empty set. Taking all $F$
coefficients leaves $(\alpha)_k(1-X)^{-\theta-k}$ in front
of the exponential. A family covering $t$ core labels therefore
gets the factor $(\alpha)_k(\theta+k)_{r-k-t}$, proving (2).
The ratio $(\alpha)_k/(\theta)_k$, not a pair correction, is the
source of the second term in (1). Uniformly for $k\ge1$,
```math
       \log\frac{(\alpha)_k}{(\theta)_k}
                           =\frac gq H_k+O(e^{-2}),           \tag{3}
```
by integrating $1/(j+x)$ from $\theta$ to $\alpha$ and
summing the error against $(j+1)^{-2}$.

## 2. Masking labels in the moving cutoff

We give the needed extension of [moving-cutoff.md](moving-cutoff.md)
(MC) explicitly. Keep all $r$ coordinates and put $c_B=0$ if
$B$ meets $F$; the other coefficients are unchanged. Call these
coordinates inactive. Assume $k\le r/2$ and $e,r\to\infty$.
The full polynomial at equal arguments is $y^r Z_S(y)$. The
central comparison and tail estimate of
[extremal.md, Section 3](extremal.md) hold for this model as well.

* In MC (7) use $\psi_t$ equal to zero on inactive coordinates;
  the sign and mass of the positive zero atom are unchanged. The
  derivative has exactly the required zero coefficients there.
  In MC (8) inactive coordinates have deficit one. In (9) keep
  only $B\subseteq S$, so $d_i=1$ for inactive $i$ and
  $u_0=\sum_{i=1}^r d_i$ still includes them. Bounds (10)-(14)
  only decrease in their absolute majorants; the reciprocal
  comparison is to the masked fixed point. The inactive deletion
  ratio is identically one.
* MC (16) and the estimate using $1/(q\eta)$ are needed only
  on active blocks. Inactive monomers remain in the product in (15).
  In (17) the resonant pair sum uses just the active pairs; only
  $B_0=\exp(-r)r^r\exp(O(r/e))$ is needed for the tails.
  The stopping rule, including the small last step estimate, and
  the far-region bound (24) are unchanged. Thus the relative
  error of cutting down to the common interval of that comparison
  is still $o(r^{-3})$.
* Activating one index with a chosen scalar value affects its own
  fixed-point row by $O(1/e)$ and every other one by $O(1/(er))$.
  The same column contraction estimates apply. On the common interval
  $|y-u_0|\le r/(2M)$, $M=r^{1/12}$, the log of the active
  polynomial minus the inactive one is $\log(1+A_i)$ in the
  notation of the stability proof, since the complementary polynomials agree.
  If $n_i$ new pairs are made, this log is
  ```math
                   -\frac{n_i}{e(r-1)}+o(1/e).
  ```
  Indeed the bare pairs contribute $-g\ell_2(M)n_i/(e y^2)$;
  the singleton and uniform pair backgrounds cost $O(1/q)$.
  Correcting pair ratios costs $O(e^{-2})$, and larger blocks
  cost $O(\min(e,r)^{-1/6}/e)$ by [growth.md](growth.md).
  The same bound passes to the log ratio of $J$'s for $e\le r^2$.
  For $e>r^2$ use the single-index Gamma expansion of
  [extremal.md, Section 2](extremal.md), deleting instead of
  changing the activities through that index. The extra singleton
  and uniform pair costs are again $O(1/q)$.

Suppose now $D=o(r^2)$, so a single $\pm H$-orbit contains
$r-o(r)$ labels by pair concentration; it belongs to the largest
line. In particular $k=o(r)$. For $k>0$, $D\gg kr$: all
$k(r-k)$ cross-line pairs contribute to the cross-orbit count,
which is at most $2D+1/2$. Activate the $k$ indices one at a
time into the dominant coset. Compare the completed list to the
reference by scalar stability, treating equality separately.
The sum of the gains plus its remaining deficit is the deficit
of the free list, which differs from $D$ by at most $\binom k2$.
The accumulated $o(k/e)$ and $O(k^2/(er))$ are $o(D/(er))$.
Combining with (2)-(3) proves
```math
       \log(M_{\rm free}/M_*)=\frac D{e(r-1)}
                         +\frac gq H_k+o(D/(er)).             \tag{4}
```

## 3. Which comparisons require more than a sandwich?

Always $M_e(a)\le M_{\rm free}$: deform the exceptional labels
along a pencil to independent ones, retaining the core. The generic
phased relations are exactly those in the core, and the smooth
interior lifts from the special list as in [transfer.md](transfer.md).
That note supplies the lower bound
$(1-o(1))D/(e(r-1))$ for the log ratio. If $k\to\infty$ in
(4), then $gH_k/q\le H_k/e=o(k/e)$, so this sandwich suffices.
If $k=0$ use scalar stability directly. If $D\gg r^2$, (1)
follows by subtracting the two leading log asymptotics since
$H_k/e=o(r/e)$.

It remains to justify (1) for bounded positive $k$ and $D=o(r^2)$.
It suffices to show
```math
                   M_e(a)/M_{\rm free}=1+o_k(1/e).           \tag{5}
```
For $k=1$ equality is exact since every sum involving just one
exception is outside the line. For general fixed $k$ we must
control the possible mixed relations, not assume independence.

## 4. A bounded number of dependent exceptions

For $C\subseteq F$ of size $d\ge1$ put
```math
  U_C=\sum_{i\in C}a_i\xi_i,\quad Q_C=\Pr(U_C\in K),\quad
  h_C(t)=\mathbb E[{\bf1}_{U_C\in K}\chi(tU_C)] .
```
Here the character is evaluated only on the indicated event.
We have $|h_C(t)|\le Q_C\le1/e$, by exposing one phase modulo
the line, and $Q_C=0$ for $d=1$.
In the full cycle generating function extract the coefficient on
all the exceptional labels first. Partition $F$ by their cycles;
each such block can also contain core labels. Write
$\Psi_t=\sum_{i\in S}\phi(ta_i)X_i$. The required core coefficient
for $(\alpha)_r M_e(a)/G_{r-1}$ is that of
```math
 (1-X)^{-\theta}\exp\left(\sum_{B\subseteq S} c_B X_B\right)
 \sum_{\pi\vdash F}\prod_{C\in\pi}(d-1)!
 \left[
    \frac{\alpha-gQ_C/q}{(1-X)^d}
    -\frac gq\sum_{t\ne0}\frac{h_C(t)}{(1-\Psi_t)^d}
 \right].                                                    \tag{6}
```
Indeed, the coefficient on a set of $b$ core labels in the bracket
times $(d-1)!$ is $(d+b-1)!(\alpha-gP_{B\cup C})$ by Fourier
inversion. Products are squarefree, so no core label is used twice.
Taking first terms only gives (2) with $(\alpha)_k$ replaced by
$\sum_{\pi}\prod_C(d-1)!(\alpha-gQ_C/q)
=(\alpha)_k(1+O_k(e^{-2}))$.

For a nonzero contribution selecting $l\ge1$ second terms let $d_1,\ldots,d_l$
be their sizes, $j=\sum d_i\ge2l$. The remaining power of $1-X$
has exponent $-(\theta+k-j)$. Insert its Gamma integral with
variable $y$, and for every selected block use
```math
       (d-1)!(1-\Psi_t)^{-d}
             =\int_0^\infty s^{d-1}\exp(-s+s\Psi_t)\,ds .
```
The finite coefficient extraction commutes with these integrals.
Up to bounded factors depending on $k$, the resulting integral
has polynomial $D_{\infty,S}(y{\bf1}+\sum_i s_i\psi_{t_i})$
on the core alone, density $y^{\theta+k-j-1}$, and selected
step measures bounded by
```math
          \frac ge\,s^{d_i-1}ds\ \frac1q\sum_{t\ne0}\delta_{\psi_t}.
```
The factor $\exp(-y-\sum s_i)$ is retained. All Gamma normalizers
here and in the free expression are bounded above and below in terms
of $k$ alone; compare to $J_0=B_0 r^{\theta-1}\sqrt r$
of MC Section 7 for the masked reference in Section 2.

Apply MC (7) with these selected steps **already present** and
initial upper limit infinity for the subsequent ordered steps.
Use $u=y+\sum s_i+\sum s_{\rm ordered}$. In defining $v$ give
the omitted coordinates value 1, and compute $V$ with denominator
$r$, so only core deficits occur. The comparison (15) is still
valid: it uses the phase coupling only on active blocks. Equivalently
pad each translation vector by ones outside $S$, including the
positive atom. Its mean deficit is at least $|S|/r$ times the
core average; (8) holds to **any fixed power** by [growth.md](growth.md).
Padding multiplies the retained polynomial by $u^k$.
The terminal bound (21) uses only the last ordered step when the
upper limit binds, so is unaffected by the selected steps.

On the near part of the integral, (23) for the padded polynomial
therefore bounds the core polynomial times its exponential with
an extra factor $u^{-k}\ll_k r^{-k}$. Also $y^{k-j}\le(2r)^{k-j}$.
The loss $\exp(-cA)$ includes the deficits of the selected steps.
For each such step its integrated cost, apart from $g/e$, is bounded:
```math
  \int_0^\infty s^{d_i-1}\frac1q\sum_{t\ne0}
                \exp(-cs\Delta(\psi_t))\,ds=O_k(1),
```
using the trivial bound below one and (8) with power $k+2$
above it. The ordered paths sum exactly as in (22)-(23). For fixed
steps the translated Gaussian against $y^{\theta-1}dy$ costs
$O(\sqrt r)$. Thus this term divided by $J_0$ is
```math
          O_k\big(r^{1-\theta} r^{-j}(r/e)^l\big)
                      =o_k(1/e),                            \tag{7}
```
since $j\ge2l,\ l\ge1,\ 1-\theta\le2/e$.

On far paths use (24) with the padded monomers replaced at the
omitted labels by $u+ar$ in the **majorant**, giving the core
bound with factor $(u+ar)^{-k}$. Then
$y^{k-j}(u+ar)^{-k}\le (ar)^{-j}$.
The far estimates retain $\exp(-cA)$ with a fixed positive $c$;
the selected integrals have the same bounds as above and the
additional exponential in $r$ absorbs the polynomial factors.
These arguments also justify absolute summation: at fixed parameters
the core polynomial is bounded by $C(1+u)^r$, so the ordered
remainder bound of MC Section 6 applies after integrating the finitely
many extra polynomial densities against half the exponential.
There are boundedly many choices for fixed $k$. This proves (5)
and completes (1) by the subsequence alternatives in Section 3.

## 5. One expression for all lengths

With $L,\omega_b$ as in [lines.md](lines.md), the two estimates
combine, for **all** $r\ge2$ as $e\to\infty$, into
```math
 \boxed{\displaystyle
 \log\frac{M_e(a)}{M_e(a^*)}
   =\frac D{e(r-1)}+\frac rp\sum_{b=3}^r
               \frac{1-\omega_b}{b L^{b-1}}
                 +o\!\left(\frac D{er}\right).}              \tag{8}
```
The second term is omitted in characteristic zero. For bounded $r$
this is [lines.md, (1)](lines.md); suppose $r\to\infty$.
For every list $k=O(D/r)$: the number of pairs on different
lines is at least $rk/2$ by the largest population bound,
and at most $2D+1/2$. If $L>1$, then $q\ge p^2$ and
$1-\omega_b\le bk/r$ since each line lies in one class.
Both corrections are $o(D/(er))$, by $p>er-2$ and the
geometric series in $L^{-1}$.

For $L=1$, $q=p$ and the classes are exactly the lines.
For a random subset of size $b$ the probability of missing the
largest line entirely is at most $(k/r)^b$. If $k=o(r)$, then
```math
 \sum_{b=3}^r\frac{1-\omega_b}{b}
 =\sum_{b=1}^r\frac{1-\binom{r-k}b/\binom rb}{b}+O(k/r)
 =H_k+O(k/r).
```
The missing first two terms are $O(k/r)$. For the last equality,
the difference of the middle sum at $k$ and $k-1$ is
$\sum_{b=1}^r\binom{r-b}{k-1}/(k\binom rk)=1/k$
by Pascal summation, and the sum starts at zero. If $k\gg r$
both sums are $O(\log r)=o(k)$. These alternatives suffice by
subsequences. Replacing $r$ by $g$ in the harmonic term costs
at most $H_k/(eq)$, negligible on the stated scale. This proves (8).

## 6. An elementary infinite family without the moving cutoff

Here is a shorter test of the correction. Assume $r\to\infty$,
$e$ is even, $e\mid p-1$, $er<p=o(e^2)$, and $k\ge1$
is fixed. Compare $r$ ones to $r-k$ ones and $k$ arbitrary
entries outside $\mathbb F_p$, not necessarily independent. Then
```math
                e\log(M/M_*)=k+(er/p)H_k+o(1).              \tag{9}
```
This only uses the exact count and [positivity.md, (2)](positivity.md).
In particular it proves a discrepancy from the pair-only formula
without assuming any of the uniform analytic extensions.

Write $w_b=1-\binom{r-k}b/\binom rb\le kb/r$.
For the reference list, $u_2=1$ and
$|u_b-e/p|\le\beta^{b-2}$ for $b\ge3$, by the second moment
as in [fourier.md, (5)](fourier.md). The nonzero frequencies occur
in orbits of size $e$, so Parseval gives
$\beta\le\sqrt p/e=o(1)$. Summing the geometric series yields
```math
                \sum_{b=3}^r|u_b-e/p|=o(1) .                 \tag{10}
```
For the changed list a block hitting just one exceptional label
cannot sum to zero. If it hits at least two and also contains
a core label, first project modulo the line. An exceptional phase
is then fixed if a solution exists, and subsequently a core phase
is fixed by the original equation. Thus $u_B\le1/e$.
The contribution of such terms to the scaled single-block difference
is at most $O(r\sum w_b/(eb))=O_k(r/e)$. Blocks entirely outside
have sampling probability at most $(k/r)^b$, so cost $O_k(1/r)$
for $b\ge2$.

In both lists $u_B\le v_b$, where $v_b=1$ up to $k+2$
and $v_b=e/p+\beta^{b-2}+1/e$ thereafter. Thus
$V=\sum_{b=2}^r v_b=O_k(1)$, since $r/e=o(1)$.
In the difference of the two sampling expansions, a family of
ordered sizes with total $t$ has identical products unless it
hits a changed label, an event of probability at most $kt/r$.
The products are nonnegative and bounded by $\prod v_{b_i}$.
Using $F_t=1+O(H_r/e)$, the absolute cost of all families with
at least two blocks, **after multiplying by $e$**, is bounded by
```math
 O\!\left(\frac{ek}r K_0 V
             \left(\exp(K_0 V)-1\right)\right)=o(1),
 \qquad K_0=(er-1)/e^2.
```
Indeed, in the sum weighted by $t=\sum b_i$, mark one size to
cancel its $1/b_i$, then sum the other sizes without a total cutoff.

Consequently the scaled difference $e(R-R_*)$ is
```math
       r w_2/2+(er/p)\sum_{b=3}^r w_b/b+o(1)
                = k+(er/p)H_k+o(1).
```
Here $r w_b/b\le k$ controls (10); the $F_b-1$ and
$eK_0-r$ errors vanish by the same bounds. Both ratios tend
to 1 by the absolute sampling expansion, so passing to logs gives
(9). Choosing a prime $p\equiv1\bmod 2r$ above $r^3+1$ and
setting $e=(p-1)/r$ proves the limit $k+H_k$ on an infinite
family. In particular $k=1$ gives 2, whereas $D=r-1$ predicts
1 if the extra term is omitted.

[outlier_check.py](outlier_check.py) compares the exact identities
(2) and (6) with direct cycles and checks the Pascal sum. Its
growing examples include $e$ comparable to $r$ and $e$
near $r^2$, distinguishing (1) from the easier regime of (9).
