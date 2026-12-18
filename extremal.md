# Which prescribed types have the fewest solutions?

Let $p$ be prime, $e\mid p-1,\ 2\le r\le(p-1)/e$, and
$H=\mu_e$. Compare the labelled counts $M_e(a)$ of
[rotation.md](rotation.md) over all lists in $(\mathbb F_p^\times)^r$.
We identify types up to permutation, independent multiplication of
entries by elements of $H$, and a common nonzero scalar. Each
operation preserves the count by the equations or the block formula.

**Extremal theorem (proof draft).** There is an absolute $E$ such
that for all $e\ge E$ the minimum is positive and the minimizing
type is unique up to the above equivalences:

* for even $e$, all entries belong to one coset;
* for odd $e$, the entries belong to $C,-C$ for one coset $C$,
  in numbers $\lfloor r/2\rfloor,\lceil r/2\rceil$.

More precisely, let $a^*$ be the displayed type, $N(a)$ the
number of resonant unordered pairs, and $D=N(a^*)-N(a)$.
Uniformly as $e\to\infty$, **including bounded $r$**, whenever
$D>0$,
```math
 \boxed{\displaystyle
   \log\frac{M_e(a)}{M_e(a^*)}=(1+o(1))\frac{D}{e(r-1)}.}     \tag{A}
```
The error is relative to the gap itself, down to a single lost pair.
The proof uses [the moving cutoff](moving-cutoff.md), abbreviated
MC, but not the relative formula. The threshold is not evaluated.

## 1. Concentration before local comparisons

The maxima of $N$ are $\binom r2$ for even $e$ and
$\lfloor r^2/4\rfloor$ for odd $e$, with equality precisely on
the stated types. The even case is immediate. In the odd case, a
group of $s$ labels in one opposite pair contributes at most
$\lfloor s^2/4\rfloor$, with equality precisely at balance.
Splitting $r$ into at least two parts makes the sum of the squared
sizes at most $(r-1)^2+1$, which suffices also for $r=2$.

Positivity follows from MC. Suppose (A) fails along a sequence
with $e\to\infty$ and relative error bounded away from zero.
Pass to a subsequence with bounded $r$ or $r\to\infty$. In the
latter case if $D/r^2$ stays bounded below by a positive constant,
subtract MC (1) for the two lists to get (A) immediately. It thus
suffices for unbounded lengths to treat $D=o(r^2)$, passing to a
further subsequence if necessary.

For even $e$, resonance means equality of cosets. The sum of the
squares of their proportions therefore tends to 1, so some coset
has $r-o(r)$ labels. For odd $e$, partition the cosets into
opposite pairs and write $u_j,v_j$ for the two proportions in
pair $j$. Then
```math
      4N/r^2=4\sum_j u_jv_j
       =\sum_j(u_j+v_j)^2-\sum_j(u_j-v_j)^2\le1 .
```
The balanced example tends to equality. Thus a single opposite pair
contains $r-o(r)$ entries, each side having $r/2+o(r)$ labels.
In both cases moving any outside label into a dominant coset gains
at least $r/4$ resonant pairs eventually. On a single opposite
pair, choosing representatives $+1,-1$, a change towards balance
may gain just **one** pair, so a first-order error estimate alone
will not suffice.

## 2. The regime $e>r^2$, including bounded lengths

Use the Gamma expectation $J=\mathbb E Z_{[r]}(Y)$ of
[fourier.md, (4)](fourier.md). The prefactor is independent of type
and positive. For a function of lists write $\partial_i$ for a
finite difference between two choices at label $i$, keeping others
fixed. For $i\ne j$, uniformly in the choices, we claim
```math
 \begin{split}
 \partial_i J&=-\kappa\partial_i N+o(1/e),\\
 \partial_i\partial_j J&=-\kappa\partial_i\partial_j N+o(1/(er)),
 \qquad \kappa=\frac{g}{e(r+\theta-1)(r+\theta-2)}
                       \asymp\frac1{er}.                    \tag{1}
 \end{split}
```
The single two-element block gives the displayed term exactly;
singletons are independent of type. By MC (5), a single block of
size $b\ge3$ has total absolute weight over choices at most
```math
    \frac{gq_b}b\ r^{\underline b}\mathbb E Y^{-b}
      \le \frac{gq_b}b\exp(4H_r/e).
```
Requiring one or both specified labels multiplies this bound by
$b/r$ or $b(b-1)/(r(r-1))$, respectively. Indeed the majorant
does not depend on the subset. The sums for $b\ge3$ are therefore
$O(e^{-7/6})$ and $O(e^{-7/6}/r)$. For at least two blocks
of sizes $b_1,\ldots,b_s$ and total $t$, the same majorant is
```math
      \frac{\exp(4H_r/e)}{s!}\prod_{\ell=1}^s\frac{gq_{b_\ell}}{b_\ell}.
```
This follows by counting ordered disjoint subsets and then forgetting
the order. Require the union to contain the specified labels, at
cost $t/r$ or $t(t-1)/(r(r-1))$. All other terms vanish under
the difference, and taking differences costs at most a factor four.
Since $\sum b^j gq_b/b=O(r/e)$ for $0\le j\le2$, summing over
$s\ge2$ with weight $t^j$ costs $O((r/e)^2)$ before the
division by $r^j$, by expanding $t^j$. This proves (1) as
$r/e\to0$. Here $r^{\underline t}\mathbb E Y^{-t}$ is bounded
by the displayed harmonic factor by multiplying $j/(j-1+\theta)$.

In this regime $J=1+O(r/e)$ by the same majorant, and
$\kappa=(1+o(1))/(e(r-1))$. For bounded $r$, summing the
first line of (1) over at most $r$ changes and taking logs proves
(A) since $D\ge1$.

## 3. Comparing nearby types when $e\le r^2$

Now $r\to\infty$. We compare the real positive polynomials at
cutoff $M=r^{1/12}$. Denote by $d^a,u_a,B_a$ the reference
quantities MC (9), (13) of list $a$. If two lists differ on at
most two coordinates then
```math
             \|d^a-d^{a'}\|_1=O(1/e),\qquad
                       |u_a-u_{a'}|=O(1/e).                  \tag{2}
```
Indeed the fixed-point map of MC (9) on its box has Jacobian with
absolute column sums $O(1/e)$. Differentiating a product at label
$j\ne i$ costs $O(1/(er))$ by the two-label bound MC (10);
differentiating $u^{-b}$, $u=\sum d_i$, costs the same in
each entry by its $b$-weighted bound. The outer reciprocals have
bounded derivatives. At any given input in the box, changing one
label affects the corresponding
row by $O(1/e)$, all other rows by $O(1/(er))$: only blocks
containing the changed label matter. Use $P_B\le q_b+1/p$.
The contraction inequality proves (2) and uniqueness.

Fix one of the lists as a reference $a$ and take the common interval
```math
                       |y-u_a|\le r/(2M).                    \tag{3}
```
Every list $a'$ differing on at most two coordinates satisfies
MC (11) here with $K=M,V=0$. In the integral $I_{a'}$ of
MC (6) we may retain just the integral over (3) with $D_M$
instead of $D_\infty$, at absolute cost
```math
                  o(r^{-3}) B_{a'} r^{\theta-1}\sqrt r .     \tag{4}
```
Indeed the terms with $K<M$ and the far terms are exponentially
small in $r/M^2$ or $r$ up to polynomial factors. Translated
terms with $K=M$ cost relatively
$O(r^{2/e}r M^{-80})=o(r^{-3})$ by MC Section 7. On the empty
path the discarded part of the central interval has distance
at least $r/(3M)$ from $u_{a'}$ by (2); apply MC (23).
The retained integral is positive and comparable to
$B_{a'}r^{\theta-1}\sqrt r$ by MC (13). In particular (4) is a
relative error $o(1/(er))$ in this regime.

For $y$ in (3) put $f_y(a')=\log D_M^{a'}(y{\bf1})$ and
```math
           \kappa_y=\frac{g\ell_2(M)}{e y^2}
                   =\frac{1+o(1)}{e(r-1)} .                  \tag{5}
```
Normalize by $y$ at each label. For $i\in S$ let
$R_i(S)=Z_{S-i}/Z_S$ and $A_i(S)=1/R_i(S)-1$. Then
```math
 A_i(S)=\sum_{i\in B\subseteq S}
      c_B\ell_b(M)y^{-b}\prod_{k\in B-i} R_k(S_k),            \tag{6}
```
where $S_k$ is $S-i$ with earlier labels from $B-i$ removed
in any fixed order. Uniformly, $R_i=1+O(1/e)$ and
$0<R_i\le l_i:=d_i^{a'}(1+1/M)$ for each list with
$|u_{a'}-u_a|\le r/(4M)$, by MC (12). By (3),
$\sum l_i/y\le1+C/M$. For the coefficients $c_B$ alone restricted
to $b\ge3$, its one- and two-label bounds improve to
$O(e^{-7/6})$ and $O(e^{-7/6}/r)$ by MC (5), since there is
no additional $1/p$ term.

**Influence estimate.** Compare any two lists satisfying the last
centre condition, differing on $d$ labels, none of them $i$.
Then the change of $R_i(S)$ is $O(d/(er))$ for all $S\ni i$.
In (6) the terms meeting any changed label cost $O(d/(er))$ in
absolute value on either list by the two-label bound. For other
terms the coefficients agree. To compare products of ratios use
```math
 \prod x_j-\prod y_j
  =\int_0^1\sum_i(x_i-y_i)\prod_{j\ne i}
                              ((1-t)y_j+t x_j)\,dt .
```
Bound each interpolated factor by the same convex combination of
the two endpoint envelopes. This convex combination still has sum
at most $y(1+C/M)$, because the two sums separately do. Each
factor is at least 1 in the envelope, so the missing one can be
inserted. With induction constant $C'$ for smaller sets, MC (10)
with one extra power of $b$ bounds this cost by
$O(C'/e)d/(er)$. Taking reciprocals costs a bounded factor.
Choosing $C'$ large and then $e$ large closes the induction.

Let $n_i$ be the number of resonances incident to $i$. At
$S=[r]$, subtract the singleton and the bare pair coefficients
from $A_i$, writing
```math
       A_i=\text{constant}-\kappa_y n_i+E_i,\qquad
              |E_i|\ll e^{-7/6}+e^{-2}.
```
The constant does not depend on the type. The error bound follows
from the large-block estimate and $R_k=1+O(1/e)$ for pairs.
Under the same two-list comparison with $i$ unchanged,
```math
             |\Delta E_i|\ll \frac d r(e^{-7/6}+e^{-2}).      \tag{7}
```
Indeed the blocks of size at least three meeting a changed index
cost $O(d e^{-7/6}/r)$, and the corrected pair terms meeting
one cost $O(d/(e^2r))$. For the other blocks only products
of ratios change, at cost $O(d/(e^2r))$ by the influence
estimate and the interpolated product bound just proved.

## 4. Strict comparisons and summation

First move all outside labels from Section 1 into a dominant coset.
At each step the gain $m$ in $N$ is at least $r/4$ eventually,
since there were only $o(r)$ outside labels. The old log count
minus the new log count is
```math
                       (1+o(1))\frac{m}{e(r-1)}.              \tag{8}
```
In Section 2 use (1) and $J=1+o(1)$. In Section 3, if the moved
label is $i$, the difference of $f_y$'s equals the difference
of $\log(1+A_i)$'s because $Z_{[r]-i}$ is unchanged. The
derivative of this log is $1+O(1/e)$; the absolute bound on
$E_i$ suffices. This gives (8) for the integrands on the common
interval. A uniform pointwise log ratio lies between the same
bounds after positive integration, and (4) costs $o(1/(er))$
in the log. The prefactors in MC (6) agree.

Only balancing for odd $e$ remains. Suppose there are $k$ plus
signs and $r-k$ minus signs, with $d=2k-r-1>0$ after global
negation if needed. Change one plus to minus; the gain in $N$
is $d$. In Section 2 write $J(k)$ for the symmetric sequence
$J(k)=J(r-k)$. Its second difference is
$2\kappa+o(1/(er))$ by the mixed difference in (1), since
$N=k(r-k)$. Summing the $d$ second differences between the
two opposite first differences gives
$2(J(k)-J(k-1))=(2\kappa+o(1/(er)))d$. This proves (8) with
$m=d$.

In Section 3 take the changed position $i$. Among the other
labels pair every minus sign with a plus sign; there remain $d$
unpaired plus signs. In the new list negate **every** sign, then
swap the two labels in each of the chosen pairs. This leaves the
new $A_i$ unchanged, restores the original plus at $i$, and
changes just the $d$ unpaired signs relative to the old list.
The centre is unchanged by these symmetries by uniqueness in (2),
so both endpoint lists satisfy the centre condition on (3).
Apply (7) to these two endpoints. The old $A_i$ minus the new
one is $\kappa_y d+o(d/(er))$, since the new $n_i$ is larger
by $d$. Before the symmetry the two lists differed just at $i$,
so their original $Z_{[r]-i}$ cancel. Passing to logs and then
integrating as before gives (8) even for $d=1$.

All steps have **positive** gains whose sum is $D$, so the
uniform relative errors in (8) do not accumulate after division by
$D/(e(r-1))$. This proves (A) and rules out the putative sequence.
Strict minimality for all sufficiently large orders follows since
$D=0$ exactly on the stated equivalence class.

For $r=3$ the uniqueness threshold is exactly 4 among orders
$e\ge3$; see [the elementary classification](three.md).
For $r=4$, [the energy argument](four.md) gives uniqueness even
at $e=3$. The [field transfer](transfer.md) includes arbitrary
coefficients; [the short-list examples](lines.md) explain why the
relative equality (A) should not simply be extended to all lists.
The integer checks in [extremal_check.py](extremal_check.py) and
[extremal.json](extremal.json) are finite diagnostics, not an estimate
of $E$ in arbitrary length.
