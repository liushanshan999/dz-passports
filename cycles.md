# Positive cycle sums with a negative pair weight

Assume the hypotheses of [the rotation count](rotation.md), with
$e\ge4$ and $2\le r\le\lfloor3e/2\rfloor-2$, or with
```math
 e\ge4096,\qquad 2\le r\le 2e-3-8e/\lfloor e^{1/3}\rfloor .
```
The field may
have characteristic zero; in positive characteristic $p>er-2$
is enough. No splitting or scalar-coefficient hypothesis is imposed.

**Finite-range theorem.** Every list has $M_e(a)>0$. Moreover,
if the numbers $z_B$ of balanced phase choices increase weakly
on every subset and strictly on at least one subset, then $M_e$
strictly decreases. The comparison is between lists of the same
length and order, and can even be made across fields satisfying
the hypotheses. In particular equality in a nonvanishing linear
projection as in [transfer.md](transfer.md) holds exactly when it
creates no new phased relation. The theorem is conditional only on
the exact count, not the asymptotic arguments.

## 1. A comparison lemma

For a finite set $S$, write
```math
 C_S(w)=\sum_{\sigma\in\mathfrak S(S)}
                    \prod_{B\text{ cycle of }\sigma} w_B .
```
The empty value is one. Suppose $0<\alpha\le1,\ 0\le d<\alpha^2/2$
and
```math
 w_1=\alpha,\qquad w_2\ge-d,\qquad
 w_3\ge\alpha d/2,\qquad w_b\ge\alpha d/4\quad(b\ge4),       \tag{1}
```
where a bound with subscript $b$ applies to *each* set of that
size, possibly with different weights. Then $C_S(w)>0$ on every
subset and it is strictly increasing in every nonempty block weight.

First take the size-dependent lower endpoints in (1), denoted by
$v_b$, and write $C_S(v)=n!f_n,\ n=|S|$. Following the cycle
of one distinguished label gives
```math
 f_0=1,\qquad n f_n=\sum_{b=1}^n v_b f_{n-b}.
```
Thus $f_1=\alpha,\ f_2=(\alpha^2-d)/2,$
$f_3=\alpha(\alpha^2-2d)/6$ are positive. Write
$S_j=\sum_{i=0}^j f_i$. Inductively, in addition to positivity,
```math
              f_j\le(\alpha/4)S_{j-1}\qquad (j\ge2).          \tag{2}
```
For $j=2,3$ this follows from the displayed values and
$\alpha\le1$. For $n\ge4$, rearrange the recurrence as
```math
 n f_n=\alpha f_{n-1}
        +d\left(\tfrac{\alpha}4 S_{n-3}-f_{n-2}\right)
        +\tfrac{\alpha d}4 f_{n-3}>0.                         \tag{3}
```
For the upper bound all $v_b\le\alpha$, so
$n f_n\le\alpha S_{n-1}$. This proves the induction.

Now expand $w_B=v_{|B|}+(w_B-v_{|B|})$ on each cycle. Fixing
the disjoint cycles which take the second summand leaves exactly
the positive lower-endpoint sum on their complement; all increments
are nonnegative. This proves positivity. Strict monotonicity follows
from the exact derivative
```math
           \partial_{w_B} C_S(w)=(|B|-1)!\,C_{S\setminus B}(w)>0
                     \qquad(\varnothing\ne B\subseteq S).   \tag{4}
```
In particular the lower-endpoint expression must be evaluated on
all subsets with **the original weights**, not with a conductor
recomputed from the subset size.

**Variable triple endpoint.** The argument works also for
$d<\alpha^2,\ v_3=t$ provided
```math
 \alpha d/4\le t\le\alpha d,\qquad
                  \alpha^3-3\alpha d+2t>0.                 \tag{5}
```
Indeed $6f_3=\alpha^3-3\alpha d+2t\le\alpha^3$, and the last
term in (3) is now $(t-\alpha d/4)f_{n-3}\ge0$.
[Cycles.lean](Cycles.lean) verifies the sequence induction for (5)
over the rationals, including the two starting inequalities for
$t=\alpha d/2$ and $t=\alpha d$.

## 2. A two-summand bound

For two phase cosets the number of representations of a prescribed
nonzero sum is at most $\lceil e/2\rceil$. This is the
[Betsumiya--Hirasaka--Komatsu--Munemasa bound](sources.md), Theorem
1.1(i), in the finite-field case. Here is the same rank argument
over the current coefficient field. Scale to $X^e=c,\ (1-X)^e=c'$
with $cc'\ne0$. Multiplication by $(1-X)^e-c'$ in the quotient
by $X^e-c$ has nullity equal to the intersection size since
the first polynomial has simple roots. Put $m=\lfloor e/2\rfloor$.
On rows $m,\ldots,2m-1$ and columns $0,\ldots,m-1$ of the
power basis matrix, neither the constant nor a wrapped term occurs.
Up to row and column signs the entries are $\binom e{x-j}$
at the indicated row $x$ and column $j$.

Multiply row $x$ by $x!(e-x+m-1)!/e!$. The columns now evaluate
the polynomials
```math
        X^{\underline j}\prod_{\ell=j+1}^{m-1}(e-X+\ell).
```
These form a basis in degrees below $m$: evaluation at
$0,\ldots,m-1$ is triangular with diagonal
$j!\prod_{\ell=1}^{m-1-j}(e+\ell)\ne0$.
All needed integers are invertible since $p>e+m-1$ in positive
characteristic. Evaluation at $m,\ldots,2m-1$ is therefore also
invertible. The rank is at least $m$, as required.

## 3. Application to the geometric count

Use the [cycle identity](fourier.md), which is a rewriting of
[rotation.md, (2)](rotation.md) valid over all these fields. Put
```math
 \alpha=1-1/e,\quad K=(er-1)/e^2,\quad u_B=e\Pr\Big(\sum_{i\in B}
 a_i\xi_i=0\Big),\quad w_B=\alpha-Ku_B,\quad
 C_{[r]}(w)=(\alpha)_r M_e/G_{r-1}.
```
For $r<e$ every weight is strictly positive since $u_B\le1$
and $K<\alpha$. Otherwise $d=K-\alpha\ge0$ and
```math
         d\le\tfrac12-1/e-1/e^2<\alpha^2/2 .
```
Singleton and pair weights satisfy (1). With
$v=\lceil e/2\rceil/e$, Section 2 gives $u_3\le v$
and $u_b\le v+(1-v)/e$ for $b\ge4$: expose all but two phases.
Their sum is always nonzero for a triple, and is zero with
probability at most $1/e$ otherwise. The latter event uses
the trivial last-pair bound.

Since $v\le1-\alpha/2$, we get
```math
 w_3-\alpha d/2\ge \alpha^2/2-d>0 .
```
For even $e$, $v+(1-v)/e=1-\alpha/2$, so the same inequality
holds for all longer blocks. For odd $e$, the latter bound on
$u_b$ is $1-\alpha^2/2$, whence
```math
 w_b-\alpha d/4\ge\alpha^3/2-d(1-\alpha^2/2+\alpha/4).
```
This is positive for $e\ge7$, since $\alpha\ge6/7$ gives
$\alpha^2/2+3\alpha/4>1$. At $e=5$ the only remaining
length is 5, with $\alpha=4/5,\ d=4/25$; the right side is
$72/625>0$. This verifies (1), proving the theorem by (4)
since $u_B=e^{2-|B|}z_B$.

In particular when $e\mid p-1,\ er<p$ and the residues are in
$\mathbb F_p^\times$, this is a sufficient range for the
prescribed-type question of Bouw, Wewers and Zapponi. It does not
give a field of definition for the poles. For $e=3$, the separate
[length-three](three.md) and [length-four](four.md) classifications
are stronger than the length range in this theorem.

## 4. Approaching twice the order

Suppose $e\ge4096$ and $r\ge e$; put $B=\lfloor e^{1/3}\rfloor$,
$\tau=4/B\le1/4$. In the [auxiliary polynomial argument](positivity.md),
Section 4, use $A=\lfloor e/B\rfloor,\ D_0=\lfloor B^2/2\rfloor$.
Here $eB<p$ in positive characteristic. The nonzero two-summand
multiplicity divided by $e$ is bounded by
```math
     \frac{A-1+2e(B-1)}{eD_0}
          \le\frac{1/B+2B-2}{D_0}\le\tau.
```
Therefore $u_3\le\tau,\ u_b\le \tau+1/e$ for $b\ge4$.
The second length bound in the statement implies
$0\le d\le\alpha^2-2\tau-2/e^2,\ K=\alpha+d<2\alpha$.
Thus all weights of size at least three exceed $\alpha d/4$:
indeed $\alpha-2\alpha(\tau+1/e)\ge\alpha/4$.
Use $t=\min(\alpha d,\alpha-K\tau)$ in (5). For the first
endpoint the required expression is $\alpha(\alpha^2-d)>0$.
For the second it is
```math
 2\alpha(1-\alpha^2)+3\alpha(\alpha^2-d)-2K\tau>0
```
since $3\alpha(\alpha^2-d)\ge6\alpha\tau$. This proves the
extension.

**Limit of this method.** At $r=2e-2$ the sum on a two-element
subset with a resonant pair is $\alpha^2+\alpha-K=-1/e+2/e^2<0$.
So (4) for a complementary block of size $r-2$ has negative
sign there. This obstructs monotonicity for *independent weight
coordinates*, not necessarily for realizable phased patterns:
changing one relation in isolation may be impossible. It does not
give a counterexample to geometric positivity.
