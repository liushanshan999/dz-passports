# Short lists and the prime-line correction

Take the field and coefficients of [transfer.md](transfer.md).
For positive characteristic write
```math
 m=|H\cap\mathbb F_p^\times|=\gcd(e,p-1),\quad
 L=e/m,\quad J=(p-1)/m,\quad \lambda=e/p.
```
Put two labels in the same class if their ratio belongs to
$H\mathbb F_p^\times$. Write $\omega_b$ for the fraction of
$b$-element subsets contained in one class. In characteristic
zero set $\lambda=0,\ L=1$ and omit the terms involving $\omega_b$.

**Short-list theorem.** For fixed $r\ge2$, uniformly in the field
and coefficients as $e\to\infty$,
```math
 \boxed{\displaystyle
 e\log\frac{M_e(a)}{M_e(a^*)}
  =\frac{D}{r-1}+
     r\lambda\sum_{b=3}^r\frac{1-\omega_b}{b L^{b-1}}
       +O_r(e^{-1/6}).}                                      \tag{1}
```
Here $a^*$ is the one-coset or balanced opposite-coset list of
[extremal.md](extremal.md) and $D=N(a^*)-N(a)$.
The correction is always nonnegative. In particular the minimizer
is unique for every fixed length and all sufficiently large orders,
even when $e\nmid p-1$ and the list is not scalar.

## 1. A uniform estimate for a single block

For a list of length $b\ge3$, let $P_B$ denote the probability
that the sum of independent uniform elements of its cosets vanishes.
Whenever $p>e$ in positive characteristic, we claim
```math
 eP_B = \lambda L^{1-b}{\bf1}_{\text{one class}}
                  + O(e^{-1/6}),                             \tag{2}
```
uniformly even in $b$. The first term vanishes in characteristic zero.
Set $B_0=\lfloor e^{1/6}\rfloor$.

**Few prime-field cosets: $J<B_0$.** Each $a_iH$ occupies
exactly $L$ lines over $\mathbb F_p$ through zero, on each of
which it is a scalar multiple of $H\cap\mathbb F_p^\times$.
The sets of lines are equal or disjoint according to the stated
equivalence. Choose a line independently at each label, then a point
of the indicated coset on it. If two lines are distinct, fixing all
other summands leaves at most one solution for the two independent
coordinates. The conditional probability is at most $1/m^2$.

All chosen lines agree with probability $L^{1-b}$ for a one-class
list and zero otherwise. On such a line the conditional probability
is $1/p+O(\sqrt p/m^2)$. Indeed identify the line with the prime
field. The normalized Fourier transform of a size-$m$ coset has
second moment $1/m$ and maximum away from zero at most
$\sqrt p/m$ by invariance. Use Cauchy-Schwarz on two factors,
the maximum on a third, and bound the rest by one. The error after
multiplying by $e$ is $O(J^2/\sqrt e)=O(e^{-1/6})$.

**Many prime-field cosets: $J\ge B_0$, or characteristic zero.**
We show that the number of intersections of
```math
                   X^e=c,\qquad (1-X)^e=d                    \tag{3}
```
is $O(e/B_0)$ for all nonzero $c,d$. Put
$A_0=\lfloor e/B_0^2\rfloor,\ D_0=\lfloor B_0^2/2\rfloor$.
In the Stepanov argument of [positivity.md, Section 4](positivity.md)
use $A_0,B_0,D_0$ instead of $A,B,D$.
There $A_0\ge B_0^2,\ A_0B_0\le e$, so there are enough
coefficients and the derivative orders are invertible. Independence
only requires that
```math
     ek+i,\quad 0\le k<B_0,\quad 0\le i<A_0
```
be distinct in the ground field: the first $A_0 B_0$ Taylor
coefficients form the binomial Vandermonde matrix even when the
integer exponents exceed $p$. If distinct, the degree divided by
$D_0$ gives the asserted bound. This includes characteristic zero.

Otherwise there are integers $1\le j<B_0,\ 1\le l\le B_0$
and $0<|\delta|<A_0$ such that $je=lp+\delta$. Here $p>e$
and $j<p$ ensure the bounds and $\delta\ne0$. At a solution
of (3), $Y=X^p$ satisfies
```math
             X^\delta Y^l=c^j,\qquad
             (1-X)^\delta(1-Y)^l=d^j .                        \tag{4}
```
Clear negative exponents. The resultant in $Y$ has degree at most
$2l|\delta|\le2B_0 A_0$ in $X$ by the Sylvester determinant.
It is nonzero. Indeed a common root over the algebraic closure of
$k(X)$ would have valuation $-\delta/l$ at any extension of
the $X=0$ valuation normalized by $v(X)=1$.
If $\delta>0$, the second equation cannot hold at a pole of $Y$.
If $\delta=-s<0$, then $Y$ has positive valuation, forcing
$d^j=1$ and $(1-Y)^l=(1-X)^s$. Subtract 1 and compare
valuations: since $s,l<p$, this gives $s/l=1$.
But then $je=l(p-1)$, so $J\mid j$, contradicting $j<B_0$.
This proves the intersection bound also when the exponents collide.

Expose all but two phases of the block. The partial sum is zero with
probability at most $1/e$, and then the last pair cancels with
probability at most $1/e$. At any nonzero value use (3) after
scaling. Thus $eP_B=O(1/B_0)$. Also
$\lambda L^{1-b}\le 1/(JL^{b-2})\le1/B_0$, proving (2).

## 2. Comparison and sharpness

For fixed $r$, equation (2) of [positivity.md](positivity.md)
has $F_t=1+O_r(1/e)$, $K=r/e+O(e^{-2})$.
The total contribution of two or more blocks is $O_r(e^{-2})$
since $eP_B\le1$. The one-block terms give
```math
 \log R=-\frac re\left(\frac{\rho}2+
          \lambda\sum_{b=3}^r\frac{\omega_b}{bL^{b-1}}\right)
          +O_r(e^{-7/6}).
```
In the reference list all labels belong to one class. Subtract its
formula and use $r(\rho_*-\rho)/2=D/(r-1)$ to obtain (1).

Two examples show why simply dropping the correction changes the
relative gap even in length three.

* Take $p\equiv1\bmod8,\ e=(p-1)/4$ and three coefficients
  linearly independent over $\mathbb F_p$. Then $L=1,\ D=3$,
  $\omega_3=0$, so $e\log(M/M_*)\to 7/4$, not $3/2$.
* Take $p\equiv1\bmod7,\ e=2(p-1)/7$. Then $e$ is even,
  $L=2$ and $K=\mathbb F_{p^2}$, since $e\mid p^2-1$
  but $e\nmid p-1$. There are $(p+1)/2$ classes in $K^\times$.
  Take three different classes. This list is scalar over $K$, but
  $e\log(M/M_*)\to3/2+1/14=11/7$, again not $3/2$.

Both sequences of primes are unbounded by the cyclotomic argument in
[transfer.md, Section 3](transfer.md). These examples concern the
size of a positive gap, not failure of uniqueness.
