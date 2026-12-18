# Uniform existence and the effect of resonant pairs

Use $e,r,h=er-1,a,M_e,G_j$ as in [the rotation formula](rotation.md).
The entries of $a$ need not be distinct. Counts are geometric
and labelled.

**Theorem A.** In characteristic zero or characteristic $p>er-2$
with $p\nmid e$, if $e\ge3r$, then for every type
```math
             M_e(a)>\frac{2}{25} G_{r-1}.
```
In particular if $e\mid p-1,\ h<p$, this supplies a primitive
good deformation datum for every prescribed list of $r$ nonzero
residues in $\mathbb F_p$ in this range. The points need only be
defined over the algebraic closure.

**Theorem B.** Let $r\to\infty$, and let $\rho$ be the proportion
of unordered pairs with $-a_i/a_j\in\mu_e$. For any fixed
$\varepsilon>0$, uniformly in the same characteristics and types,
if $e\ge(3+\varepsilon)r/\log r$, then
```math
 \frac{M_e(a)}{G_{r-1}}
       =(1+o(1))\exp\!\left(-\frac{er-1}{2e^2}\rho\right).
 \tag{1}
```
For types without resonant pairs the ratio tends to 1 already when
$e/(r\log r)^{3/4}\to\infty$.

## 1. Sampling disjoint blocks

Write
```math
 u_B=e\,\Pr\left(\sum_{i\in B}\xi_i a_i=0\right)
     =e^{2-|B|}z_B,\qquad
 K=\frac{h}{e^2},\quad F_t=\prod_{j=r-t+1}^r\frac{j}{j-1/e}
```
for independent uniform phases. Always $0\le u_B\le1$ by exposing
the last phase. For a pair, it is the indicator of resonance.
For ordered sizes $b_1,\ldots,b_s\ge2$, total $t\le r$,
take consecutive blocks of these lengths in a uniform permutation
of the indices. Writing $R=M_e/G_{r-1}$, the rotation formula
becomes
```math
 R=\sum_{s\ge0}\frac{(-K)^s}{s!}
       \sum_{\substack{b_1,\ldots,b_s\ge2\\t\le r}}
       F_t\,\frac{\mathbb E\prod_i u_{B_i}}{\prod_i b_i}.       \tag{2}
```
Indeed there are $r^{\underline t}/\prod b_i!$ choices of ordered
blocks, the factorials in $T_B$ leave $1/b_i$, and
$G_{r-t}/G_r=e^{-t}/\prod_{j=r-t+1}^r(j-1/e)$.
For $H_r=\sum_{j=1}^r1/j$ we have
```math
 1\le F_t\le F_r\le \exp(H_r/(e-1)).
 \tag{3}
```
If $u_B\le v_{|B|}$ then, retaining just the negative terms
against the constant and dropping the size cutoff on their total,
```math
 R\ge1-F_r\sinh\left(K\sum_{b=2}^r v_b/b\right).             \tag{4}
```

## 2. Concentration on a grid

For $b$ variables each ranging independently and uniformly over
an arbitrary set of $e$ distinct field elements, a specified sum
occurs on at most
```math
 [X^{\lfloor b(e-1)/2\rfloor}](1+X+\cdots+X^{e-1})^b
 \tag{5}
```
tuples, provided the characteristic is zero or exceeds $b(e-1)$.
Here $2\le b\le r$, so this hypothesis holds.

For a self-contained proof, the coordinate algebra of the grid is
the quotient by its $b$ monic univariate vanishing polynomials.
Filtering by total degree, the associated graded algebra is the
tensor product of $b$ copies of $k[x]/(x^e)$ by the standard
monomial basis. Multiplication by the sum minus the specified value
has kernel dimension the required count. Its graded leading map
is multiplication by the sum of variables, denoted $E$; the
graded kernel of the original map injects into $\ker E$ by
taking highest parts.

Put $D=b(e-1)$. On each factor define $Lx^i=i(e-i)x^{i-1}$
and add the operators over the factors. On degree $j$ one gets
$[L,E]=D-2j$. If $Ev=0$ there with $j<D/2$, take the
largest $k\le j$ with $L^kv\ne0$ for a putative nonzero $v$.
Commuting through $L^{k+1}$ gives
```math
 0=E L^{k+1}v=-(k+1)(D-2j+k)L^kv ,
```
impossible since both factors are positive and at most $D$.
Thus $E$ is injective below the middle and surjective at and
above it by the perfect pairing into the top degree, under which
it is self-adjoint. Summing the kernel dimensions telescopes to
the middle coefficient (5).

## 3. An explicit uniform bound

Suppose $r\ge2,\ e\ge3r$; $r=1$ is immediate. Take for $v_b$
the coefficient in (5) divided by $e^{b-1}$. Then $v_2=1$,
$v_3\le(3+e^{-2})/4<0.76$, and $v_4=(2+e^{-2})/3<0.68$,
by expanding the series. For $b\ge5$, Fourier inversion on the
integer interval gives
```math
 v_b\le\frac2\pi\int_0^{\pi e/2}
 \left|\frac{\sin x}{e\sin(x/e)}\right|^b dx
 \le\sqrt{\frac8{\pi b}}+\frac{2^{1-b}}{b-1}.
```
On $[0,\pi]$ the denominator is at least $2\sin(x/2)$ by
concavity, so the ratio is at most $\cos(x/2)\le e^{-x^2/8}$
(here the exponential denotes the usual real exponential). Beyond
$\pi$ the ratio is at most $\pi/(2x)$.
For $r\ge4$, integrate $x^{-3/2}$ on intervals centred at
the integers using convexity. Bounding the geometric tail by
$\sum_{b\ge5}2^{1-b}/20=1/160$ gives
```math
 \sum_{b=2}^r\frac{v_b}b
 \le\frac12+\frac{0.76}3+\frac{0.68}4+\frac1{160}
 +3.2\left(\frac1{\sqrt{4.5}}-\frac1{\sqrt{r+1/2}}\right)
 <2.45-\frac{3.2}{\sqrt{r+1/2}} .                          \tag{6}
```
For $r=2,3$ use (4) directly with
$F_r\le\exp(1.84/5)$ and $K\sum v_b/b\le5/18$ in those cases.

Now $K<1/3$ and, for $r\ge4$,
```math
 \frac{H_r}{e-1}\le\frac{2\sqrt r-1}{3r-1}
 \le\frac2{3\sqrt r}<\frac{3.2}{3\sqrt{r+1/2}}.
```
The first inequality uses $1/j\le1/\sqrt j$ and integration.
Since $(\log\sinh x)'=\coth x>1$ for $x>0$, (3), (4) and
(6) yield
```math
 R>1-\sinh(49/60)>0.08 .
```
For the last numerical bound use the terms through degree five
and bound the remaining series by $(49/60)^7/(7!(1-1/72))$.
This proves Theorem A.

## 4. Suppressing blocks of size at least three

We give a short Stepanov argument for the intersection estimate
used here; see [sources](sources.md) for the existing method. For
large $e$, when $r\ge 2e^{1/3}$, any two nonzero multiplicative
cosets of $\mu_e$ have $O(e^{2/3})$ ordered representations of
any specified **nonzero** element as a sum. The constants are absolute.
Rescale to $x^e=c,\ (1-x)^e=d$ for nonzero $c,d$. Put
$B=\lfloor e^{1/3}\rfloor,\ A=\lfloor e/B\rfloor,\ D=\lfloor B^2/2\rfloor$.
Consider the $AB^2$ monomials
```math
 x^i x^{ej}(1-x)^{ek},\quad 0\le i<A,\quad 0\le j,k<B.
```
They are independent. In a dependence take the least $j$, divide
by $x^{ej}$ and reduce modulo $x^e$. Its surviving sum is a
linear combination of the $AB\le e$ distinct powers
$(1-x)^{ek+i}$, by an invertible triangular change within each
$k$. The exponents are smaller than the characteristic when
positive, since $eB\le er/2$. The first $AB$ Taylor coefficients
are an invertible binomial Vandermonde matrix, a contradiction.

Apply $(x(1-x)\partial_x)^l$, $0\le l<D$, and substitute
the two power values. Each resulting polynomial has degree at most
$A-1+l$ because after factoring out $x^{ej}(1-x)^{ek}$ each
step increases degree at most one. Requiring all to vanish identically
costs at most $AD+D(D-1)/2<AB^2$ linear conditions, since
$A\ge B^2$. A nonzero combination therefore vanishes to order
at least $D$ at every intersection, as $x(1-x)\ne0$ there
and the characteristic is zero or greater than $D$. Comparing
with degree $A-1+2e(B-1)$ proves the bound.

For $b\ge3$, expose the first $b-2$ phases. Their sum is zero
with probability at most $1/e$; in that event the remaining pair
has probability at most $1/e$ to cancel. Otherwise the intersection
bound applies. Thus we may take $v_b=O(e^{-1/3})$ uniformly
for $b\ge3$ in this range. If $r<2e^{1/3}$, use $v_b=1$
instead. In either case, putting
$\delta=K\sum_{b=3}^r v_b/b$, we have
```math
 \delta=O\!\left(
 \begin{cases}
 r\log r/e^{4/3} & r\ge2e^{1/3},\\
 r\log r/e       & r<2e^{1/3}.
 \end{cases}\right) .                                      \tag{7}
```

## 5. The pair contribution

Put $\lambda=K/2$. In (2) the absolute sum of terms containing
at least one block of size three or more is at most
$F_r\exp(\lambda)(\exp(\delta)-1)$, by allowing every total size.
For $s$ pairs, sampling independent uniform unordered pairs gives
expected product $\rho^s$; conditional on disjointness the expectation
is the one in (2). The difference is bounded by the probability of
some intersection, at most $4\binom{s}{2}/r$. For $2s>r$ the
missing term is also covered by this bound. Removing $F_{2s}$
costs at most $F_r-1$ per admissible expectation. Comparing the
series with $\exp(-\lambda\rho)$ gives
```math
 \left|R-\exp(-\lambda\rho)\right|
 \le\exp(\lambda)\left(F_r\exp(\delta)-1+2\lambda^2/r\right).
 \tag{8}
```
For $e\ge(3+\varepsilon)r/\log r$, (3) gives
$F_r-1=O(\log^2 r/r)$ and (7) gives
$\delta=O(r^{-1/3}\log^{7/3} r)$. The second case of (7)
actually gives $O(\log r/r^2)$. The relative error is bounded
by the parenthesis in (8) times
$\exp(2\lambda)\le r^{1/(3+\varepsilon)}$, which tends to
zero after multiplication. If $\rho=0$, omit pairs altogether:
$|R-1|\le F_r(\exp(\delta)-1)$. This proves Theorem B.
