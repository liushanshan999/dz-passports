# Prescribed cyclic types down to nearly logarithmic orders

Keep the definitions of [rotation.md](rotation.md) and
[fourier.md](fourier.md). Write $L=\log p$, using natural logs.

**Theorem.** Suppose that $p\to\infty$ runs through primes,
$e\mid p-1$, and
```math
                \frac{e}{L(\log L)^5}\longrightarrow\infty . \tag{1}
```
Then for all sufficiently large members of this sequence, every
$2\le r\le(p-1)/e$ and every $a\in(\mathbb F_p^\times)^r$
admit a primitive good deformation datum of the prescribed type
over $\overline{\mathbb F}_p$. If also $r\to\infty$, the
labelled count satisfies, uniformly in the type,
```math
 \frac{e}{r}\log\left(\frac{M_e(a)}{\prod_{j=1}^{r-1}(ej-1)}\right)
   =-\frac{\rho}{2}+o(1),\qquad
 \rho=\frac{\#\{i<j:-a_i/a_j\in\mu_e\}}{\binom r2}.           \tag{2}
```
In particular the existence statement holds for each fixed
$\varepsilon>0$ with $e\ge(\log p)^{1+\varepsilon}$.
There is no assertion here about arbitrary fixed $e$. At $r=1$
the equations are empty and the count is 1, outside BWZ Definition 3.1.
The [moving cutoff](moving-cutoff.md) removes (1), and the
[additive-ball argument](growth.md) gives an alternative to the
external exponential-sum input.

The point of the argument is that even if a normalized exponential
sum is near 1, very few frequencies can be that large. We use the
maximum **and** a high moment. In the gamma integral it is important
to sum the short blocks with their signs before taking absolute
values on the lower tail.

## 1. Bounded $r/e$

If $r$ stays bounded, (4) of [positivity.md](positivity.md)
with $v_b=1$ gives positivity. Suppose next that $r\to\infty$
and $r/e$ is bounded. In (8) of that note
$\lambda=O(1)$, $F_r-1=O(\log r/e)=o(r/e)$,
and $\lambda^2/r=o(r/e)$. Also
$\delta=o(r/e)$ whenever $r\ge2e^{1/3}$, by (7).
For smaller $r$, the same Stepanov argument there still applies
if $p>e^{4/3}$: only the distinct exponents below $p$ and
the derivative orders below $p$ are needed, not the bound on
$r$ itself. If $p\le e^{4/3}$, orthogonality and invariance
under $H=\mu_e$ imply $\beta\le\sqrt p/e\le e^{-1/3}$.
Then $u_B=eP_B\le e/p+\beta^{b-2}\le1/r+e^{-1/3}$
for $b\ge3$, again giving $\delta=o(r/e)$. Thus
$R=\exp(-\lambda\rho)+o(r/e)$, proving (2) here.

It remains to handle $r/e\to\infty$. These reductions suffice:
any putative failure admits a subsequence in one of the regimes.
In what follows $p>e^2$ eventually. All error estimates are
uniform in $a$. We write $\exp$ for the real exponential.

## 2. A weak gap and a high moment

Set $\eta=1/(4L(\log L)^5)$. Then
```math
            \beta\le 1-\eta,\qquad e\eta\longrightarrow\infty .
 \tag{3}
```
For the first inequality use Cochrane, Pinner and Rosenhouse,
Theorem 1.1 in the [author version](sources.md), on the monomial
$tX^{(p-1)/e}$. Their term count is 1 and their totient sum is
$\varphi(e)$. The complete sum is $1+(p-1)\phi(t)$, of
modulus at most
```math
 p\left(1-\frac{1}{L(\log L)^5 p^{2/\varphi(e)}}\right).
```
Here $p^{2/\varphi(e)}=1+o(1)$. Indeed if there are $k$
distinct prime factors of $e$, then
$e/\varphi(e)\le\prod_{j=1}^k (j+1)/j=k+1\le1+\log_2 e$,
so (1) implies $L/\varphi(e)\to0$. The additive 1 and the
change of denominator cost $O(1/p)$. This proves (3).

For each fixed $k$, we also have
```math
 p^{-1}\sum_{t\in\mathbb F_p}|\phi(t)|^{2k}
                     \ll_k (\log L/L)^k.                    \tag{4}
```
Here is an elementary proof, related to the additive dimension
argument of Shkredov. Take a maximal subset $\Lambda\subset H$
with no nontrivial relation with integer coefficients in $[-k,k]$.
Write $m=|\Lambda|$. Every $x\in H$ has some multiplier
$1\le j\le k$ with $jx$ in the $[-k,k]$-span of $\Lambda$.
If $m<L/(6\log L)$, partition the unit $m$-cube into
$\lceil L^4\rceil^m<p$ equal boxes. Applying pigeonhole to
the vectors of fractional parts $t\Lambda/p$ gives $t\ne0$
with $\|t\ell/p\|\le L^{-4}$ for every $\ell\in\Lambda$
(distance to the nearest integer). Thus
$\|k!tx/p\|\le k!km L^{-4}$ for all $x\in H$.
This implies $\Re\phi(k!t)\ge1-O_k(L^{-6})$, contradicting
(3). Hence $m\gg L/\log L$. The normalized character sum on
$H$ is the average of the normalized sums on $u\Lambda$ as
$u$ runs over $H$. Convexity bounds its $2k$-th moment by
the moment for $\Lambda$. Orthogonality counts equal sums of
two $k$-tuples, which must agree as multisets. This gives at
most $k!m^{-k}$, proving (4).

For a size $b$ let $q_b=\max_{|B|=b}|P_B-1/p|$, taking
zero for unavailable sizes. We use the following bounds:
```math
 q_1=1/p,\quad q_2\le1/e,\quad
 q_b=O(e^{-4/3})\ (b\ge3),\qquad
 Q:=\sum_{b\ge40}q_b\exp(\eta b/2)=o(\min(1/e,\eta^2)).
 \tag{5}
```
The third follows by the two-coset estimate in
[positivity.md, Section 4](positivity.md) and $p>e^2$.
For $b\ge40$, apply Holder to 40 Fourier factors, bounding
the rest by (3). This gives
$q_b\ll(\log L/L)^{20}\exp(-\eta(b-40))$.
It proves (5) for $e\le L^{10}$ by summing a geometric series.
For $e>L^{10}$, instead apply Holder to four factors. The fourth
moment is the probability that two independent sums of two elements
of $H$ agree. At zero the contribution is at most $e^{-2}$;
at nonzero values use the two-coset bound $O(e^{-4/3})$ on
the maximum point mass. Thus $Q\ll e^{-4/3}/\eta$, proving
(5) also in this case.

## 3. Short blocks and comparison

Use the exact gamma representation in [fourier.md, (4)](fourier.md)
with the same $Y,\theta,g,c_B,Z_S$. Call sizes below 40 short
and all others long. Write $Z^0_S(y)$ for the sum with only
short blocks, $W=Z^0_{[r]}(r)$, and $y_*=(1-\eta/8)r$.
We need four estimates:
```math
 \begin{array}{ll}
 Z^0_S(y)>0,\quad
 \displaystyle\left|\log\frac{Z^0_S(y)}{W}\right|
     \le C(r-|S|+|y-r|)/e, & y\ge r/4,\\[2mm]
 Z_{[r]}(y)>0,\quad
 \displaystyle\left|\log\frac{Z_{[r]}(y)}{Z^0_{[r]}(y)}\right|
     \le CrQ, & y\ge y_*,\\[2mm]
 \log W=-\dfrac{h\rho}{2e^2}+o(r/e).&
 \end{array}                                                \tag{6}
```
All constants are absolute, possibly large. To check these, consider
the deletion recursion in Section 2 of the Fourier note with
deletion error $d=C_0/e$. The sum bounding the correction for
one deleted index is
```math
                 \sum_b q_b(r/y)^b (1-d)^{1-b}.             \tag{7}
```
For the short polynomial on $y\ge r/4$, the finite sum is
$O(1/e)$, using $d\le1/2$. Choose $C_0$ larger than twice
this absolute constant. For $y\ge y_*$, even allowing all long
activities multiplied by a common $u\in[0,1]$, their contribution
is at most $Q=o(1/e)$: by $e\eta\to\infty$,
$(1-\eta/8)^{-1}(1-d)^{-1}\le\exp(\eta/2)$.
This proves the two deletion bounds by induction and positivity.
For the short polynomial,
```math
 |\partial_y\log Z^0_S(y)|
 \le y^{-1}\sum_{B\subseteq S,\ 1\le b<40}
             b|c_B|y^{-b}(1-d)^{-b}
 \ll r/(ey).
```
Here and for the derivative in $u$, differentiating a block
leaves the polynomial of the complement. Deleting indices and
integrating in $y$ gives the first line of (6). The logarithmic
derivative in $u$ has modulus at most $rQ$ by the same
calculation. Integrating gives the second line.

Finally telescope the short deletion log at $y=r$. As all
sizes here are bounded, expanding the log and replacing the
smaller-set ratios by 1 has total cost $O(r/e^2)$, as in
Section 4 of the Fourier note. The singleton and uniform pair
terms are $O(r/p)$; the sizes $3,\ldots,39$ cost $O(r/e^{4/3})$.
The resonant pairs give $-g\binom r2\rho/(er^2)$, proving the
last line. In particular $W\ge\exp(-Cr/e)$.

## 4. Keep the signs of the short blocks

Expand the long blocks first. A disjoint family covering $t$
indices contributes its signed coefficient
```math
                  w=\mathbb E(Y^{-t})\prod_{B\ {\rm long}}c_B
```
times the expectation of $Z^0_S(Y_t)$, with $S$ the remaining
indices and $Y_t$ gamma of shape $r+\theta-t$ and rate 1.
The same formula works with any restriction on the integration
variable. For $0\le z\le\eta/2$,
```math
 \sum |w|\exp(zt)\le F\exp(rQ),\qquad
 \sum_{t>0}|w|\exp(zt)\le F(\exp(rQ)-1),\qquad
 F=\exp(O(H_r/e))=1+o(1).                                  \tag{8}
```
This is the ordered-block count of Section 3 of the Fourier note,
bounding $r^{\underline t}\mathbb E Y^{-t}$ by
$\exp(3H_r/e)$. The last equality follows from
$\log r\le L$ and (1). If we also expand the short blocks and
sum absolutely, inserting an extra factor $2^j$ for $j$
indices covered by short blocks, the bound becomes
$F\exp(rQ+O(r/e))$ by the finite short sum in (5).

Three initial discards, applicable to any part of the integral,
have combined absolute cost $o(W)$, in fact exponentially small
relative to $W$:

* $t>r/3$ costs at most $F\exp(rQ+O(r/e)-\eta r/6)$
  by the preceding estimate with $z=\eta/2$.
* With $t\le r/3$, on $y<r/4$ only, expand the short blocks
  absolutely. Terms with $j>r/6$ cost at most
  $F\exp(rQ+O(r/e))\,2^{-r/6}$.
* For $j\le r/6,\ t\le r/3$ on that same tail the remaining
  gamma shape is at least $r/2$. Use the additional factor
  $\exp(r/4)2^{-r/2}$.

These estimates use $r/e\to\infty,\ e\eta\to\infty$. For the
remaining terms on $y\ge r/4$ we **do not** expand short blocks
absolutely. By (6) their modulus relative to $W$ is at most
$\exp(C(t+|y-r|)/e)$. For $0\le v\le1/4$ the gamma transform
gives
```math
 \mathbb E\exp(v|Y_t-r|)
          \le 2\exp(v(t+1)+2rv^2+2v^2).                    \tag{9}
```
Use the two signs and expand $-\log(1\mp v)$.
Combining (8) and (9) at $v=C/e$ gives an upper bound for the
whole absolute expectation **after** the short summation of
```math
                  W\exp(O(1)+O(r/e^2)+rQ)
                    = W\exp(o(r/e)).                        \tag{10}
```

## 5. A positive main term in both regimes

Pass to subsequences on which $r\eta^2$ is bounded or tends
to infinity.

**Bounded.** Here $rQ=o(1)$ and $r/e^2=o(1)$.
The second estimate of (8), used in (10), shows that all nonempty
long families together contribute $o(W)$. The empty family gives
at least a constant times $W$ on $|Y-r|\le4\sqrt r$, by (6)
and Chebyshev's inequality (mean and variance $r+\theta$).
It is positive elsewhere on $Y\ge r/4$, and the lower tail was
already controlled. This proves a positive lower bound of order $W$.

**Diverging.** On $y\ge y_*$ the entire polynomial is positive.
The same central interval is contained in this range eventually,
giving a lower bound
```math
                   c W\exp(-C\sqrt r/e-CrQ) .                \tag{11}
```
On $r/4\le y<y_*$, group by long families as in Section 4.
The short polynomial divided by $W$ is at most
$\exp(C(t+r-y)/e)$. Insert the majorant
$\exp(u(r-y-\eta r/8))$ for the indicator, $u=\eta/64$.
Write $v=u+C/e\le\eta/32$ eventually. The gamma transform
for the negative sign gives
```math
 \mathbb E\exp(v(r-Y_t))\le\exp(vt+rv^2/2).
```
Now $v+C/e\le\eta/2$ and
$-u\eta r/8+rv^2/2\le-3r\eta^2/2048$.
By (8) the absolute contribution of this interval is at most
```math
                W F\exp(-3r\eta^2/2048+rQ).
```
This is little-oh of (11), since $Q=o(\eta^2)$ and
$\sqrt r/e=o(r\eta^2)$. The earlier discards are also little-oh
of (11), by their displayed exponential bounds. Thus (11) with a
smaller constant is a lower bound for the full expectation.

In either case its log is $\log W+o(r/e)$ by (10). The prefactor
in (4) of the Fourier note has log $O(H_r/e)=o(r/e)$.
Substitution of (6) proves (2) and existence.

**Limit of the argument.** The comparison of long blocks with the
short polynomial uses $e(1-\beta)\to\infty$. A gap of order only
$1/e$ is not covered by this proof. In particular (1) should
not be replaced by $e\to\infty$ without a new argument.
