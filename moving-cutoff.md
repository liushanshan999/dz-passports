# A moving cutoff for cyclic residue counts

**Theorem (proof draft).** Let $p$ be prime, $e\mid p-1$,
$1\le r\le(p-1)/e$, and $a_i\in\mathbb F_p^\times$. Use the
labelled geometric count $M_e(a)$ of [the rotation formula](rotation.md).
There is an absolute $e_0$ such that $M_e(a)>0$ for every such
input with $e\ge e_0$. As $e,r\to\infty$, with no relative
growth restriction,
```math
 \frac er\log R=-\frac{\rho}{2}+o(1),\qquad
 R=\frac{M_e(a)}{\prod_{j<r,\ j\ge1}(ej-1)},\qquad
 \rho=\frac{\#\{i<j:-a_i/a_j\in\mu_e\}}{\binom r2}.          \tag{1}
```
The errors are uniform in the prime and list.
For $r\ge2$ the existence result
concerns the specified type in Bouw, Wewers and Zapponi, Problem 3.2,
in the small-conductor range. It is not an assertion about rationality
of the pole positions, or about any particular small fixed $e$.

This note gives the analytic argument assuming the geometric count
in [rotation.md](rotation.md). Throughout the analytic proof assume
```math
            e\to\infty,\qquad r\to\infty,\qquad L=\log p.   \tag{2}
```
Only the last step of the log asymptotic will separate bounded
and diverging $r/e$. A [relative estimate](saddle.md) uses the
same estimates before that separation.

The same conclusions over arbitrary coefficient fields, with a
separate statement about the range of the relative formula and
stability, are in [transfer.md](transfer.md).

The main issue is that an individual nonzero frequency may be much
closer to modulus one than $1-1/e$. We expand translations in order
of decreasing size, **stopping at a cutoff chosen at the translated
point**. At that point the cost of a complex phase is controlled by
the same zero sums that defined the activities. This allows the loss
to be charged to a polynomially small *average* over frequencies.

## 1. Two frequency estimates

Put $H=\mu_e$, $\phi(t)=e^{-1}\sum_{\xi\in H}\exp(2\pi i t\xi/p)$.
The three estimates used below are a gap $1-|\phi(t)|\ge\eta=p^{-o(1)}$
for $t\ne0$, the moment bound (4), and the deviation bound (5).
All three follow directly from [the additive-ball proof](growth.md),
equations (1) and (3) and the final split-field observation. This route
does not require an external exponential-sum estimate. The following
alternative derivation is retained for comparison; Sections 2-8 do
not need its particular choice of $\eta$.

### Alternative prime-field derivation

Put $f=\varphi(e)$. We first consider $L\ge e^{1/10}$.
For $t\ne0$,
```math
 1-|\phi(t)|\ \ge\ \eta:=8f e^{-2}p^{-2/f}=p^{-o(1)}.       \tag{3}
```
Here $e^{-2}$ denotes $1/e^2$. To see this, take a generator
$v$ of $H$, choose a real $\tau$ with $2\pi\tau$ an argument
of $\phi(t)$ (arbitrary at zero), and representatives $n_j$ of
$tv^j$ with $d_j=n_j/p-\tau\in[-1/2,1/2]$, $0\le j<e$.
Let $F(X)=\sum n_j X^j$. At the primitive $e$-th roots in
$\mathbb F_p$ all its values vanish except at $v^{-1}$, where
the value is $et\ne0$. Multiplication by $F$ in the integral
power basis modulo $\Phi_e$ therefore has rank one modulo $p$
and nonzero determinant over $\mathbb Q$ by cyclotomic
irreducibility. Its absolute determinant is at least $p^{f-1}$
by integer row reduction. Apply AM-GM to the squared moduli of its
$f$ complex eigenvalues. For each primitive root $\zeta$,
$F(\zeta)=p\sum d_j\zeta^j$, so Parseval over all $e$ roots gives
```math
              ep^2\sum d_j^2\ \ge\ f p^{2-2/f}.
```
Use $1-\cos(2\pi d)\ge8d^2$ on this interval. Finally
$e/f\le 1+\log_2 e$ by ordering the distinct prime factors, and
$\log e=o(L)$; this proves the last equality in (3).

For every **fixed** $D>0$, eventually as $e\to\infty$, uniformly
for $b\ge1$ and all primes in this range,
```math
     A_b:=p^{-1}\sum_{t\ne0}|\phi(t)|^b\ll_D b^{-D}.         \tag{4}
```
Here and below a subscript on a bound can affect the threshold on $e$.
We give details since a moment estimate at a single fixed order
would not suffice for unbounded $p$.

* For $b\le e^8$ and $b\ge 2k$, use a fixed integer $k>160D$.
  A maximal $k$-dissociated subset of $H$ has size
  $m\ge e^{1/20}$ eventually. Indeed suppose otherwise. Partition
  each circle into $\lfloor\exp(L/(2m))\rfloor$ intervals. As in
  Section 2 of [weak-gap.md](weak-gap.md), pigeonholing multiples
  of the subset and clearing the multipliers by $k!$ gives some
  $t\ne0$ with
  ```math
        1-\Re\phi(t)\ll_k m^2\exp(-L/m).
  ```
  This contradicts (3) since $L/m\ge e^{1/20}$ and $m/f=o(1)$.
  Averaging over multiplicative translates and using convexity and
  orthogonality bounds the moment by $k!m^{-k}$: two $k$-tuples
  from the subset with equal sums agree as multisets. This proves
  (4); for $b<2k$ increase the constant.
* For $b>e^8$ and $\log b>8L/f$, (3) gives
  $b\eta\ge b^{1/2}$, so each summand is at most $\exp(-\sqrt b)$.
* Otherwise $b>e^8$ and $\log b\le8L/f$. Fix an integer
  $d>32D+1$, and put $J=\lfloor b^{1/16}\rfloor$. The powers
  $1,v,\ldots,v^{d-1}$ are $J$-dissociated. A nonzero relation
  polynomial of degree $<d<f$ would have nonzero resultant with
  $\Phi_e$, divisible by $p$, but bounded by
  $(dJ)^f\le d^f p^{1/2}<p$, since $L/f\ge(\log b)/8$.
  Average over multiplicative translates of these $d$ powers as
  above and use $2J\le b$. The $2J$-th moment is bounded by the
  probability that two independent uniform words of length $J$
  on $d$ letters have the same histogram. This is at most the
  largest multinomial mass, $O_d(J^{-(d-1)/2})$, by balancing
  the counts and applying Stirling's inequalities. This proves (4).

For the complementary range $L<e^{1/10}$ use only (3)-(4) of
[weak-gap.md, Section 2](weak-gap.md), which apply since
$e>L^{10}$. They give the gap $1-|\phi(t)|\ge\eta$ with
$\eta=1/(4L(\log L)^5)=p^{-o(1)}$ and, for fixed integer $k>D$
and $b\ge2k$,
```math
 A_b\ll_k(\log L/L)^k\exp(-\eta(b-2k)).
```
Multiplying by $b^D$ costs $O_{k,D}(\eta^{-D})$ after using
the exponential, so (4) holds also here. For smaller $b$ use 1.
Thus in both ranges (4) and a gap $\eta=p^{-o(1)}$ are available.

For $B\ne\varnothing$, put $b=|B|$ and let $P_B$ be the
probability of $\sum_{i\in B}a_i\xi_i=0$ for independent uniform
phases in $H$. By Fourier inversion and Holder's inequality,
$|P_B-1/p|\le A_b$. Write $q_b$ for the maximum of this
deviation over **all** lists of length $b$ in $\mathbb F_p^\times$,
including repetitions. For $p>e^{4/3}$ the two-coset argument of
[positivity.md, Section 4](positivity.md) gives $q_b\ll e^{-4/3}$
for $b\ge3$: its independence and multiplicity steps require only
$e\lfloor e^{1/3}\rfloor\le p$ and derivative orders below $p$.
For $p\le e^{4/3}$ the second moment and invariance under $H$
give $\max_{t\ne0}|\phi(t)|\le\sqrt p/e\le e^{-1/3}$, so two
factors in Cauchy-Schwarz and one in the maximum norm give the same
bound. Apply (4) with $D=1600$ and take the weighted
geometric mean with exponents $7/8,1/8$. Thus
```math
 q_1=1/p,\quad q_2\le1/e,\quad q_b\ll e^{-7/6}b^{-200}
                      \quad(b\ge3).                         \tag{5}
```
All constants from now on are absolute.

## 2. Truncated translations

Use the notation of [fourier.md](fourier.md):
$\alpha=1-1/e,\ g=r-1/e,\ \theta=\alpha-g/p$.
For $K>0$, set
```math
 \ell_b(K)=\int_0^K\frac{s^{b-1}\exp(-s)}{(b-1)!}\,ds
          =\Pr(\operatorname{Pois}(K)\ge b),\qquad
 c_B=-g(b-1)!(P_B-1/p).
```
Define the multiaffine polynomial
```math
 D_K(z)=[X_1\cdots X_r]\exp\left(
       \sum z_iX_i+\sum_{B\ne\varnothing} c_B\ell_b(K)X_B\right),
 \qquad X_B=\prod_{i\in B}X_i .
```
It is a sum over disjoint blocks with a factor $z_i$ at each
uncovered label. Use $\ell_b(\infty)=1$. The exact identity is
```math
 R=\frac{(\theta)_r}{(\alpha)_r}\frac{I}{\Gamma(r+\theta)},\quad
 I=\int_0^\infty y^{\theta-1}\exp(-y)D_\infty(y{\bf1})\,dy. \tag{6}
```

Write $\psi_t=(\phi(ta_i))_{i=1}^r$, and let $\nu$ have atoms
of mass $1/p$ at each $\psi_t$, $t\ne0$, and mass
$(p-1)/p$ at the zero vector. Give the latter sign $+$ and
the former sign $-$, writing $\epsilon$ for this sign and
retaining atom labels. Differentiating the coefficient gives
```math
 D_U(z)=D_K(z)+g\int_K^U\frac{\exp(-s)}s
      \int\epsilon(\psi)D_s(z+s\psi)\,d\nu(\psi)\,ds
                  \qquad(0<K\le U\le\infty).               \tag{7}
```
Indeed the derivative of the exponent, modulo all $X_i^2$, is
$-g\exp(-s)\sum_{t\ne0}(\exp(s\psi_t\cdot X)-1)/(ps)$.
The positive atom accounts for the subtraction of 1.

For $\Delta(\psi)=r^{-1}\sum_i(1-|\psi_i|)$, every fixed $c>0$
satisfies
```math
          \int \exp(-cs\Delta(\psi))\,d\nu(\psi)
                         \ll_c s^{-80}\qquad(s\ge1).        \tag{8}
```
By convexity it suffices to average each coordinate separately.
For $x=|\phi(t)|\ge1/2$ use
$\exp(-cs(1-x))\le x^{\lfloor cs/2\rfloor}$, since
$-\log x\le2(1-x)$; use (4) for large $s$. The other terms
are exponentially small.

## 3. The real reference point

Put $M=r^{1/12}$. Choose $d_i\in[1,1+C/e]$ and $u_0=\sum_i d_i$
solving
```math
 1-\frac1{d_i}=\sum_{B\ni i}
      \frac{g(b-1)!P_B\ell_b(M)}{u_0^b}
           \prod_{j\in B\setminus i}d_j .                   \tag{9}
```
We will not need uniqueness. Here is a useful envelope bound.
Let $1\le K\le M,\ u\asymp r,\ 0\le l_j\le 10$, and
$\sum l_j/u\le1+C_1/K$ for a fixed constant $C_1$.
For $0\le m\le4$,
```math
 \sum_{B\ni i} b^m
 \frac{g(b-1)!(q_b+2/p)\ell_b(K)}{u^b}
       \prod_{j\in B\setminus i} l_j
 \ \ll_{C_1}\ 1/e .                                        \tag{10}
```
With one further specified distinct label in $B$, omitting its
factor $l_j$ as well, the bound is $O_{C_1}(1/(er))$ for
$m\le3$. To prove this, bound the elementary symmetric sum of
degree $b-1$ by $(\sum l_j)^{b-1}/(b-1)!$; for two specified
labels one gains $(b-1)/u$. For $x=1+C_1/K$,
$x^b\ell_b(K)\le\exp(C_1)$ and
$\sum b^m x^b\ell_b(K)\ll_{C_1} K^{m+1}$ by the Poisson generating
function (bound the sum by $\mathbb E[N^{m+1}x^N]$).
Use (5) and $M^5/p\le1/e$. In particular the map taking $d_i$
to the reciprocal of one minus the right side of (9) preserves
the indicated box for a sufficiently large absolute $C$: in this
application $\sum d_j/u_0=1$. Brouwer's fixed point theorem applies.

For a scalar $u>0$ write $x=(u-u_0)/r$. Let $w_i$ satisfy
$1/2\le |w_i|\le1,\ |w_i|^{-1}\le1+2\delta_i$, where
$0\le\delta_i\le1,\ V=r^{-1}\sum\delta_i$. Assume for now
```math
   K_0\le K\le M,\qquad K(|x|+V)\le1,                       \tag{11}
```
where $K_0$ is a sufficiently large absolute constant. Normalize
by dividing out the product of the uncovered weights $uw_i$
at **all** labels. For a subset $S$, let $Z_S$ be the sum over
disjoint blocks in $S$ with activities $a_B$ of modulus at most
```math
             \frac{|c_B|\ell_b(K)}{u^b\prod_{j\in B}|w_j|}.
```
This includes the normalized polynomial for $uw$, the one for
$u{\bf1}$, and the linear interpolation of their activities.
Then $Z_S\ne0$, and for $i\in S$
```math
 \left|\frac{Z_{S-i}}{Z_S}\right|\le D_i^*:=d_i(1+1/K+\delta_i),
 \qquad \left|\frac{Z_S}{Z_{S-i}}-1\right|\ll1/e .          \tag{12}
```
For real activities all these polynomials are positive.

Indeed in the deletion recursion the absolute increment is at most
$\sum_{B\ni i}|a_B|\prod_{j\in B-i}D_j^*$ by induction.
Apply (10) with $l_j=D_j^*/|w_j|$: its sum divided by $u$
is at most $1+C_1/K$ by (11). This gives the second estimate.
For the first, compare this bound with (9). Replacing
$|P_B-1/p|$ by $P_B+1/p$ costs at most $O(K/p)$ for the
extra uniform term. For $P_B$, the factor at $i$ costs
$O(\delta_i/e)$, and the change from $u_0$ to $u$ costs
$O(|x|/e)$ by the $b$-weighted bound (use the smaller denominator).
Replacing the other $d_j$ by $l_j$ costs
$O((1/K+V)/e)$ by telescoping with the two-label bound, since
$l_j-d_j\ll 1/K+\delta_j$. The cutoff $\ell_b(K)\le\ell_b(M)$
only helps in an upper bound. Hence the increment is at most
```math
 1-1/d_i+O((1/K+\delta_i)/e+K/p)\le 1-1/D_i^* .
```
The last inequality holds eventually since $K^2/p\le1/e$.
This closes the induction from $Z_\varnothing=1$.

## 4. Comparison at real and complex arguments

Put $B_0=\exp(-u_0)D_M(u_0{\bf1})>0$. We prove under (11)
```math
 \exp(-u)D_K(u{\bf1})
 \le B_0\exp(-c r x^2+C+C rK^{-60}).                        \tag{13}
```
For $K=M,\ |x|\le r^{-1/2}$ there is also a lower bound $cB_0$.

To see this, let $d_i(S,u)$ be the actual deletion ratio
$Z_{S-i}/Z_S$ for real arguments, using the signed coefficients.
With $m=r-|S|$, it satisfies
```math
 |d_i(S,u)-d_i|\ll
 \frac1e\left(\frac{m+1}{r}+|x|+K^{-60}\right)+M/p.         \tag{14}
```
Here are details of the approximation. Compare the reciprocal
recursion with (9) and use (12) at $w={\bf1}$. Omitting the
$m$ missing labels costs $O(m/(er))$ by (10). The uniform
term costs $O(M/p)$; the denominator change costs $O(|x|/e)$.
At $u_0$ changing the cutoff from $M$ to $K$ costs
$O(K^{-60}/e+M/p)$: for $b<K/2$ use
$1-\ell_b(K)\le\exp(-cK)$ by the Poisson lower tail, and for
larger $b$ sum (5). For the remaining error, telescope the product
of the $b-1$ actual ratios, each at a smaller set with at most
$m+b$ labels missing. If (14) holds there with constant $A$,
each difference is at most $A(b+1)$ times the right-hand scale
at $m$. Bound the other factors by $d_j(1+1/K)$ and apply
(10) with two extra powers of $b$. The cost is at most $O(A/e)$
times that scale. Taking reciprocals costs a bounded factor by
(12). Choosing $A$ large and then $e$ large proves (14) by
induction, including singleton sets.

At $u_0$ interpolate from cutoff $K$ to $M$ in the **signed**
activities. All moduli are bounded by the cutoff $M$ envelope, so
(12) applies with $M$. The derivative of $\log Z_{[r]}$ in an
activity is $Z_{[r]\setminus B}/Z_{[r]}$. The previous cutoff
estimate now uses $q_b$ alone, costing $O(rK^{-60}/e)$ in
the log, with no $rM/p$ term. Moreover,
```math
 \partial_u\log(\exp(-u)D_K(u{\bf1}))
       =-1+\frac1u\sum_i d_i([r],u).
```
Integrate (14) between $u_0$ and $u$. The leading term is
$u_0\log(u/u_0)-(u-u_0)\asymp -r x^2$ in the sense that its
negative is comparable to $rx^2$. The error is at most
```math
 O\big(rK^{-60}/e+|x|/e+r x^2/e+r|x|M/p\big).
```
Use $rM^2/p^2=o(1)$ and absorb a small multiple of $r x^2$.
This gives both claims about (13).

The essential complex comparison is the following. Suppose $v$
is a convex combination of ${\bf1}$ and the atoms of $\nu$.
Take $\delta_i=1-|v_i|$ in (11). Then
```math
              |D_K(uv)|\le D_K(u{\bf1})\exp(-rV/4).         \tag{15}
```
For each $B$ with $P_B>0$ we have
```math
                  |1-\prod_{i\in B} v_i|
                           \le b\sum_{i\in B}\delta_i.       \tag{16}
```
In fact choose a common random frequency with the specified mixture
weights (represent ${\bf1}$ by frequency zero and the zero vector
by a uniform frequency on the whole field). Independently choose
a uniform balanced phase tuple on $B$. Each marginal phase is
uniform by common rotation. The unit complex numbers
$X_i=\exp(2\pi i t a_i\xi_i/p)$ have means $v_i$ and product
one. Telescope the product about $v_i$. After subtracting its
constant and linear terms the absolute remainder is at most
$\sum_{i<j}|X_i-v_i||X_j-v_j|$, by telescoping the preceding
factors once more. The linear terms have mean zero and
$\mathbb E|X_i-v_i|^2\le2\delta_i$. This proves (16).

Keep $w_i=v_i$ if $|v_i|\ge1/2$, and vary $w_i$ on the
circle of radius $1/2$ otherwise. By the maximum modulus
principle it suffices to bound these boundary values. Then
$\prod |w_i|\le\exp(-rV/2)$; (16) holds with $b+4$ in place
of $b$, trivially if a coordinate changed. For any $B$, even
without balance, $|1-\prod w_i|\le4\sum_{i\in B}\delta_i/\eta$:
each nontrivial mixture component has deficit at least $\eta$
in every coordinate, and $|1-v_i|$ is at most twice the total
weight of those components.

Interpolate the normalized activities as in (12). The change of
$\log|Z_{[r]}|$ is bounded by
```math
 \sum_B\frac{g(b-1)!\ell_b(K)}{u^b}
        \prod_{i\in B}\frac{D_i^*}{|w_i|}
     \left(P_B(b+4)+\frac4{p\eta}\right)
                   \sum_{i\in B}\delta_i
 \ll \left(\frac1e+\frac{M}{p\eta}\right)rV .
```
This uses (10) after singling out each index carrying a deficit;
the uniform part is bounded by the Poisson sum with $m=0$.
By (2)-(3) and $M\le p^{1/12}$, the coefficient tends to zero.
The product of the uncovered weights proves (15).

## 5. Size of the reference value

At $u_0{\bf1}$ and cutoff $M$, telescope $\log Z_{[r]}$ in
any deletion order. By (12), each log differs from the increment
of the reciprocal deletion ratio by $O(1/e^2)$. In the recursion
for that increment replace the product of the $b-1$ smaller-set
ratios by 1. Each ratio differs from 1 by $O(1/e)$, and both
1 and the ratio are bounded by $d_j(1+1/M)$. Telescoping the
product and using (10) with one extra power of $b$ costs
$O(1/e^2)$ at each deletion. Each nonempty block occurs once,
at its first deletion. Consequently
```math
 \begin{aligned}
 \log Z_{[r]}
 &=\sum_{B\ne\varnothing}c_B\ell_b(M)u_0^{-b}+O(r/e^2)\\
 &=-\frac{g\binom r2\rho}{e u_0^2}\ell_2(M)
       +O(r/p+r/e^{7/6}+r/e^2).
 \end{aligned}
```
Indeed the singleton and uniform pair terms cost $O(r/p)$, and
for $b\ge3$ use (5) and $u_0\ge r$. Since $u_0=r+O(r/e)$,
the change of $-u+r\log u$ from $r$ to $u_0$ is $O(r/e^2)$.
As $1-\ell_2(M)=(1+M)\exp(-M)$, this gives
```math
 \log B_0=-r+r\log r-\frac{r\rho}{2e}
 +O\left(\frac1e+\frac r p+\frac{r}{e^{7/6}}
                 +\frac re(1+M)\exp(-M)\right).             \tag{17}
```
In particular $B_0=\exp(-r)r^r\exp(O(r/e))$, independently of
the choice of a fixed point in (9).

## 6. The stopping rule

Start (7) at $U=\infty,\ z=y{\bf1}$, $y>0$. After $n$
translations write
```math
 U=s_n\ (n>0),\quad S=\sum_{j=1}^n s_j,\quad u=y+S,\quad
 z=y{\bf1}+\sum_{j=1}^n s_j\psi_j=uv,\quad
 V=\frac1r\sum_i(1-|v_i|),\quad T=|x|+V .
```
In particular $v$ has the required convex representation and
```math
                 uV\ \ge\ \sum_{j=1}^n s_j\Delta(\psi_j)=:A.       \tag{18}
```
Choose, with $1/0=\infty$,
```math
              K=\min\{U,M,\max(K_0,1/T)\}.                        \tag{19}
```
Keep the first term $D_K(z)$ in (7); if $K<U$, expand the
integral term by applying the rule again at the new point with
upper limit $s$. Thus each retained term has a path with
$\infty>s_1>\cdots>s_n\ge K_0$ (endpoints of integrals are
irrelevant). Its contribution to $I$ is the integral, over the
permitted paths, of
```math
 y^{\theta-1}\exp(-u)D_K(uv)\,dy
       \prod_{j=1}^n g\,\epsilon(\psi_j)\,d\nu(\psi_j)\frac{ds_j}{s_j}.
                                                                    \tag{20}
```
The empty path is included. This expansion is exact: for fixed
$r,p$, uniformly in the cutoff, $|D_K(z)|\le C_{r,p}(1+u)^r$
by the finite block expansion. The same estimate holds for the
unexpanded remainder at depth $n$, with $K$ replaced by $U$.
Absorb the polynomial into half of $\exp(-u)$ and enlarge the
domain to all ordered steps above $K_0$. After integrating in
$y$ the resulting bound at that depth is
```math
 \frac{C'_{r,p}}{n!}
  \left(2g\int_{K_0}^\infty \exp(-s/2)\frac{ds}{s}\right)^n .
```
This tends to zero and is summable. All restrictions in (19) are
measurable; no differentiation of the stopping rule is involved.

Call a retained term near if $T\le1/K_0$. Then (11) holds, and
there is a converse bound when the cutoff is below $M$:
```math
             K<M,\quad T\le1/K_0\quad\Longrightarrow\quad
                          T\ge 1/(2K).                            \tag{21}
```
Unless the upper limit $U$ binds, (19) gives $T=1/K$.
Otherwise $K=U=s_n<M$. The preceding state permitted a step
of size $s_n$, so $T_{\rm prev}\ge1/s_n$. Indeed its own
upper limit was strictly larger than $s_n$, as was $M$.
Now $u\asymp r$ at the terminal point, and
$v-v_{\rm prev}=(s_n/u)(\psi_n-v_{\rm prev})$.
Thus $|T-T_{\rm prev}|\le s_n/r+2s_n/u=O(s_n/r)$.
Since $M^2/r=o(1)$, this proves (21).

One estimate will be used for all paths. For a fixed $c>0$, sum
the positive path measures (the product in (20) with signs removed)
weighted by $\exp(-cA)$, dropping all restrictions except order
and $s_j\ge k\ge1$. The sum, including the empty path, is
```math
 \exp\left(g\int_k^\infty\int\exp(-cs\Delta(\psi))\,d\nu(\psi)
                                  \frac{ds}{s}\right)
 \le \exp(C_c r k^{-80}) .                                      \tag{22}
```
This follows from symmetry of the enlarged integrals and (8).
For nonempty paths subtract 1 from both sides.

## 7. Integration near the reference point

Write $J_0=B_0 r^{\theta-1}\sqrt r$. On near paths $r/2<u<2r$
eventually. Combining (13), (15), (18) and (21) gives, for some
absolute $c>0$ and sufficiently large fixed $K_0$,
```math
 \exp(-u)|D_K(uv)|\le C B_0
   \exp\left(-c\frac{(u-u_0)^2}r-cA
                 -c{\bf1}_{K<M}\frac r{K^2}\right).               \tag{23}
```
Indeed reserve part of the quadratic and deficit terms for the
first two losses. The rest dominates a constant times $rT^2$,
since $V\le1$. If $K<M$ this absorbs $CrK^{-60}$ with room
to spare; for $K=M$, $rM^{-60}=o(1)$.

For fixed steps the integral of the first loss against
$y^{\theta-1}dy$ on $y>0$ is $O(1+\sqrt r)$, uniformly in
$S$: use $1/\theta\le2$ below 1 and the full Gaussian integral
above 1. If $K<M$, group the paths by $k\le K<2k$, where
$k=2^j K_0<M$, $j\ge0$. All their steps are at least $k$.
By (22)-(23) the absolute contribution of this group is bounded by
```math
             C B_0\sqrt r\exp(-c r/(4k^2)+C_c r k^{-80}).
```
Increase $K_0$ to absorb the last term. The sum of these bounds
is $o(J_0)$, since $r/M^2=r^{5/6}$, there are $O(\log r)$
groups, and $r^{1-\theta}\le r^{2/e}$.

When $K=M$, every nonempty path has all steps at least $M$.
Together they cost at most
```math
 C B_0\sqrt r\{\exp(C_c r M^{-80})-1\}=o(J_0).
```
The empty near path has a positive integrand by (12). On this path
$y=u\asymp r$, so its total is $O(J_0)$ by (23). On
$|y-u_0|\le\sqrt r$ it has $K=M$, hence contributes at least
$cJ_0$ by the lower bound in (13). These estimates separate
the positive contribution before taking absolute values on any
translated paths.

## 8. Far paths and conclusion

On $T>1/K_0$ the cutoff is $K_0$. Fix $0<a<1$, to be made
small after $K_0$ is chosen. Majorize each uncovered weight by
$L_i=u|v_i|+ar$. Factoring out $\prod L_i$, taking absolute
values of the activities and dropping disjointness gives
```math
 \begin{aligned}
 |D_{K_0}(uv)|
 &\le \prod_i L_i\,
     \exp\left(\sum_B\frac{|c_B|\ell_b(K_0)}{(ar)^b}\right)\\
 &\le (u+ar)^r\exp\left(-\frac{ruV}{u+ar}+O_{a,K_0}(r/e)\right).
 \end{aligned}                                                    \tag{24}
```
Indeed the sum in the exponent is bounded by
$r\sum_{b\ge1} q_b a^{-b}\ell_b(K_0)/b=O_{a,K_0}(r/e)$
by (5) and the Poisson tail. This bound is useful even at $u=0$
by continuity.

Here are the constants needed to avoid a dependence of the path
cost on the far-region threshold. Put $t=u/r$ and
$F(w)=w-1-\log w$. Dividing $\exp(-u)$ times (24) by $B_0$,
the log bound per label from (17) is
```math
             a-F(t+a)-\frac{tV}{t+a}+O_{a,K_0}(1/e).
```
For $0<t\le10$, reserve half the deficit term for
$-A/(22r)$. If $|x|>1/(2K_0)$, then $|t+a-1|\ge1/(4K_0)$
for $a\le1/(8K_0)$ and large $e$, since $u_0/r=1+O(1/e)$.
Use $F(w)\ge (w-1)^2/(2\cdot11^2)$ for $0<w\le11$.
Otherwise $t\ge1/2$ and $V>1/(2K_0)$, so the remaining half
of the deficit suffices. Thus with an absolute $c_0>0$, choosing
$a$ sufficiently small compared with $K_0^{-2}$ and then
$e$ sufficiently large, the bound is
```math
       \exp(-u)|D_{K_0}(uv)|\le B_0\exp(-c_0 r/K_0^2-A/22).
```
Here $y\le10r$; integrate $y^{\theta-1}$ at cost $O(r)$
and use (22) with $k=K_0$. Take $K_0$ large enough in advance
that $C_{1/22}K_0^{-80}<c_0/(2K_0^2)$. This gives $o(J_0)$.
For $t>10$, $F(t+a)\ge t/2$; the same log bound gives at most
$-t/4$ eventually. Split $\exp(-u/4)$ into factors bounded
by $\exp(-r),\,\exp(-y/16),\,\exp(-A/16)$, using $A\le S$.
Another application of (22), enlarging $K_0$ in advance if
necessary, gives $o(J_0)$ here too. All required lower bounds
on $K_0$ are absolute, before the choice of $a$.

It follows that $cJ_0\le I\le CJ_0$. Stirling's formula uniformly
for $1/2\le\theta\le1$ gives
```math
 \log\Gamma(r+\theta)
    =-r+r\log r+(\theta-1/2)\log r+O(1).
```
Also $|\log((\theta)_r/(\alpha)_r)|\le 2H_r/e$, where
$H_r=\sum_{i=1}^r1/i$. Substitution in (6) and (17) yields
```math
 \log R=-\frac{r\rho}{2e}
   +O\left(1+\frac{H_r}{e}+\frac r p+\frac r{e^{7/6}}
                +\frac re(1+M)\exp(-M)\right).
```
This error is $o(r/e)$ when $r/e\to\infty$. For bounded $r/e$
use [weak-gap.md, Section 1](weak-gap.md). Every sequence admits
a subsequence with bounded ratio or one with ratio tending to infinity,
so applying this dichotomy to a sequence violating (1) proves (1).

**Why the threshold is absolute.** We have positivity along every
sequence with $e,r\to\infty$ by the integral bounds, uniformly in
$p,a$. If no $e_0$ existed, for each $n$ choose a counterexample
with $e\ge n$. Theorem A of [positivity.md](positivity.md) forces
$r>e/3$, so this would be just such a sequence. This contradiction
proves the threshold assertion. It gives neither a usable numerical
threshold nor the asymptotic (1) for a fixed $e$ as $r\to\infty$.
