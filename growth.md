# From additive balls to uniform Fourier moments

Let $H$ be a multiplicative subgroup of order $e\ge3$ of a
finite field, and **take $K=\mathbb F_p(H)$**, $q=|K|$.
For a fixed nontrivial additive character $\chi$ of $K$, write
$\phi(t)=e^{-1}\sum_{h\in H}\chi(th)$. We prove
```math
 \begin{split}
  1-|\phi(t)|&\ge\frac1{16}\,8^{-2\lceil\log q/\log(e/2)\rceil}
                  =q^{-o(1)}\qquad (t\ne0),\\
  A_b:=q^{-1}\sum_{t\ne0}|\phi(t)|^b&\ll_D e^{-1}b^{-D}
                      \qquad(b\ge2,\ e\ge 2\cdot8^{2D}).       \tag{1}
 \end{split}
```
The first asymptotic is as $e\to\infty$; $D>0$ is fixed.
The second estimate is uniform over all $b$, with **one factor
of $1/e$ retained**. The size threshold here is just a sufficient
one for this lemma, not a threshold for the geometric results.
Taking a larger ambient field with unremoved annihilator would make
the assertion false.

## 1. Growth before coverage

Let $S_n=n(H-H)$ be the sum of $n$ copies of the difference set.
It contains zero and is symmetric and invariant under $H$. We have
```math
              |S_{8n}|\ge\min(q,e|S_n|/2).                    \tag{2}
```
The proper ratio-set case below is [Cochrane and Cipra](sources.md),
Lemma 4.2, with $X=S_n$; we include its short argument. Their
Lemma 4.4 also treats growth of iterated difference sets. Put $S=S_n$ and
$\mathcal R=(S-S)/(H-H)$, omitting zero denominators.
The additive span of $H$ is a subring containing 1 and hence equals
$K$. If $\mathcal R\ne K$, choose $u\in\mathcal R,\ h\in H$
with $u+h\notin\mathcal R$; otherwise $\mathcal R$ would be
invariant under all translations. Then $|S+(u+h)H|=|S|e$
by injectivity. Writing $u=(s-s')/(x-y)$, multiplication by
$x-y$ puts the set inside
```math
          (x-y)S+(s-s')H+h(x-y)H\subseteq S_{4n+1}.
```

If $\mathcal R=K$, average the number of ordered collisions of
$(s,h)\mapsto s+u h$ over $u\in K$. For $P=e|S|$ the mean is
$P+|S|^2 e(e-1)/q<P+P^2/q$, because two different last
coordinates determine exactly one multiplier. Cauchy-Schwarz gives
some $u$ with $|S+uH|>Pq/(P+q)$. Clearing its denominator as
above puts a dilate inside $S_{4n}$. If $P\ge q$ this last
ball has more than half the elements, so doubling covers $K$.
Otherwise it has more than $P/2$ elements. This proves (2).

Since $S_1$ contains a nonzero coset, iteration gives either
$S_n=K$ or $|S_n|\ge e(e/2)^{\lfloor\log_8 n\rfloor}$.
In particular $S_n=K$ for
$n=8^{\lceil\log q/\log(e/2)\rceil}$.

## 2. Transfer of near-maximal frequencies

Suppose $1-|\phi(t)|=\delta\le 1/(16n^2)$. For $h$ uniform
on $H$ and $x\in H$, the variable $\chi(thx)$ has $L^2$
distance $\sqrt{2\delta}$ from the fixed unit number
$\phi(t)/|\phi(t)|$. Thus for any $s\in S_n$, telescoping
the product of $n$ phases and $n$ conjugates gives
```math
        \|\chi(ths)-1\|_2\le 2n\sqrt{2\delta},
        \qquad \Re\phi(ts)\ge1-4n^2\delta\ge3/4 .
```
The same random $h$ is used in every factor. By $H$-invariance
the average of $\phi(ts)$ on $S_n$ is the normalized Fourier
coefficient of the uniform distribution on $S_n$ at $t$.
When $S_n=K$ this is impossible for $t\ne0$, proving the gap.
Otherwise Parseval gives
```math
 q^{-1}\#\{t\ne0:1-|\phi(t)|\le 1/(16n^2)\}
                      \le \frac{16}{9|S_n|}.
```
If $e\ge2\cdot8^{2D}$, the last bound is $O_D(e^{-1}n^{-2D})$.
For $0<u\le1/16$ take $n=\lfloor1/(4\sqrt u)\rfloor$; for
$1/16<u\le1/2$ use $q^{-1}\sum|\phi|^2=1/e$.
Thus the normalized distribution of deficits on $[0,u]$ is
$O_D(u^D/e)$ throughout $0<u\le1/2$.
Integrate against $(1-u)^b$, or bound it by $\exp(-bu)$
and integrate by parts. The contribution is $O_D(b^{-D}/e)$.
On $|\phi|<1/2$ use $2^{2-b}/e$ by the second moment.
This proves (1) without a maximum exponential-sum theorem.

## 3. Short and long zero sums

Assume $p>er-2,\ e,r\to\infty$. For a list of any length $b$
in $K^\times$, with independent phases, write $P_B$ for the
zero-sum probability and $q_b$ for the largest $|P_B-1/q|$,
including repeated labels. Then
```math
  q_1=1/q,\quad q_2\le 1/e,\qquad
  q_b\ll\frac{b^{-200}}{e\min(e,r)^{1/6}}\quad (b\ge3).       \tag{3}
```
Indeed $q_b\le A_b$ by Fourier inversion and Holder for $b\ge2$.
For a short-block saving use the auxiliary polynomial in
[positivity.md, Section 4](positivity.md), now with
```math
 B_0=\lfloor\min(e^{1/3},r/2)\rfloor,\qquad
 A_0=\lfloor e/B_0\rfloor,\qquad D_0=\lfloor B_0^2/2\rfloor .
```
Here $A_0\ge B_0^2,\ e B_0<p$, and $D_0<p$.
The same independent monomials and derivative conditions bound
any nonzero two-coset sum multiplicity by
$(A_0-1+2e(B_0-1))/D_0=O(e/B_0)$.
Exposing all but two phases, the partial sum vanishes with
probability at most $1/e$; the conditional last-pair probability
in that case is at most $1/e$. Hence $P_B\ll1/(e B_0)$.
Since $q\ge er+1$ (it is $1\bmod e$), this holds for the
deviation too. Take the geometric mean with (1) at $D=400$,
using $B_0\gg\min(e,r)^{1/3}$.

When $p>e^{4/3}$, the same proof uses
$B_0=\lfloor e^{1/3}\rfloor$ even at bounded lengths, with
$1/q\le1/p<e^{-4/3}$. When $K=\mathbb F_p$ and $p\le e^{4/3}$,
Parseval and the size-$e$ frequency orbits imply
$\max_{t\ne0}|\phi(t)|\le\sqrt p/e\le e^{-1/3}$.
In either case $q_b\ll e^{-7/6}b^{-200}$ for $b\ge3$.
This last small-$p$ argument is specific to the split case.
