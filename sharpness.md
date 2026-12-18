# Equality in the character bound and a cyclotomic rank calculation

## 1. The two statements

Let $e\ge3$, and let $M_1$ be the labelled count of
[character.md](character.md). Write $H=\mu_e$ and
$L_r=\prod_{j=1}^{r-1}((e-1)j-1)$.

**Equality for the lower bound.** In characteristic zero or
$p>er-2$, the equality $M_1(I)=L_r$ holds exactly as follows:

* $r=1$: always.
* $r=2$: precisely when $-a_1/a_2\in H$.
* $r\ge3$: precisely when $e=6,\ r=3$ or $4$, and all
  coefficients lie in a single $H$-coset.

Thus for every $r\ge5$ the uniform bound is strict. This does not
determine the actual minimum for general $r$.

The following separate result is used in the proof. Count in the
algebraic closure, whether or not $H$ is split over the prime field.

**Diagonal cyclotomic number.** Let $e=2m\ge4$, in characteristic
zero or prime characteristic $p>3m$. Set
```math
   z=\#\{x\in H:1+x\in H\}.
```
Then $z\le m-1$, with
```math
 \boxed{z=m-1 \quad\Longleftrightarrow\quad
         e=6\quad\text{or}\quad p=2e+1.}                   \tag{1}
```
The second alternative applies only in positive characteristic.
The inequality and the quadratic-residue example are known:
see [Betsumiya, Hirasaka, Komatsu and Munemasa, Theorem 1.1(iii)](sources.md).
Their subgroup-size parameter is our $e$. The point of the argument
below is the necessity in (1), using two more entries of the matrix
after eliminating its leading block.

## 2. A Hankel form before and after wrapping

Write $k=2m$ in the calculation. Define two linear functionals
on polynomials by
```math
  L(x^i)=\binom{k}{i},\qquad
  L_*(x^i)=\binom{k}{i\bmod k}.
```
The first is zero for $i>k$. They agree through degree $k$,
including degree $k$ itself. The matrix
$(L_*(x^{i+j}))_{0\le i,j<k}$ has rank $k-z$, since
```math
   L_*(x^d)=\frac1k\sum_{\xi\in H}\xi^{-d}((1+\xi)^k-1),
```
and the two Vandermonde factors are invertible. The leading
$(m+1)$-square block thus uses only $L$.

For $m\ge3$, define $Q_j$, $0\le j\le m+2$, as the monic
eigenpolynomial of degree $j$ of
```math
   \mathcal D=(x+x^2)\partial_x^2+(x-k)\partial_x,\qquad
   \mathcal D x^j=j^2x^j-j(k-j+1)x^{j-1}.
```
The eigenvalues $j^2$ are distinct in the indicated range:
for distinct indices their sum of indices is at most $2m+3\le3m$.
The binomial recurrence gives
$L((x+x^2)f'+(x-k)f)=0$, first on monomials and then by linearity.
Consequently $L(g\mathcal D f)=-L((x+x^2)f'g')$; distinct
eigenpolynomials are orthogonal for $L$.

Write $Q_j=x^j+a_j x^{j-1}+b_j x^{j-2}+\cdots$. Comparing
coefficients in the eigenvalue equation gives
```math
 a_j=-\frac{j(k-j+1)}{2j-1},\qquad
 b_j=\frac{j(k-j+2)(k-j+1)}{4(2j-1)}\quad(j\ge2).
```
Here the first formula also holds for $j=1$; set $b_1=0$.
Let $N_j=L(Q_j^2)$. Then $N_0=1$, $N_1=-k(k+1)/2$, and
for $2\le j\le m+1$,
```math
 N_j=\beta_j N_{j-1},\qquad
 \beta_j=b_j-b_{j+1}-(a_j-a_{j+1})a_j
       =-\frac{(k+j)(k-j+1)}{4(2j-1)^2}.
 \tag{2}
```
Indeed $L((xQ_{j-1})Q_j)=N_j=L(Q_{j-1}(xQ_j))$, and the
coefficient of $Q_{j-1}$ in $xQ_j$ is $\beta_j$ by monicity.
This does not assume nonvanishing of $N_{m+1}$. Through $j=m$
all these norms are nonzero because $p>3m$. The leading block is
therefore nonsingular, giving $z\le m-1$.

## 3. Two entries beyond the leading block

Put $n=m+1,\ N=N_m$, and $c_i=\binom{k}{i}$.
Suppose $z=m-1$. The leading block then has the full rank of the
matrix. In the monic basis $Q_0,\ldots,Q_m,Q_n,Q_{n+1}$
(degrees at most $k-1$), its Schur complement must be zero.
For the row of $Q_n$ the only nonzero cross entry against the
leading block is $L_*(Q_n Q_m)=k$. For $Q_{n+1}$ the corresponding
entry against $Q_m$ is $c_2+k(a_m+a_{n+1})$. All these changes
come from replacing moments in degrees $k+1,k+2,k+3$ by
$k,c_2,c_3$, respectively. Thus the first two entries in the
row of the Schur complement are
```math
 \begin{split}
 A&=\beta_n N+c_2+2ka_n-k^2/N,\\
 B&=c_3+(a_n+a_{n+1})c_2+k(b_n+b_{n+1}+a_na_{n+1})
        -k(c_2+k(a_m+a_{n+1}))/N .
 \end{split}
```
Substituting (2) and the two leading coefficients gives
```math
 \begin{split}
 A&=-\frac{m\,(N+4(2m+1))((3m+1)N+4m(2m+1))}
              {4(2m+1)^2 N},\\
 B&=\frac{m^2(4m+1)((2m-1)(m-1)N+12(2m+1))}
              {6(2m-1)(2m+3)N}.
 \end{split}                                                \tag{3}
```
All denominators are units. Unless $p=4m+1$, the prefactor of
the last parenthesis in $B$ is also nonzero, since $p>3m$.
Call that parenthesis $J$. With $D=(2m-1)(m-1)$ the two
identities
```math
 \begin{split}
 J-D(N+4(2m+1))&=-4(m-2)(2m+1)^2,\\
 (3m+1)J-D((3m+1)N+4m(2m+1))&=-4(m-3)(m+1)(2m+1)^2
 \end{split}
```
exclude $A=B=0$ for $m\ge4$. In particular no cancellation
by $3m+1$ is used. This gives the desired strict inequality.

For $m=2$ the full matrix determinant is $375=3\cdot5^3$,
so $z=0$. For $m=3$, the two primitive cube roots work, while
$-1,1$ do not, and a primitive sixth root $\xi$ gives
$(1+\xi)^6=-27\ne1$ under the characteristic bound. Thus $z=2$.
Finally if $p=4m+1$, the group consists of the nonzero squares
in the prime field. The equation $v^2-u^2=1$ has $p-1$ solutions
there by factoring. Exactly four have $uv=0$, since $-1$ is
a square. Each remaining $u^2$ is counted four times, giving
$z=(p-5)/4=m-1$. This proves (1).

## 4. Returning to the geometric count

All coefficients in [the comparison formula](character.md) for
$u=1,\ l=e-1$ are strictly positive. Equality with $L_r$ holds
if and only if $M_{e-1}(B)=0$ for **every** subset of size at least
two: isolate any such block and use singleton blocks elsewhere.
For a pair the single linear equation gives $M_{e-1}=1-z_B$,
where $z_B$ is the indicator of $-a_i/a_j\in H$. For $r\ge3$
all pairs can be resonant only if $-1\in H$, hence $e$ is even
and all entries lie in one coset. Scaling the list and changing
representatives by phases lets us take all entries to be 1.

For a triple of ones the auxiliary count is
```math
       M_{e-1}(1,1,1)=(e+1)-3-2z=e-2-2z .
```
Indeed in (9) of the character note the unmultiplied generic degree
is $e+1$, each pair contributes 1 and the triple contributes
$2z$ (the ordinary three-point fibre has one point for nonzero
residues summing to zero). Now $p>er-2$ excludes $p=2e+1$
when $r\ge3$ and $e\ge4$. By (1) only $e=6$ remains.

For $e=6$, the balanced phase counts $z_b$ on ones for
$b=2,3,4,5$ are $1,2,15,60$ in the required characteristics.
Here is a short way to compute them. Write a primitive sixth root
as $\omega$ with $\omega^2=\omega-1$. Sums of $b$ such roots
have integer norm at most $b^2$, less than $p$ for $p>6b-2$
in these four cases. A sum reducing to zero must already be zero.
In the three opposite pairs of directions $1,\omega,\omega^2$,
the net multiplicities must be $(t,-t,t)$. At lengths 2 and 4
only $t=0$ is possible, giving 6 and
$3\binom42+3\cdot4!=90$ ordered choices. At lengths 3 and 5
one has $t=\pm1$, giving $2\cdot3!=12$ and
$2\cdot3\cdot5!/2=360$ choices. Divide by 6 for common phase.

Equivalently by the ordinary refinement formula in
[rotation.md, (6)](rotation.md) the numbers $D_2,D_3,D_4,D_5$
are $1,4,90-18\cdot3=36,1440-24\cdot10\cdot4=480$.
This small calculation also follows directly: for four leaves each
balanced pairing costs one of the two ordinary generic solutions,
and for five each balanced pair/triple split costs two of the six.
Using an exponential variable $x$ for identical labels, (11) of
the character note gives, through degree five,
```math
  1-5\sum_{b=1}^5 M_5(1^b)\frac{x^b}{b!}
  \equiv (1-6x+3x^2+4x^3+9x^4+24x^5)^{5/6}
  \equiv 1-5x-x^5\pmod{x^6}.
```
Use only terms through the available length. Thus $M_5(1^4)=0$
but $M_5(1^5)=24$, which excludes all longer lists. The two
exceptional equalities for $M_1$ are $36$ and $504$.

The complex empty auxiliary fibres in lengths 3 and 4 correspond
to entries (12) and (13) of [Gendron and Tahar, Theorem 1.6](sources.md).
The argument here also treats the indicated positive characteristics.
See [the symbolic and finite checks](sharpness_check.py) and
[their record](sharpness.json). The rank argument is independent
of the geometric proof; the equality classification uses that proof.
