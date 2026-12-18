# Integer relations of modular zero sums

Let $q\ge2,\ n\ge q+1$, and let $a_1,\ldots,a_n$ be **units**
in the additive cyclic group $C_q=\mathbb Z/q\mathbb Z$ (that is,
each generates it). For $I\subseteq[n]$ write $a_I=\sum_{i\in I}a_i$.
The empty sum is included. Put
```math
 L=\left\langle {\bf1}_I:a_I=0\right\rangle_{\mathbb Z}
 \subseteq\mathbb Z^n,\qquad U=\mathbb Z^n/L .
```
The map $\phi:U\to C_q$ taking the image $u_i$ of the $i$-th
coordinate vector to $a_i$ is onto.

**Theorem.** Exactly one of the following holds.

1. The map $\phi$ is an isomorphism. Equivalently $L$ consists
   of all integer vectors $x$ with $\sum a_i x_i=0\bmod q$.
2. There are a unit $t\bmod q$ and primitive nonzero integer
   coefficients $b_i$ with
   ```math
      a_i=t b_i\bmod q,\qquad
      B_+=\sum_{b_i>0} b_i<q,\qquad B_-=\sum_{b_i<0}(-b_i)<q .
   ```
   In this case $U\simeq\mathbb Z$ via $u_i\mapsto b_i$,
   the coefficients are unique up to simultaneous negation, and
   their integer subset sums fill $[-B_-,B_+]$.

Here primitive means $\gcd_i |b_i|=1$. In particular, the existence
of any such short lift forces the second alternative: it gives a
nonzero map $U\to\mathbb Z$, because a lifted subset sum divisible
by $q$ must be zero. No zero-sum assumption on the **whole** list
is needed.

For prime modulus, compare the determination of a linear form
over the same finite field by its Boolean zeros in Balandraud and
Girard (see [sources](sources.md)). The object here is the **integer**
quotient, not the dimension after reduction modulo the prime.

## Proof

For $E\subseteq[n]$, denote its subset sums in $C_q,U$ by
$S(E),T(E)$, respectively. There are three elementary facts.

* Every subset sum in $U$ above $0\in C_q$ is zero by definition.
  If $S(E^c)=C_q$, then $\phi$ is injective on $T(E)$:
  complete two sums of equal residue with the same subset of $E^c$.
* Translating a nonempty proper subset of $C_q$ by a generator
  increases the size of its union with the translate by at least one.
  Growth by just one means that the set is a single interval in the
  cyclic order of that generator: count the ends of runs. In particular
  $|S(E)|\ge\min(q,|E|+1)$.
* For an interval of $s$ consecutive points in a cycle of length
  $h$, translation by $d$ steps, $0<d<h$, adds
  $\min(d,h-d,s,h-s)$ points. This follows by intersecting the
  interval with the translate, cutting at the starting point.
  Thus if $2\le s\le h-2$, a shift adding just one is a unit
  step in one direction or the other. The analogous assertion on
  an infinite line follows from $\min(|d|,s)$.

**Construct a prefix.** Start with one arbitrary index. Until all
residues are covered, append an unused index increasing the number
of subset sums by at least two whenever possible. At size $q-1$
append any unused index and stop. Otherwise stop if no such increase
is possible. Write $i_1,\ldots,i_k$ for the resulting prefix,
$E_r=\{i_1,\ldots,i_r\}$ and $J=E_k^c$. We have
```math
 |S(E_r)|\ge 2r\quad(1\le r<k),\qquad
 k\le\lfloor(q+1)/2\rfloor,\qquad j=|J|>q/2 .
 \tag{1}
```
Indeed the first step gives two sums and every nonfinal step adds
at least two. Before the last step there are at most $q-1$ sums.
For $q=2$ the first step already ends the construction.

**Starting interval.** We will represent $u_i$, $i\in J$,
as $b_i g$ for some $g$ with generating projection, such that
the integer subset sums of these $b_i$ form a full interval and
some $|b_i|=1$.

If the prefix is incomplete, $2\le |S(E_k)|\le q-2$, and all
remaining shifts add just one. The interval facts imply that their
residues coincide up to sign. Their images in $U$ then coincide
up to the same signs: opposite residues sum to zero, and equal
residues have equal lifts since the other $n-2\ge q-1$ indices
cover all residues. Take $g$ to be one of these images.

If the prefix is complete, $\phi$ is injective on $T(J)$, so
$|T(J)|\le q<2j$. Starting with one term of $J$, greedily add
terms whose translates increase the subset sum set in $U$ by
at least two. We must stop before exhausting $J$. Write $T$
for the set at this stop, $|T|\ge2$, and $g$ for any remaining
term. Its order is infinite or a multiple of $q$.

If **any** remaining term $h$ has order $q$,
take that term as the shift. An entire $\langle h\rangle$-coset
in $T$ uses all $q$ possible points, hence $T=\langle h\rangle$
since $0\in T$. Otherwise every occupied coset contributes at
least one new point, so only one coset is occupied, and again
$T\subseteq\langle h\rangle$. Every remaining term must belong
to this subgroup: a disjoint translate would add $|T|\ge2$.
Thus all $u_i$ for $i\in J$ lie in a subgroup of order $q$.
We retain this as the subgroup case below.

Otherwise $g$ has order at least $2q$ or infinite. No full
coset can occur. Counting runs in each coset shows that $T$
is a single interval in $\langle g\rangle$ containing zero.
The other unused terms belong to this subgroup for the same
disjointness reason. As $2\le |T|\le q$, they are all $\pm g$.
In particular one of the terms is $g$ itself.

To lift the terms already used to form $T$, write its indices
as an interval $[A,B]$ containing zero, with $B-A=|T|-1<q$.
Take the representative of each term in that interval. Along any
path adding one term at a time, successive representatives have
difference in $[-(B-A),B-A]$. The representative of the added
term lies there too. These two integers agree, since they agree
in $\langle g\rangle$ of order at least $2q$ or infinite.
Consequently the actual integer subset sums fill $[A,B]$.
Adding the unused terms $\pm1$ preserves this property.

**Reinsert the prefix backwards.** At step $r=k,\ldots,1$ let
$D=E_r^c$ consist of all terms already treated and put $v=i_r$.
At most $h=\max(0,q-1-|D|)\le\max(0,r-2)$ residues are missing
from $S(D)$. By (1), $|S(E_{r-1})|>2h$, also for $r=1$
since $S(\varnothing)=\{0\}$. Thus a single subset of $E_{r-1}$
has sum $x$ with both $-x$ and $-x-a_v$ in $S(D)$.
Complete that subset to zero in two ways, the second using $v$.
Subtracting the two relations gives
```math
 u_v=u_{D_1}-u_{D_2},\qquad D_1,D_2\subseteq D,
 \quad u_H=\sum_{i\in H}u_i.                                 \tag{2}
```
In the subgroup case this puts every term in the same group of
order $q$, proving alternative 1. In the interval case choose
$b_v=b_{D_1}-b_{D_2}$ in integer coordinates, with
$b_H=\sum_{i\in H}b_i$. Its absolute value is bounded by the
width of the current interval. The union of the interval and its
translate by $b_v$ is therefore another full integer interval.
This argument does not require the enlarged interval to project
injectively to $C_q$.

We have obtained a cyclic $U=\langle g\rangle$. If $qg=0$
then alternative 1 holds. Otherwise the final interval cannot
contain $q$ or $-q$, as such a subset sum projects to zero
but is nonzero in $U$. Thus both endpoints have absolute value
less than $q$. Every relation defining $U$ now holds exactly
in the integer coordinates. The map $u_i\mapsto b_i$ sends $g$
to 1 (some term was chosen as $g$), and is inverse to
$1\mapsto g$. This proves alternative 2, including uniqueness
since a primitive lift gives a surjective map to $\mathbb Z$.

## Consequences for weighted trees

Let the nonzero integers $w_i$ have sum zero and write
$g_0=\gcd_i|w_i|$, $d_0=\sum_{w_i>0} w_i/g_0$.
Suppose their simple-pole fibre is nonempty in characteristic
zero. Dividing the weights by $g_0$ preserves the configurations,
and the local degree at infinity of the associated rational
function is $n-1$. Thus $d_0\ge n-1$, as in
[the degree obstruction](residue-norm.md). For an actual weighted
tree this also follows by cutting each edge: its weight is, up to
sign, a partial sum, so all $n-1$ edge weights are divisible by
$g_0$.

**Short-lift obstruction.** Suppose $2\le q\le n-1$ and every
$w_i$ is prime to $q$. Then some nonzero subset sum is
divisible by $q$. Indeed, if every modular zero lifted to zero,
$u_i\mapsto w_i/g_0$ would be a surjection to $\mathbb Z$;
alternative 2 would force $d_0<q$, a contradiction.

**Exact gcd.** Take $a_i=w_i\bmod q$. Under the preceding
hypotheses the more precise statement is
```math
 \gcd\{\,|w_I|:\ q\mid w_I\,\}=
 \begin{cases}
 qg_0 & \text{in alternative 1},\\
 \gcd_{i<j}|b_iw_j-b_jw_i| & \text{in alternative 2}.
 \end{cases}                                                 \tag{3}
```
The left side generates the image of $L$ under $x\mapsto w\cdot x$.
In the first case this image is $g_0\mathbb Z\cap q\mathbb Z$,
with $(q,g_0)=1$. In the second, $L=\ker b$ is generated by
$b_i e_j-b_j e_i$: take integers $c_i$ with $\sum c_i b_i=1$
and sum these generators with coefficients $c_i x_j$ over ordered
pairs for any $x\in\ker b$. This gives (3).

If $n\ge2q-1$ only alternative 1 can occur, since
$\sum|b_i|\le2q-2$. This threshold is sharp. For $q\ge3$
and any $K\ge2$, take $q-1$ weights 1, $q-2$ weights
$q^K-1$, and one negative weight balancing them. This is a star,
and modulo $q^K$ the list is $q-1$ copies each of $1,-1$.
The short lift modulo $q$ has these same signs; all sums divisible
by $q$ are divisible by $q^K$, and $1+(q^K-1)=q^K$ occurs.
For instance $(1,1,8,-10)$ gives gcd 9 at 3. Nonemptiness
does not force the *original* weights to equal a short lift.

**Prime support.** For every prime $p\le n-1$, some proper
nonempty subset has $0\ne w_I\equiv0\bmod p$. If $p\mid w_i$
use the singleton, and otherwise use the preceding short-lift
obstruction (only its existence conclusion is needed). Combining
this with the [large-prime theorem](inertia.md) removes the small
prime exception from the field-discriminant support bound.

The size threshold for this existence statement is sharp. For an
odd prime $p\ge5$ take $n=p$ and weights
$(2^{p-2},-(p-2),-(p-2))$, with the exponent denoting repetition.
Every residue is 2, so there is no proper modular zero. There is a
tree: connect the two negative vertices through one positive vertex
by unit edges, and give each negative vertex $(p-3)/2$ positive
leaves on edges of weight two. Equivalently the simple-pole moment
equations have nonempty fibre by nonresonance in characteristic zero.
