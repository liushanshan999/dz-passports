# Cyclic residue counts and Davenport-Zannier passports

How many configurations realize a prescribed list of residues when
the poles come in cyclic orbits? The main [proof draft](character.md)
compares two rotation characters by grouping colliding poles. A
second thread studies [marked polynomial pairs](family.md): in degree
twelve there are 25 pairs, and a [Pell equation](pell.md) predicts
exactly when the total marking character vanishes in the family.

## Research status

AI-assisted research notes, 2026-12-18. No priority claim or independent
full proof certification. See [proof audit](proof-audit.md),
[research log](research-log.md), [literature boundary](sources.md)
and [Lean record](lean-verification.md).

**Main result of the current proof draft.** Fix $e\ge3$, $r\ge1$
and nonzero coefficients $a_i$ in an algebraically closed field.
Let $M_e(a)$ count labelled projective solutions of
```math
  \sum_{i=1}^r a_i x_i^{ej-1}=0\quad (1\le j<r)
```
with the $x_i^e$ nonzero and pairwise distinct. In characteristic
zero or $p>er-2$, the proposed bound is
```math
    M_e(a)\ge\prod_{j=1}^{r-1}((e-1)j-1)>0.
```
The [character comparison](character.md) expresses it as a positive
sum over partitions using counts of a different rotation character.
In `character.md` the subscript denotes the character, so its $M_1$
is the $M_e(a)$ above. For $r\ge3$ [equality](sharpness.md) occurs exactly for
$e=6,\ r\in\{3,4\}$ and a single phase coset. This is not a formula
for the minimum in every length.

For $p=ek+1$ prime and prime-field residues, phase averaging gives
the prescribed-type implication for $2\le r\le p-2k$, including
all small conductors $er-1<p$. The configurations are geometric,
not necessarily rational over the prime field. This is a range of
[BWZ Problem 3.2](https://arxiv.org/abs/0801.1418), not a solution
for arbitrary conductor and order. Complex existence was known;
see [sources 6-8](sources.md) for the distinction.

| Question | Argument | Evidence and remaining limit |
|:--|:--|:--|
| Why is the count positive? | [Changing character](character.md) | [Primitive tests](character.json), [phase averages](average.json), [Lean core](Character.lean); geometry not formalized |
| When is the bound sharp? | [Cyclotomic rank and equality](sharpness.md) | [Gcds, ranks and minors](sharpness.json), [elimination](Sharpness.lean); priority of converse not established |
| Can a minimizer vary continuously? | [Strict specialization](rigidity.md) | [Projection loss checks](transfer.json); rigidity is necessary, not sufficient |
| Why 25 objects and even flips? | [Trees and groups](family.md), [distance recursion](residue-norm.md), [Pell criterion](pell.md) | [Six projections](verification.json), [Pell arithmetic](Pell.lean); general arithmetic base group unknown |
| Which primes and inertia cycles? | [Clusters](inertia.md), [integer relations](support.md) | [Local checks](local.json), [Smith forms](support.json); general proof not formalized |
| What is the cyclic count? | [Moment equations and recursion](rotation.md) | [457 partition comparisons and 121 ideal degrees](rotation.json); general lifting argument under review |
| Which lists minimize at small length? | [Three labels](three.md), [four labels](four.md) | [Cubic check](cutoff.json), [four-label check](four.json), [Three](Three.lean), [Four](Four.lean); algebraic cores only in Lean |
| How large is the normalized count? | [Explicit range](positivity.md), [Fourier test](fourier.md), [weak gap](weak-gap.md), [moving cutoff](moving-cutoff.md) | [Interval certificate](fourier.json), [translation identity](cutoff.json); no longer needed for existence |
| Which monotonicity and effective bounds hold? | [Cycle inequalities](cycles.md), [explicit stability](explicit.md) | [Sequence lemma](Cycles.lean), [three-line checks](explicit.json); restricted ranges |
| How small is the minimum? | [Relative formula](saddle.md), [stability](extremal.md) | [242,367 multisets](extremal.json); uniform analytic proof draft |
| Beyond prime-field lists? | [Additive balls](growth.md), [transfer](transfer.md), [short-list correction](lines.md) | [Projection and gap checks](transfer.json); exploratory extension, not independently verified |
| Why a harmonic correction? | [Outliers](outliers.md), [marked sampling](sampling-gap.md) | [Mixed checks](outlier.json), [sampling factors](sampling.json), [harmonic identity](Harmonic.lean); limits not formalized |

For $e\ge3$, count labelled projective solutions with distinct,
nonzero $e$-th powers, over the algebraic closure. In characteristic
zero or $p>4e-2$, the four-label argument gives the unique minimizing
type up to phases, permutation and common scaling: $(1,1,1,1)$
for even $e$, $(1,1,-1,-1)$ for odd $e$. At $e=3$ its
minimum is 32, whereas three labels give three tied types with count 6.

In the split prime-field model, the analytic drafts give
$(e/r)\log(M_e/G_{r-1})=-\rho/2+o(1)$ for $e,r\to\infty$,
where $\rho$ is the proportion of resonant pairs and
$G_{r-1}=\prod_{j=1}^{r-1}(ej-1)$. The all-order existence proof
uses none of these asymptotic estimates.

## Reproducibility

From the repository root, with `uv` installed, run the three main
checks and the polynomial-pair computation as follows. The first
invocation may download Python and dependencies.

```sh
uv run --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B character_check.py
uv run --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B average_check.py
uv run --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B sharpness_check.py
uv run --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B verify.py
```

See [Lean verification](lean-verification.md) for separate instructions
and the exact scope of the formal statements.

<details>
<summary>All Python checks, from the parent of a clone named dz-passports, with packages cached</summary>

```powershell
uv run --offline --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B dz-passports/rotation_check.py
uv run --offline --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B dz-passports/character_check.py
uv run --offline --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B dz-passports/average_check.py
uv run --offline --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B dz-passports/sharpness_check.py
uv run --offline --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B dz-passports/fourier_check.py
uv run --offline --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B dz-passports/verify.py
uv run --offline --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B dz-passports/local_check.py
uv run --offline --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B dz-passports/support_check.py
uv run --offline --python 3.13 python -B dz-passports/extremal_check.py
uv run --offline --python 3.13 python -B dz-passports/cutoff_check.py
uv run --offline --python 3.13 --with sympy==1.14.0 --with python-flint==0.9.0 python -B dz-passports/four_check.py
uv run --offline --python 3.13 python -B dz-passports/transfer_check.py
uv run --offline --python 3.13 python -B dz-passports/explicit_check.py
uv run --offline --python 3.13 python -B dz-passports/outlier_check.py
uv run --offline --python 3.13 python -B dz-passports/sampling_check.py
```

Run [rotation_check.py](rotation_check.py) before
[fourier_check.py](fourier_check.py) and [extremal_check.py](extremal_check.py);
run [verify.py](verify.py) before [local_check.py](local_check.py).
[support_check.py](support_check.py), [cutoff_check.py](cutoff_check.py),
[four_check.py](four_check.py) and [transfer_check.py](transfer_check.py)
are independent of those generated records. Each run writes its own
JSON file. Assertions must be enabled.

</details>

## License

No reuse license has been selected for this research snapshot.
