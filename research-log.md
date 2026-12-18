# Research log

## 2026-12-18

The two-triple DZ family led to a residue-counting question. The
enumeration and marked norm are in [family.md](family.md) and
[pell.md](pell.md). The unbounded Pell sequence is not an unbounded
sequence of proved symmetric arithmetic base groups.

### Results and evidence

* [Changing the rotation character](character.md) replaces the
  large-order existence strategy. The shared noncentral collision
  weights give one fractional power for all primitive characters;
  averaging independent twists then removes the auxiliary coprimality
  restriction. The result covers every order $e\ge3$ and every
  length in characteristic zero or $p>er-2$; for $p=ek+1$ it
  gives prescribed prime-field types up to $r=p-2k$.
  [Primitive checks](character.json) and [twisted checks](average.json)
  distinguish geometric ideal computations from integer evaluations.
  Continuing the formula blindly can give negative auxiliary counts.
* [Equality and the cyclotomic obstruction](sharpness.md) use two
  entries of a Schur complement in a monic orthogonal basis. For
  $r\ge3$ the only equality types are one coset at $e=6$,
  $r=3,4$. [Symbolic checks and finite fields](sharpness.json)
  support the computation. This does not settle the actual minimum
  when the bound is strict.
* [Strict loss and rigidity](rigidity.md) treat inclusion of actual
  relations. Their [four-label tests](transfer.json) include strict
  loss without a new pair. [Cycle monotonicity](cycles.md) treats
  a different question about independent coordinates in a restricted
  range.
* [Effective estimates](explicit.md), [outliers](outliers.md) and
  [marked sampling](sampling-gap.md) give quantitative refinements;
  the [effective](explicit.json), [mixed](outlier.json) and
  [marked-block](sampling.json) tests have different scopes.
* The [moving cutoff](moving-cutoff.md) follows the translated
  argument. Using a fixed cutoff would not justify a uniform tail
  estimate when some Fourier frequencies approach modulus one.
  [The relative formula](saddle.md) keeps the common background,
  and [stability](extremal.md) compares differences at single-pair
  resolution. These are internal analytic proofs for review.
* [Length three](three.md) includes three minimizing cubic types.
  The prime-field difference-set exclusion is already covered by
  Hanson and Petridis. [Length four](four.md) uses the zero coordinate
  and selected nonzero cosets of a convolution difference to control
  the triple terms. A second derivation checks the two-pair correction.
  [Finite checks](four.json) and [Lean](lean-verification.md) have
  different scopes.
* [Additive balls](growth.md) give a shorter candidate moment proof.
  The proper-ratio expansion is already in Cochrane and Cipra.
  [Projection and lifting](transfer.md) compare counts over several
  fields, and [prime lines](lines.md) explain why an unchanged
  relative gap for arbitrary coefficients would be too strong.
  [The checks](transfer.json) do not establish these uniform extensions.
* Updated the [source comparison](sources.md). BWZ type equivalence
  and common scaling of a list are distinct. Complex existence in the
  relevant family was known; do not present it as a new application.

### Next decision

Prioritize a full review of [the degeneration](character.md),
especially in small characteristic allowed by the individual
exponent test. An independent derivation of the same count would
be more informative than further sampling of the partition formula.
Beyond the first excluded auxiliary exponent, distinguish a negative
formal coefficient from an actual empty fibre. For the minimum,
the next finite search can be confined to maximal relation patterns.
The evidence levels and limitations are in [proof-audit.md](proof-audit.md).
