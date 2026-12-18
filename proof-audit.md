# Proof audit: cyclic counts

## Character comparison

The central result is now [the character argument](character.md).
It gives a uniform **positive lower bound**, not just a sufficiently
large order assertion. The argument uses the outer degree, a
one-parameter degeneration and a finite coefficient calculation.
It does not depend on the analytic estimates below, on a published
complex count, or on knowing the numbers of ordinary inner solutions.

* The nonzero-pole partial fractions divide by at most $r$;
  central integration and any smaller leading order at infinity use
  $ej-l$ with $j<r$. No division by the full conductor in the
  residue field occurs. The central scale has exponent $e|C|-l$,
  not $e|C|-1$; only one scale is chosen per free orbit.
* The most sensitive outstanding review is the regularity of the
  simultaneous residue-sum equations at a collision, the argument
  excluding further clusters, and the exhaustiveness of the Hensel
  parametrization. The proof gives those steps explicitly; the
  computations below do not certify them in arbitrary dimension.
* [Primitive checks](character.json) cover 542 list cases and
  1,918 character-pair comparisons. Among 78 saturated ideal
  computations, 47 use $l>1$ and 14 are empty. Another 210
  comparisons use signed integer block inputs, not geometric counts.
  [Nonprimitive checks](average.json) include 136 averaged counts
  on 92 list cases and 66 direct twisted ideals. In 88 comparisons
  the untwisted count is different. The continuation at
  $e=3,p=7,r=4,l=2$ gives $-12$ for four ones; the associated
  equations are not a finite transverse intersection.
* [Equality](sharpness.md) is conditional on the character formula.
  The cyclotomic rank calculation itself does not use it.
  [Checks](sharpness.json) include symbolic identities, 48 pairs
  of integer minors, 2,863 positive-characteristic gcd degrees and
  439 rank checks. They test the Schur complement in the corrected
  monic basis. The proof uses no inverse of $3m+1$.
* [Rigidity](rigidity.md) uses containment of phase **relations**
  and the positive partition formula. It does not infer strictness
  from mere componentwise inequalities of block **counts**.
  The interpolation and finite-exception arguments are written
  proofs, not part of the Lean files.

## Earlier analytic approach

The path expansion in `moving-cutoff.md`, Sections 5--8, supplies the
missing terminal estimate for a translated state. If a terminal near state
has cutoff $K<M$, then
```math
|x|+V\ge \frac1{2K}.
```
This yields an exponential factor $\exp(-c r/K^2)$, while the averaged
frequency path measure contributes at most
$\exp(CrK^{-80})$. Dyadic summation therefore makes all noncentral
cutoff layers negligible after choosing the absolute $K_0$ large enough.
The $K=M$ layer is controlled by the positive empty path and the
frequency average.

The proof audit also checked the following algebraic identities and
finite computations:

- the cycle formula and Gamma representation agree in 457 enumerated cases;
- 121 saturated moment ideals agree with the closed count;
- the Fourier certificate at $(p,e)=(8404993,2048)$ gives
  $\beta<0.1$ with 96-bit interval arithmetic;
- [the formal record](lean-verification.md) lists 29 checked statements
  in seven files. This is not formal verification of any full paper.

## Small lengths

The two moment curves in [three.md](three.md) give a direct degree
calculation. The comparison uses $z\le e-2$ only for $e\ge4$.
The cubic difference support needs $p\ne2,7$; $p>3e-2$ suffices.
[cutoff_check.py](cutoff_check.py) checks 101,643 normalized cubic
lists at 36 primes and 111 rational evaluations of the truncated
translation identity on five inputs.

[four.md](four.md) uses both the exact partition formula and a
separate one-level degeneration. At the two-pair boundary the merged
residue ratio has degree $3e-1$ and the three matching corrections
combine as $2(2e-1)+3e-(3e-1)=4e-1$. The direct argument shares
the local residue and Hensel principles with the general recursion,
but not its partition inversion. It is not an independent review.
The normalized energy is a sum over nonzero cosets **plus** the
zero coordinate with weight $1/e$. Dropping this coordinate would
lose the $3e$ gain in several comparisons.

[four.json](four.json) records 322,482 normalized lists, including
319,364 over quadratic extensions, 24,795 direct phase sums and
four independently computed ideal degrees in characteristic 11:
32, 42, 48 and 80. Only the latter four are direct geometric checks
in this record. Counts from different scripts overlap and must not
be added as if they were distinct tests.

## Analytic and transfer arguments

The [relative estimate](saddle.md) needs an $o(1)$ error in the log.
Its signed interpolation changes monomers and negative blocks together;
the deletion error is $O((m+1)/(er))$ with $m$ deleted labels.
The second interpolation costs $O(M^2/(ep)+rM^2/p^2)$, not the
possibly large uniform logarithmic background. At the centre the
Gaussian integral must retain $\sqrt{2\pi}$. The proof uses
strict convexity only on a box after bounding every stationary point.

The [stability proof](extremal.md) needs an error $o(1/(er))$
when just one pair is lost. The large-length branch uses the
common central interval, the influence of a changed label, and
convex combinations of the two endpoint envelopes. An unrestricted
coordinatewise maximum would not give the required bound. The
[integer comparison](extremal.json) gives 437 strict cases and two
cubic ties among 439 parameter triples, not an estimate of the threshold.

[transfer.json](transfer.json) records 38 difference-ball growth
steps, 7,812 nonvanishing projections of 336 four-label lists
(6,687 strict decreases), and eight short-list examples. The two
predicted limits are $7/4$ and $11/7$ rather than $3/2$.
The counts in the examples are exact; the displayed logarithms are
floating-point diagnostics, not proofs of limits.

The strengthened projection test gives 802 tight positive lower
bounds for the loss and 4,127 strict decreases with no new pair.
[Explicit stability](explicit.json) has 785 lists at 70 parameter
choices, including 60 single-pair losses, 305 nonzero line backgrounds
and 160 second differences. [Outlier checks](outlier.json) cover
207 mixed cases, 1,830 harmonic identities and 33 diagnostic comparisons.
[Sampling checks](sampling.json) verify 112 exact one- and two-mark
identities, including 78 nonzero separate-block contributions.
These analytic estimates are separate from the new existence proof.

## Remaining blockers

1. [growth.md](growth.md) supplies an alternative moment proof. Check
   the generated-field hypothesis and the uniform deficit distribution
   separately from the older prime-field determinant approach.
2. The geometric collision recursion in `rotation.md` is not independently
   formalized. Its finite checks do not prove the all-parameter statement.
3. The earlier analytic positivity threshold has been superseded for
   existence. The asymptotic estimate itself still requires growing $e$.
4. The [complex-domain literature](sources.md) already contains
   arbitrary resonance counts and complex existence. The novelty of
   the proposed positive-characteristic results is unresolved.
5. The direct four-label proof still calls for a review of the
   normalization and the two-pair boundary. The formal inequalities
   assume the combinatorial profiles and coordinate contributions.
6. [transfer.md](transfer.md) and [lines.md](lines.md) are exploratory.
   Verify the pencil specialization, the direction of the lift inequality,
   and the collision-of-exponents resultant estimate independently.
   The arbitrary-coefficient result concerns moment equations, not
   logarithmic deformation data for residues outside the prime field.

## Audit conclusion

There is a written proof of existence and the equality cases under
the indicated hypotheses, and separate analytic drafts on the size
of the count. None has received an independent full proof review.
The first excluded auxiliary exponent and the actual all-length
minimum remain distinct problems.
