# Lean verification

### Reproduce from a clone

Use Lean 4.22.0 via `elan`, Git and a separate Mathlib checkout.
Starting in the repository root, with a free sibling path `dz-mathlib`:

```sh
git clone https://github.com/leanprover-community/mathlib4.git ../dz-mathlib
git -C ../dz-mathlib checkout --detach 79e94a093aff4a60fb1b1f92d9681e407124c2ca
cd ../dz-mathlib
lake exe cache get
lake env lean ../dz-passports/Character.lean
```

Use the actual clone name in the last path. Repeat the last command
for each of the other six files in the table. They import Mathlib,
not each other.

### Original run record

2026-12-18, Lean 4.22.0, local Mathlib cache. These historical
commands used a workspace-specific launcher not included in the
repository. Each exited with code 0.

```powershell
python -B .tooling/as-formal/run.py lean ../../../dz-passports/Pell.lean
python -B .tooling/as-formal/run.py lean ../../../dz-passports/Three.lean
python -B .tooling/as-formal/run.py lean ../../../dz-passports/Four.lean
python -B .tooling/as-formal/run.py lean ../../../dz-passports/Harmonic.lean
python -B .tooling/as-formal/run.py lean ../../../dz-passports/Cycles.lean
python -B .tooling/as-formal/run.py lean ../../../dz-passports/Character.lean
python -B .tooling/as-formal/run.py lean ../../../dz-passports/Sharpness.lean
```

Of 29 `#print axioms` outputs, 28 have the suffix
`depends on axioms: [propext, Classical.choice, Quot.sound]`;
`DZ.Character.insert_mass` has `[propext, Quot.sound]`.
No `sorryAx` or additional axiom appeared in the successful runs.

| File | Statements printed | Scope |
|:--|:--|:--|
| [Pell.lean](Pell.lean) | `DZ.magnitude_iff`, `DZ.representative_iff`, `DZ.norm_iff`, `DZ.pell_unbounded` | Square classes given the norm identity, and unbounded Pell indices |
| [Three.lean](Three.lean) | `DZ.Three.incompatible`, `DZ.Three.folded_obstruction` | Three folded coefficients, $e\ge5,\ p>3e-2$ in the characteristic specialization |
| [Four.lean](Four.lean) | `DZ.Four.energy`, `DZ.Four.even_three`, `DZ.Four.four_lost`, `DZ.Four.even_many`, `DZ.Four.odd_three`, `DZ.Four.odd_meeting`, `DZ.Four.odd_disjoint`, `DZ.Four.odd_one`, `DZ.Four.cubic_zero`, `DZ.Four.even_min`, `DZ.Four.odd_min` | Rational inequalities conditional on the triple bounds, profile and energy inputs |
| [Harmonic.lean](Harmonic.lean) | `DZ.Harmonic.step`, `DZ.Harmonic.identity` | Exact harmonic sum of sampling probabilities |
| [Cycles.lean](Cycles.lean) | `DZ.Cycles.positive`, `DZ.Cycles.half_start`, `DZ.Cycles.full_start` | Positivity of the coefficient recurrence under the stated endpoint inequalities |
| [Character.lean](Character.lean) | `DZ.Character.slot_cancel`, `DZ.Character.insert_mass`, `DZ.Character.compose`, `DZ.Character.weight_pos`, `DZ.Character.lower_bound` | Marked-slot cancellation given symmetry, insertion on lists of sizes, bound given a finite partition sum containing the singleton partition |
| [Sharpness.lean](Sharpness.lean) | `DZ.Sharpness.obstruction`, `DZ.Sharpness.exceptional_prime` | Elimination from the two numerator equations in the Schur complement, including the positive-characteristic implication |

The geometric degree computations, norm identity, classification of
profiles, Fourier integrals and uniform limits are not encoded here.
In particular the Hensel degeneration, its identification with the
partition recursion, phase averaging, and derivation of the matrix
entries are outside Lean. The full existence and equality theorems
are not formal verification claims.
