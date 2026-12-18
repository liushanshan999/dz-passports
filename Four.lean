import Mathlib.Data.Rat.Lemmas
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Numerical core of four.md.  The input profile, triple bounds, and
   coordinate contributions to the energy are geometric/combinatorial
   hypotheses; the reduction from moment equations is not formalized. -/
namespace DZ.Four

def gap (a d z m q : ℚ) : ℚ :=
  a*(2*a+1)*d - 2*a*z - (4*a+3)*m + q

theorem energy (t u v z s : ℚ) (hu : u ≤ t) (hv : v ≤ t)
    (hs : s ≤ u+v-2*z) : 3*s ≤ 6*(t-z) := by
  linarith

theorem even_three (a x q : ℚ) (ha : 3 ≤ a) (hq : 3*(a+1+x^2) ≤ q) :
    0 < gap a 3 (3*x) 3 q := by
  unfold gap
  nlinarith [sq_nonneg (x-a), sq_nonneg (a-3)]

theorem four_lost (a z q : ℚ) (ha : 2 ≤ a) (hz : z ≤ 4*(a-1)) (hq : 0 ≤ q) :
    0 < gap a 4 z 2 q := by
  unfold gap
  nlinarith

theorem even_many (a d z q : ℚ) (ha : 3 ≤ a) (hd : 5 ≤ d)
    (hz : z ≤ 4*(a-1)) (hq : 0 ≤ q) : 0 < gap a d z 3 q := by
  have h : 0 ≤ a*(2*a+1) := by nlinarith
  unfold gap
  nlinarith [mul_nonneg h (sub_nonneg.mpr hd), sq_nonneg (a-3)]

theorem odd_three (a x q : ℚ) (ha : 4 ≤ a ∨ (a = 2 ∧ x = 2))
    (hq : 3*(a+1+x^2) ≤ q) : 0 < gap a 1 x 2 q := by
  unfold gap
  rcases ha with ha | ⟨rfl, rfl⟩
  · nlinarith [sq_nonneg (3*x-a), sq_nonneg (a-4)]
  · linarith

theorem odd_meeting (a x y q : ℚ) (ha : 2 ≤ a)
    (hq : 3*(a+1+x^2+y^2) ≤ q) : 0 < gap a 2 (x+2*y) 2 q := by
  unfold gap
  nlinarith [sq_nonneg (3*x-a), sq_nonneg (3*y-2*a), sq_nonneg (a-2)]

theorem odd_disjoint (a x y q : ℚ) (ha : 2 ≤ a)
    (hq : 6*(x^2+y^2) ≤ q) : 0 < gap a 2 (2*x+2*y) 1 q := by
  unfold gap
  nlinarith [sq_nonneg (3*x-a), sq_nonneg (3*y-a), sq_nonneg (a-2)]

theorem odd_one (a z q : ℚ) (ha : 2 ≤ a) (hz : z ≤ 3*a-2)
    (hq : 3*(a+1) ≤ q) : 0 < gap a 3 z 2 q := by
  unfold gap
  nlinarith

theorem cubic_zero (z q : ℚ)
    (h : (z ≤ 4 ∧ 0 ≤ q) ∨ (z ≤ 5 ∧ 6 ≤ q) ∨ (z = 8 ∧ q = 30)) :
    0 < gap 2 4 z 2 q := by
  unfold gap
  rcases h with ⟨_, _⟩ | ⟨_, _⟩ | ⟨_, _⟩ <;> linarith

theorem even_min (a t u : ℚ) (ha : 3 ≤ a) (ht : t ≤ a-1)
    (hu : u ≤ a+1+a*(a-1)) :
    0 < a*(2*a+1)*(3*a-4) - 8*a*t - 6*u + 3*(4*a+3) := by
  nlinarith [mul_nonneg (sq_nonneg (a-3)) (sub_nonneg.mpr ha), sq_nonneg (a-3)]

theorem odd_min (a t u : ℚ) (ha : 2 ≤ a) (ht : t ≤ a/2)
    (hu : u ≤ a+1+a^2/2) :
    0 < a*(2*a+1)*(3*a-2) - 8*a*t - 6*u + 2*(4*a+3) := by
  nlinarith [mul_nonneg (sq_nonneg a) (sub_nonneg.mpr ha)]

#print axioms DZ.Four.energy
#print axioms DZ.Four.even_three
#print axioms DZ.Four.four_lost
#print axioms DZ.Four.even_many
#print axioms DZ.Four.odd_three
#print axioms DZ.Four.odd_meeting
#print axioms DZ.Four.odd_disjoint
#print axioms DZ.Four.odd_one
#print axioms DZ.Four.cubic_zero
#print axioms DZ.Four.even_min
#print axioms DZ.Four.odd_min

end DZ.Four
