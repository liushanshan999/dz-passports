import Mathlib.Data.Rat.Lemmas
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- The coefficient sequence for the size-dependent lower weights in cycles.md.
   The correspondence between geometric counts and cycle sums is not encoded. -/
namespace DZ.Cycles

theorem positive (a d t : ℚ) (ha : 0 < a) (ha1 : a ≤ 1)
    (hd : 0 ≤ d) (hd1 : d < a^2)
    (ht : a*d/4 ≤ t) (ht1 : t ≤ a*d)
    (start : 0 < a^3 - 3*a*d + 2*t)
    (f s : ℕ → ℚ)
    (h0 : f 0 = 1) (h1 : f 1 = a) (h2 : 2*f 2 = a^2-d)
    (h3 : 6*f 3 = a^3-3*a*d+2*t)
    (hs0 : s 0 = 1) (hs : ∀ n, s (n+1) = s n + f (n+1))
    (rec : ∀ n : ℕ, ((n : ℚ)+4)*f (n+4) =
      a*f (n+3) - d*f (n+2) + t*f (n+1) + a*d/4*s n) :
    ∀ n, 0 < f n := by
  have da : d ≤ 1 := by nlinarith
  have t_le : t ≤ a := ht1.trans (by nlinarith)
  have ad : 0 ≤ a*d := mul_nonneg ha.le hd
  have bound (n : ℕ) : 0 < s n ∧ 0 < f (n+1) ∧ 0 < f (n+2) ∧ 0 < f (n+3) ∧
      4*f (n+2) ≤ a*s (n+1) ∧ 4*f (n+3) ≤ a*s (n+2) := by
    induction n with
    | zero =>
      have p2 : 0 < f 2 := by linarith
      have a3 : a^3 ≤ a := by nlinarith [mul_nonneg (sq_nonneg a) (sub_nonneg.mpr ha1)]
      refine ⟨by linarith, by simpa only [h1], p2, by linarith, ?_, ?_⟩
      · rw [hs 0, hs0, h1]
        nlinarith
      · rw [hs 1, hs 0, hs0, h1]
        nlinarith [mul_pos ha p2]
    | succ n ih =>
      obtain ⟨ps, p1, p2, p3, b2, b3⟩ := ih
      have ps' : 0 < s (n+1) := by rw [hs]; positivity
      have eq := rec n
      have low : 0 < ((n : ℚ)+4)*f (n+4) := by
        rw [hs n] at b2
        linarith [mul_pos ha p3, mul_le_mul_of_nonneg_left b2 hd,
          mul_le_mul_of_nonneg_right ht p1.le]
      have p4 : 0 < f (n+4) := pos_of_mul_pos_right low (by positivity)
      refine ⟨ps', p2, p3, p4, b3, ?_⟩
      change 4*f (n+4) ≤ a*s (n+3)
      rw [hs (n+2), hs (n+1), hs n]
      have small : a*d/4 ≤ a := by linarith
      linarith [mul_nonneg (Nat.cast_nonneg (α := ℚ) n) p4.le, mul_nonneg hd p2.le,
        mul_pos ha p2, mul_le_mul_of_nonneg_right small ps.le,
        mul_le_mul_of_nonneg_right t_le p1.le]
  intro n
  cases n with
  | zero => rw [h0]; decide
  | succ n => exact (bound n).2.1

theorem half_start (a d : ℚ) (ha : 0 < a) (hd : d < a^2/2) :
    0 < a^3-3*a*d+2*(a*d/2) := by
  linarith [mul_lt_mul_of_pos_left hd ha]

theorem full_start (a d : ℚ) (ha : 0 < a) (hd : d < a^2) :
    0 < a^3-3*a*d+2*(a*d) := by
  linarith [mul_lt_mul_of_pos_left hd ha]

#print axioms DZ.Cycles.positive
#print axioms DZ.Cycles.half_start
#print axioms DZ.Cycles.full_start

end DZ.Cycles
