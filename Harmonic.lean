import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Data.Rat.Lemmas
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

open Finset

namespace DZ.Harmonic

private lemma disjoint (n b k : ℕ) :
    n.choose k * (n-k).choose b = n.choose b * (n-b).choose k := by
  by_cases h : k+b ≤ n
  · have h1 := Nat.choose_mul h (show k ≤ k+b by omega)
    have h2 := Nat.choose_mul h (show b ≤ k+b by omega)
    rw [Nat.add_sub_cancel_left, Nat.choose_symm_add] at h1
    rw [Nat.add_sub_cancel_right] at h2
    exact h1.symm.trans h2
  · by_cases hk : n < k
    · simp [Nat.choose_eq_zero_of_lt hk, Nat.choose_eq_zero_of_lt (show n-b < k by omega)]
    by_cases hb : n < b
    · simp [Nat.choose_eq_zero_of_lt hb, Nat.choose_eq_zero_of_lt (show n-k < b by omega)]
    rw [Nat.choose_eq_zero_of_lt (show n-k < b by omega),
      Nat.choose_eq_zero_of_lt (show n-b < k by omega)]
    simp

private lemma factor (r k b : ℕ) (hk : k < r) (hb : b < r) :
    ((r-(k+1)).choose b : ℚ) / ((r.choose (b+1) : ℚ) * (b+1)) =
    ((r-1-b).choose k : ℚ) / ((r.choose (k+1) : ℚ) * (k+1)) := by
  have ck : (r.choose (k+1) : ℚ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hk).ne'
  have cb : (r.choose (b+1) : ℚ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hb).ne'
  rw [div_eq_div_iff (by positivity) (by positivity)]
  norm_cast
  cases r with
  | zero => omega
  | succ n =>
    rw [Nat.succ_sub_succ, Nat.succ_sub_one, ← Nat.succ_mul_choose_eq,
        ← Nat.succ_mul_choose_eq, ← mul_assoc, mul_comm _ n.succ, mul_assoc,
        mul_comm ((n-k).choose b), disjoint]
    ac_rfl

private lemma column (r k : ℕ) :
    (∑ b ∈ range r, (r-1-b).choose k) = r.choose (k+1) := by
  rw [sum_range_reflect (fun i => i.choose k)]
  induction r with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, Nat.choose_succ_succ, ih, add_comm]

def mass (r k : ℕ) : ℚ :=
  ∑ b ∈ range r, (1 - ((r-k).choose (b+1) : ℚ) / r.choose (b+1)) / (b+1)

theorem step {r k : ℕ} (hk : k < r) :
    mass r (k+1) - mass r k = 1 / (k+1 : ℚ) := by
  unfold mass
  rw [← sum_sub_distrib]
  trans ∑ b ∈ range r, ((r-1-b).choose k : ℚ) / ((r.choose (k+1) : ℚ)*(k+1))
  · apply sum_congr rfl
    intro b hb
    rw [← factor r k b hk (mem_range.mp hb)]
    rw [show r-k = (r-(k+1))+1 by omega, Nat.choose_succ_succ', Nat.cast_add]
    rw [div_mul_eq_div_div]
    ring
  · have ck : (r.choose (k+1) : ℚ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos hk).ne'
    simp only [div_eq_mul_inv]
    rw [← Finset.sum_mul, ← Nat.cast_sum, column]
    field_simp

theorem identity {r k : ℕ} (h : k ≤ r) :
    mass r k = ∑ j ∈ range k, 1 / (j+1 : ℚ) := by
  induction k with
  | zero =>
    simp only [mass, Nat.sub_zero, range_zero, sum_empty]
    apply sum_eq_zero
    intro b hb
    have cb : (r.choose (b+1) : ℚ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos (mem_range.mp hb)).ne'
    simp [div_self cb]
  | succ k ih =>
    rw [sum_range_succ, ← ih (by omega)]
    linarith [step (show k < r by omega)]

#print axioms DZ.Harmonic.step
#print axioms DZ.Harmonic.identity

end DZ.Harmonic
