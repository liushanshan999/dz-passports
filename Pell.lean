import Mathlib.Algebra.GCDMonoid.Nat
import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Data.Rat.Lemmas
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/- The input to norm_iff is the square-class identity, not the analytic
   construction of the norm. No assumption on a Galois group is needed. -/
namespace DZ

def magnitude (m : ℕ) : ℕ :=
  if m % 2 = 0 then 2 * (m+1) * (2*m+5) else (m+1) * (2*m+3)

def representative (m : ℕ) : ℚ :=
  if (m+1) / 2 % 2 = 0 then (magnitude m : ℚ) else -(magnitude m : ℚ)

def PellIndex (m : ℕ) : Prop :=
  ∃ x y : ℕ, m+1 = x^2 ∧ y^2 = 2*x^2+1

lemma square_mod_four (x : ℕ) : x^2 % 4 = 0 ∨ x^2 % 4 = 1 := by
  rw [Nat.pow_mod]
  have h : x % 4 = 0 ∨ x % 4 = 1 ∨ x % 4 = 2 ∨ x % 4 = 3 := by omega
  rcases h with h | h | h | h <;> rw [h] <;> decide

lemma pell_residue {m : ℕ} (h : PellIndex m) : m % 4 = 3 := by
  obtain ⟨x, y, hx, hy⟩ := h
  have h₁ := square_mod_four x
  have h₂ := square_mod_four y
  omega

lemma magnitude_iff (m : ℕ) : IsSquare (magnitude m) ↔ PellIndex m := by
  constructor
  · rintro ⟨z, hz⟩
    rw [← sq] at hz
    unfold magnitude at hz
    split at hz
    · have he : (2 * (m+1) * (2*m+5)) % 4 = 2 := by
        obtain ⟨u, hu⟩ : ∃ u : ℕ, m = 2*u := ⟨m/2, by omega⟩
        rw [hu, show 2*(2*u+1)*(2*(2*u)+5) = 4*(4*u^2+7*u+2)+2 by ring]
        omega
      have := square_mod_four z
      omega
    · have hcop : Nat.Coprime (m+1) (2*m+3) := by
        rw [show 2*m+3 = 1+(m+1)+(m+1) by ring]
        rw [Nat.coprime_add_self_right, Nat.coprime_add_self_right]
        simp [Nat.Coprime]
      have hg : IsUnit (gcd (m+1) (2*m+3)) := by
        change IsUnit (Nat.gcd (m+1) (2*m+3))
        rw [hcop.gcd_eq_one]
        exact isUnit_one
      obtain ⟨x, hx⟩ := exists_eq_pow_of_mul_eq_pow hg hz
      rw [mul_comm] at hz
      rw [gcd_comm] at hg
      obtain ⟨y, hy⟩ := exists_eq_pow_of_mul_eq_pow hg hz
      exact ⟨x, y, hx, by omega⟩
  · intro hp
    have hm := pell_residue hp
    obtain ⟨x, y, hx, hy⟩ := hp
    have h₂ : 2*m+3 = y^2 := by omega
    unfold magnitude
    rw [if_neg (by omega : ¬m % 2 = 0), hx, h₂]
    exact ⟨x*y, by ring⟩

theorem representative_iff (m : ℕ) : IsSquare (representative m) ↔ PellIndex m := by
  unfold representative
  split
  · rw [Rat.isSquare_natCast_iff, magnitude_iff]
  · constructor
    · rintro ⟨q, hq⟩
      have hn : 0 < magnitude m := by unfold magnitude; split <;> positivity
      have hn' : (0 : ℚ) < magnitude m := by exact_mod_cast hn
      nlinarith [sq_nonneg q]
    · intro hp
      have := pell_residue hp
      omega

theorem norm_iff {m : ℕ} {d t : ℚ} (ht : t ≠ 0)
    (h : d = representative m * t^2) : IsSquare d ↔ PellIndex m := by
  rw [← representative_iff, h]
  constructor
  · rintro ⟨z, hz⟩
    refine ⟨z/t, ?_⟩
    rw [div_mul_div_comm, ← hz, sq, mul_div_cancel_right₀ _ (mul_ne_zero ht ht)]
  · rintro ⟨z, hz⟩
    exact ⟨z*t, by rw [hz]; ring⟩

theorem pell_unbounded (bound : ℕ) : ∃ m ≥ bound, PellIndex m := by
  induction bound with
  | zero => exact ⟨3, by decide, 2, 3, by decide, by decide⟩
  | succ b ih =>
    obtain ⟨m, hm, x, y, hx, hy⟩ := ih
    have hlt : m+1 < (3*x+2*y)^2 := by
      nlinarith [Nat.zero_le (x*y)]
    refine ⟨(3*x+2*y)^2-1, by omega, 3*x+2*y, 4*x+3*y, by omega, ?_⟩
    nlinarith

#print axioms DZ.magnitude_iff
#print axioms DZ.representative_iff
#print axioms DZ.norm_iff
#print axioms DZ.pell_unbounded

end DZ
