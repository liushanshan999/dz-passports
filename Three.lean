import Mathlib.Algebra.CharP.Defs
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/- The three folded coefficients from three.md, Section 2.
   The geometric reduction to these coefficients is not an input theorem here. -/
namespace DZ.Three

variable {K : Type*} [Field K]

def a1 (x t : K) : K := -(2*x - t*x/(x+1))
def a2 (x t : K) : K := x*(2*x-1) - t*x*(x-1)/((x+1)*(x+2))
def a3 (x t : K) : K :=
  -(2*x*(2*x-1)*(x-1)/3 - t*x*(x-1)*(x-2)/((x+1)*(x+2)*(x+3)))

theorem incompatible (x t : K) (hx : x ≠ 0) (h1 : x+1 ≠ 0)
    (h2 : x+2 ≠ 0) (h3 : x+3 ≠ 0) (ho : 2*x+1 ≠ 0)
    (htwo : (2 : K) ≠ 0) (hthree : (3 : K) ≠ 0)
    (h : a2 x t = a1 x t) : a3 x t ≠ a1 x t := by
  have id2 : (a2 x t - a1 x t) * ((x+1)*(x+2)) =
      x*(2*x+1)*((x+1)*(x+2)-t) := by
    unfold a2 a1
    field_simp
    ring
  rw [h, sub_self, zero_mul] at id2
  have he := (mul_eq_zero.mp id2.symm).resolve_left (mul_ne_zero hx ho)
  have ht := sub_eq_zero.mp he
  subst t
  have id3 : (a3 x ((x+1)*(x+2)) - a1 x ((x+1)*(x+2))) * (3*(x+3)) =
      -(2*x^2*(x+1)*(2*x+1)) := by
    unfold a3 a1
    have hx12 := mul_ne_zero h1 h2
    have hx123 := mul_ne_zero hx12 h3
    have cancel : ∀ a b : K, b ≠ 0 → ∀ c : K, a / b * (b*c) = a*c := by
      intro a b hb c
      rw [← mul_assoc, div_mul_cancel₀ _ hb]
    apply mul_right_cancel₀ hx12
    rw [mul_assoc _ (3*(x+3)) _, sub_mul, neg_mul, sub_mul, neg_mul, sub_mul,
        show 3*(x+3)*((x+1)*(x+2)) = 3*((x+1)*(x+2)*(x+3)) by ring]
    rw [cancel _ 3 hthree, mul_comm (3 : K) ((x+1)*(x+2)*(x+3)),
        cancel _ _ hx123, show (x+1)*(x+2)*(x+3)*3 =
          (x+1)*((x+2)*(x+3)*3) by ring, cancel _ _ h1]
    ring
  intro heq
  rw [heq, sub_self, zero_mul] at id3
  exact (neg_ne_zero.mpr (mul_ne_zero (mul_ne_zero
    (mul_ne_zero htwo (pow_ne_zero 2 hx)) h1) ho)) id3.symm

theorem folded_obstruction {e p : ℕ} [CharP K p] (he : 5 ≤ e)
    (hp : 3*e-2 < p) (t : K) (h : a2 (e : K) t = a1 (e : K) t) :
    a3 (e : K) t ≠ a1 (e : K) t := by
  have nz (n : ℕ) (hn : 0 < n) (hnp : n < p) : (n : K) ≠ 0 := by
    rw [Ne, CharP.cast_eq_zero_iff K p]
    exact fun hd => (not_le_of_gt hnp) (Nat.le_of_dvd hn hd)
  apply incompatible _ _ (nz e (by omega) (by omega)) _ _ _ _ _ _ h
  · simpa using nz (e+1) (by omega) (by omega)
  · simpa using nz (e+2) (by omega) (by omega)
  · simpa using nz (e+3) (by omega) (by omega)
  · simpa using nz (2*e+1) (by omega) (by omega)
  · simpa using nz 2 (by omega) (by omega)
  · simpa using nz 3 (by omega) (by omega)

#print axioms DZ.Three.incompatible
#print axioms DZ.Three.folded_obstruction

end DZ.Three
