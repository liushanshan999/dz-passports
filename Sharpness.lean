import Mathlib.Algebra.CharP.Defs
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/- The elimination after the two Schur entries in sharpness.md, (3).
   No determinant or rank theorem is assumed as a Lean axiom. -/
namespace DZ.Sharpness

variable {K : Type*} [Field K]

def f (m n : K) := n + 4*(2*m+1)
def g (m n : K) := (3*m+1)*n + 4*m*(2*m+1)
def j (m n : K) := (2*m-1)*(m-1)*n + 12*(2*m+1)

theorem obstruction (m n : K)
    (h4 : (4 : K) ≠ 0) (hp : 2*m+1 ≠ 0) (hs : m+1 ≠ 0)
    (h2 : m-2 ≠ 0) (h3 : m-3 ≠ 0)
    (ha : f m n * g m n = 0) (hb : (4*m+1)*j m n = 0) :
    4*m+1 = 0 := by
  by_contra h
  have hj := (mul_eq_zero.mp hb).resolve_left h
  rcases mul_eq_zero.mp ha with hf | hg
  · have eq : j m n - (2*m-1)*(m-1)*f m n = -(4*(m-2)*(2*m+1)^2) := by
      unfold j f
      ring
    rw [hj, hf, mul_zero, sub_zero] at eq
    exact (neg_ne_zero.mpr (mul_ne_zero (mul_ne_zero h4 h2) (pow_ne_zero 2 hp))) eq.symm
  · have eq : (3*m+1)*j m n - (2*m-1)*(m-1)*g m n =
        -(4*(m-3)*(m+1)*(2*m+1)^2) := by
      unfold j g
      ring
    rw [hj, hg, mul_zero, mul_zero, sub_zero] at eq
    exact (neg_ne_zero.mpr (mul_ne_zero (mul_ne_zero (mul_ne_zero h4 h3) hs)
      (pow_ne_zero 2 hp))) eq.symm

theorem exceptional_prime {m p : ℕ} [CharP K p] (hm : 4 ≤ m) (hp : 3*m < p)
    (n : K) (ha : f (m : K) n * g (m : K) n = 0)
    (hb : (4*(m : K)+1)*j (m : K) n = 0) : p = 4*m+1 := by
  have nz (a : ℕ) (lo : 0 < a) (hi : a < p) : (a : K) ≠ 0 := by
    rw [Ne, CharP.cast_eq_zero_iff K p]
    exact fun hd => (not_le_of_gt hi) (Nat.le_of_dvd lo hd)
  have he : 4*(m : K)+1 = 0 := by
    apply obstruction _ n _ _ _ _ _ ha hb
    · simpa using nz 4 (by omega) (by omega)
    · simpa using nz (2*m+1) (by omega) (by omega)
    · simpa using nz (m+1) (by omega) (by omega)
    · simpa [Nat.cast_sub (show 2 ≤ m by omega)] using nz (m-2) (by omega) (by omega)
    · simpa [Nat.cast_sub (show 3 ≤ m by omega)] using nz (m-3) (by omega) (by omega)
  have hd : p ∣ 4*m+1 := (CharP.cast_eq_zero_iff K p _).mp (by simpa using he)
  obtain ⟨d, eq⟩ := hd
  have ht : d < 2 := by
    by_contra! h
    have := Nat.mul_le_mul_left p h
    omega
  have hd : d = 0 ∨ d = 1 := by omega
  rcases hd with rfl | rfl <;> simp at eq
  omega

#print axioms DZ.Sharpness.obstruction
#print axioms DZ.Sharpness.exceptional_prime

end DZ.Sharpness
