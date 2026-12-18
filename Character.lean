import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Data.Fintype.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/- Algebra of the change of character. Geometric fibre counts, the
   degeneration and regrouping of the partition sum are not axioms here. -/
namespace DZ.Character

open Finset

-- Coefficients of (P - t P') P^(m-1): mark one of m identical slots.
theorem slot_cancel {m : ℕ} (i : Fin m)
    (terms : Finset (Fin m → ℕ)) (w : (Fin m → ℕ) → ℤ)
    (mass : ∀ b ∈ terms, ∑ j, b j = m)
    (symm : ∀ (j : Fin m), ∑ b ∈ terms, (1 - (b i : ℤ)) * w b =
                              ∑ b ∈ terms, (1 - (b j : ℤ)) * w b) :
    ∑ b ∈ terms, (1 - (b i : ℤ)) * w b = 0 := by
  have zero : ∑ j : Fin m, ∑ b ∈ terms, (1 - (b j : ℤ)) * w b = 0 := by
    rw [sum_comm]
    refine sum_eq_zero fun b hb => ?_
    rw [← sum_mul, sum_sub_distrib, sum_const, card_univ, Fintype.card_fin,
        nsmul_eq_mul, mul_one, ← Nat.cast_sum, mass b hb, sub_self, zero_mul]
  simp_rw [← symm] at zero
  rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at zero
  have hm : (m : ℤ) ≠ 0 := by exact_mod_cast (Nat.zero_le i.val |>.trans_lt i.isLt).ne'
  exact (mul_eq_zero.mp zero).resolve_left hm

def weight (e l : ℤ) (n : ℕ) : ℤ :=
  ∏ j ∈ range n, (e * ((j : ℤ) + 1) - l)

-- Each position in this list is a distinct block, even at equal sizes.
def joins (e l : ℤ) (f : List ℕ → ℤ) : List ℕ → ℤ
  | [] => 0
  | b :: bs => (e * b - l) * f ((b+1) :: bs) +
      joins e l (fun t => f (b :: t)) bs

def step (e l u : ℤ) (f : List ℕ → ℤ) (bs : List ℕ) : ℤ :=
  (l * bs.length - u) * f (1 :: bs) + joins e l f bs

def collect (e l u : ℤ) : ℕ → (List ℕ → ℤ) → ℤ
  | 0, f => f [1]
  | n+1, f => collect e l u n (step e l u f)

private lemma joined (e l : ℤ) (bs : List ℕ) (g : ℕ → ℤ) :
    joins e l (fun t => g t.sum) bs =
      (e * bs.sum - l * bs.length) * g (bs.sum + 1) := by
  induction bs generalizing g with
  | nil => simp [joins]
  | cons b bs ih =>
    rw [joins]
    simp only [List.sum_cons]
    rw [ih (fun n => g (b+n)), List.length_cons,
        show b + 1 + bs.sum = b + (bs.sum + 1) by omega,
        show b + bs.sum + 1 = b + (bs.sum + 1) by omega]
    push_cast
    ring

theorem insert_mass (e l u : ℤ) (g : ℕ → ℤ) (bs : List ℕ) :
    step e l u (fun t => g t.sum) bs =
      (e * bs.sum - u) * g (bs.sum + 1) := by
  rw [step, joined, List.sum_cons, add_comm 1 bs.sum]
  ring

theorem compose (e l u : ℤ) (n : ℕ) (g : ℕ → ℤ) :
    collect e l u n (fun bs => g bs.sum) = weight e u n * g (n+1) := by
  induction n generalizing g with
  | zero => simp [collect, weight]
  | succ n ih =>
    rw [collect, show step e l u (fun bs => g bs.sum) =
        (fun bs => (e * bs.sum - u) * g (bs.sum + 1)) from
        funext (insert_mass e l u g),
        ih (fun k => (e * k - u) * g (k+1))]
    unfold weight
    rw [prod_range_succ, Nat.cast_succ, mul_assoc]

theorem weight_pos {l u : ℤ} (hu : 0 < u) (hl : u < l) (n : ℕ) :
    0 < weight l u n := by
  refine prod_pos fun j _ => ?_
  have h : 0 ≤ l * (j : ℤ) :=
    mul_nonneg (by omega) (by exact_mod_cast Nat.zero_le j)
  linarith

-- The lower bound only needs the singleton partition to be present.
theorem lower_bound {α : Type*} [DecidableEq α] {l u : ℤ} (hu : 0 < u) (hl : u < l)
    (s : Finset α) (parts : Finset (Finset (Finset α)))
    (M : Finset α → ℤ) (nonneg : ∀ b, 0 ≤ M b)
    (single : ∀ i, M {i} = 1)
    (present : s.image (fun i => ({i} : Finset α)) ∈ parts) :
    0 < weight l u (s.card-1) ∧
    weight l u (s.card-1) ≤
      ∑ pi ∈ parts, weight l u (pi.card-1) * ∏ b ∈ pi, M b := by
  refine ⟨weight_pos hu hl _, ?_⟩
  have h := single_le_sum
    (f := fun pi : Finset (Finset α) => weight l u (pi.card-1) * ∏ b ∈ pi, M b)
    (fun pi _ => mul_nonneg (weight_pos hu hl _).le
      (prod_nonneg (fun b _ => nonneg b))) present
  have inj : Function.Injective (fun i : α => ({i} : Finset α)) := by
    intro x y hxy
    simpa using hxy
  dsimp only at h
  rw [card_image_of_injective _ inj, prod_image inj.injOn] at h
  simpa [single] using h

#print axioms DZ.Character.slot_cancel
#print axioms DZ.Character.insert_mass
#print axioms DZ.Character.compose
#print axioms DZ.Character.weight_pos
#print axioms DZ.Character.lower_bound

end DZ.Character
