module

public import Kernel
public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith

/-!
# Inner-product Cholesky on the Gram matrix of an orthonormal family

No identity matrix is substituted in the program. Its entries are computed from
the columns, and the statements below prove that the actual loops see unit pivots.
-/

namespace Papers.GSXO.V10
@[expose] public section
noncomputable section

open Finset
open scoped RealInnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

def exactOps (E : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] : Ops ℝ E :=
  ⟨0, (· + ·), (· - ·), (· * ·), (· / ·), Real.sqrt, inner ℝ, 0,
   (· + ·), (· - ·), (· • ·), fun v d => d⁻¹ • v⟩

def ON (q : Col E) (k : ℕ) : Prop :=
  ∀ i < k, ∀ j < k, ⟪q i, q j⟫ = if i = j then (1 : ℝ) else 0

theorem acc_sum {T : Type} [AddCommMonoid T] (f : ℕ → T) (k : ℕ) :
    acc 0 (· + ·) f k = ∑ i ∈ range k, f i := by
  induction k with
  | zero => simp [acc]
  | succ k ih => rw [acc, ih, sum_range_succ]

theorem prod_zero (x y : Col ℝ) (k : ℕ) (hz : ∀ i < k, x i = 0) :
    prod (exactOps E) x y k = 0 := by
  change acc 0 (· + ·) (fun i => x i * y i) k = _
  rw [acc_sum]
  exact sum_eq_zero fun i hi => by rw [hz i (mem_range.mp hi), zero_mul]

variable {k : ℕ} {q : Col E}

theorem gram_identity (hq : ON q k) {i j : ℕ} (hi : i < k) (hj : j < k) :
    gram (exactOps E) q i j = if i = j then 1 else 0 := by
  unfold gram
  split
  · exact hq i hi j hj
  · change ⟪q j, q i⟫ = _
    rw [real_inner_comm, hq i hi j hj]

def lower (q : Col E) := chol (exactOps E) (gram (exactOps E) q)

/-- Entrywise result after t columns, including the entries below the diagonal. -/
theorem cholesky_identity (hq : ON q k) (t : ℕ) (ht : t ≤ k)
    (i j : ℕ) (hi : i < k) (hj : j < t) :
    lower q t i j = if i = j then 1 else 0 := by
  induction t generalizing i j with
  | zero => omega
  | succ t ih =>
    have h : t < k := ht
    have z : ∀ b < t, lower q t t b = 0 := by
      intro b hb
      rw [ih h.le t b h hb, ite_eq_right (by omega)]
    have d : prod (exactOps E) (lower q t t) (lower q t t) t = 0 :=
      prod_zero _ _ _ z
    unfold lower at *
    rw [chol]
    by_cases hjt : j = t
    · subst j
      simp only [d, gram_identity hq h h, gram_identity hq hi h]
      by_cases hit : i = t
      · subst i
        simp [exactOps]
      · by_cases hti : t < i
        · have zero : ∀ b < t, chol (exactOps E) (gram (exactOps E) q) t i b = 0 := by
            intro b hb
            rw [ih h.le i b hi hb, ite_eq_right (by omega)]
          rw [ite_eq_right hit, ite_eq_left hti, prod_zero (E := E) _ _ t zero]
          simp [hit, exactOps]
        · simp [hit, hti, exactOps]
    · simp only [ite_eq_right hjt]
      exact ih h.le i j hi (by omega)

theorem cholesky_pivots (hq : ON q k) {t : ℕ} (ht : t < k) :
    gram (exactOps E) q t t -
      prod (exactOps E) (lower q t t) (lower q t t) t = 1 ∧
      lower q k t t = 1 := by
  have z : ∀ i < t, lower q t t i = 0 := by
    intro i hi
    rw [cholesky_identity hq t ht.le t i ht hi, ite_eq_right (by omega)]
  rw [gram_identity hq ht ht, prod_zero (E := E) _ _ t z,
    cholesky_identity hq k le_rfl t t ht ht]
  simp

theorem forward_identity (hq : ON q k) (s : Col ℝ) (t : ℕ) (ht : t ≤ k)
    (i : ℕ) (hi : i < t) :
    forward (exactOps E) (lower q k) s t i = s i := by
  induction t with
  | zero => omega
  | succ t ih =>
    have h : t < k := ht
    have z : ∀ b < t, lower q k t b = 0 := by
      intro b hb
      rw [cholesky_identity hq k le_rfl t b h (by omega), ite_eq_right (by omega)]
    rw [forward]
    by_cases hit : i = t
    · subst i
      simp only [prod_zero (E := E) _ _ t z, (cholesky_pivots hq h).2]
      simp [exactOps]
    · simp only [ite_eq_right hit]
      exact ih h.le (by omega)

theorem backward_identity (hq : ON q k) (y : Col ℝ) (t : ℕ) (ht : t ≤ k)
    (i : ℕ) (hi : k - t ≤ i) (hik : i < k) :
    backward (exactOps E) (lower q k) y k t i = y i := by
  induction t with
  | zero => omega
  | succ t ih =>
    rw [backward]
    by_cases hit : i = k - (t+1)
    · have z : ∀ b < t, lower q k (i+1+b) i = 0 := by
        intro b hb
        rw [cholesky_identity hq k le_rfl (i+1+b) i (by omega) hik, ite_eq_right (by omega)]
      simp only [← hit, prod_zero (E := E) _ _ t z, (cholesky_pivots hq hik).2]
      simp [exactOps]
    · simp only [ite_eq_right hit]
      exact ih (by omega) (by omega)

theorem solve_identity (hq : ON q k) (s : Col ℝ) (i : ℕ) (hi : i < k) :
    solve (exactOps E) (gram (exactOps E) q) s k i = s i := by
  change backward (exactOps E) (lower q k)
    (forward (exactOps E) (lower q k) s k) k k i = s i
  rw [backward_identity hq _ k le_rfl i (by omega) hi, forward_identity hq _ k le_rfl i hi]

end
end
end Papers.GSXO.V10
