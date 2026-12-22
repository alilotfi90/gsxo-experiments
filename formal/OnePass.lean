module

public import Solve
import Mathlib.Algebra.BigOperators.Intervals

/-!
# A single projection with fixed previous columns

Take the columns as given, without an orthogonality assumption. All the operations
in the projection are exact. These identities describe the dependence of a step
on the Gram matrix when the columns come from a previous computation.
-/

namespace Papers.GSXO.V10
@[expose] public section
noncomputable section
open Finset
open scoped RealInnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem modified_prefix (q : Col E) (a : E) (k : ℕ) (i : ℕ) (hi : i ≤ k) :
    (modified (exactOps E) q a i).w =
      a - ∑ j ∈ range i, (modified (exactOps E) q a k).r j • q j := by
  induction k generalizing i with
  | zero =>
    have h : i = 0 := by omega
    subst i
    simp [modified]
  | succ k ih =>
    let p := modified (exactOps E) q a k
    let s := modified (exactOps E) q a (k+1)
    have hr : ∀ j < k, s.r j = p.r j := by
      intro j hj
      simp only [s, p, modified, ite_eq_right (ne_of_lt hj)]
    have hs : ∀ t ≤ k, (∑ j ∈ range t, s.r j • q j) = ∑ j ∈ range t, p.r j • q j := by
      intro t ht
      refine sum_congr rfl fun j hj => ?_
      rw [hr j (lt_of_lt_of_le (mem_range.mp hj) ht)]
    by_cases h : i = k+1
    · subst i
      have hw : s.w = p.w - s.r k • q k := by
        simp only [s, p, modified, ite_true]
        rfl
      change s.w = a - ∑ j ∈ range (k+1), s.r j • q j
      rw [hw, sum_range_succ, hs k le_rfl, ← sub_sub]
      exact congrArg (· - s.r k • q k) (ih k le_rfl)
    · rw [hs i (by omega)]
      exact ih i (by omega)

theorem modified_at (q : Col E) (a : E) (k : ℕ) (i : ℕ) (hi : i < k) :
    (modified (exactOps E) q a k).r i = ⟪q i, (modified (exactOps E) q a i).w⟫ := by
  induction k with
  | zero => omega
  | succ k ih =>
    rw [modified]
    by_cases h : i = k
    · subst i
      simp only [ite_true]
      rfl
    · simp only [ite_eq_right h]
      exact ih (by omega)

/-- The triangular system for MGS has a unit diagonal and strictly lower part
taken from the Gram matrix. -/
theorem mgs_coefficient (q : Col E) (a : E) (k : ℕ) (i : ℕ) (hi : i < k) :
    let r := (modified (exactOps E) q a k).r
    r i = ⟪q i, a⟫ - ∑ j ∈ range i, ⟪q i, q j⟫ * r j := by
  dsimp only
  rw [modified_at q a k i hi, modified_prefix q a k i hi.le,
    inner_sub_right, inner_sum]
  simp only [real_inner_smul_right, mul_comm]

theorem mgs_remaining (q : Col E) (a : E) (k : ℕ) (i : ℕ) (hi : i < k) :
    let p := modified (exactOps E) q a k
    ⟪q i, p.w⟫ = p.r i - ∑ j ∈ Ico i k, ⟪q i, q j⟫ * p.r j := by
  let r := (modified (exactOps E) q a k).r
  let f := fun j => ⟪q i, q j⟫ * r j
  have hs : ⟪q i, ∑ j ∈ range k, r j • q j⟫ = ∑ j ∈ range k, f j := by
    rw [inner_sum]
    exact sum_congr rfl fun j _ => by rw [real_inner_smul_right, mul_comm]
  change ⟪q i, (modified (exactOps E) q a k).w⟫ = r i - ∑ j ∈ Ico i k, f j
  rw [modified_prefix q a k k le_rfl, inner_sub_right, hs,
    ← sum_range_add_sum_Ico f hi.le, ← sub_sub]
  exact congrArg (· - ∑ j ∈ Ico i k, f j) (mgs_coefficient q a k i hi).symm

theorem corrected_remaining (q : Col E) (a : E) (k : ℕ) (r : Col ℝ)
    (h : ∀ i < k, ∑ j ∈ range k, ⟪q i, q j⟫ * r j = ⟪q i, a⟫)
    (i : ℕ) (hi : i < k) :
    ⟪q i, a - projection (exactOps E) q r k⟫ = 0 := by
  change ⟪q i, a - acc (0 : E) (· + ·) (fun j => r j • q j) k⟫ = 0
  rw [acc_sum, inner_sub_right, inner_sum, sub_eq_zero, ← h i hi]
  exact sum_congr rfl fun j _ => by rw [real_inner_smul_right, mul_comm]

end
end
end Papers.GSXO.V10
