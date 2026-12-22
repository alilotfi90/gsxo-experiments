module

public import Solve
public import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Tactic.Abel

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

namespace Papers.GSXO.V10
public section
open Matrix
open scoped Matrix

variable {m k : ℕ}

/-- The computed coefficients and update can have nonzero residuals. Their contributions
are separated from the last column of the Gram matrix before normalization. -/
theorem mgs_computed_identity (Q : Matrix (Fin m) (Fin (k+1)) ℝ)
    (a w : Fin m → ℝ) (r : Fin (k+1) → ℝ) (ρ : ℝ) :
    let G := Qᵀ * Q
    let L := Matrix.of fun i j ↦ if j < i then G i j else 0
    let B := 1 + L - G
    let e := Pi.single (Fin.last k) (1 : ℝ)
    let g := Qᵀ *ᵥ a - (1 + L) *ᵥ r
    let f := w - (a - Q *ᵥ r)
    Qᵀ *ᵥ w = (-ρ) • (B *ᵥ e) + B *ᵥ (r + ρ • e) + g + Qᵀ *ᵥ f := by
  dsimp only
  simp only [mulVec_add, mulVec_sub, mulVec_smul, sub_mulVec, mulVec_mulVec, neg_smul]
  abel

/-- Above the diagonal the leading term is ρ times the inner product with the last column. -/
theorem mgs_last_contribution (Q : Matrix (Fin m) (Fin (k+1)) ℝ)
    (ρ : ℝ) (i : Fin (k+1)) (hi : i < Fin.last k) :
    let G := Qᵀ * Q
    let L := Matrix.of fun i j ↦ if j < i then G i j else 0
    let B := 1 + L - G
    let e := Pi.single (Fin.last k) (1 : ℝ)
    ((-ρ) • (B *ᵥ e)) i = ρ * (Q.col i ⬝ᵥ Q.col (Fin.last k)) := by
  dsimp only
  rw [mulVec_single_one, Pi.smul_apply, smul_eq_mul]
  change -ρ * ((1 : Matrix _ _ ℝ) i (Fin.last k) +
    (if Fin.last k < i then (Qᵀ * Q) i (Fin.last k) else 0) -
    (Qᵀ * Q) i (Fin.last k)) = _
  rw [one_apply_ne hi.ne, ite_eq_right (not_lt.mpr hi.le), add_zero, zero_sub, neg_mul_neg]
  rfl

end
end Papers.GSXO.V10
