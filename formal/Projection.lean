module

public import Solve

/-!
# Specifications for a single column

For arbitrary vectors, MGS uses a different argument in each inner product.
The first lemma proves exactly when that distinction disappears.
-/

namespace Papers.GSXO.V10
@[expose] public section
noncomputable section
open Finset
open scoped RealInnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {q : Col E} {k : ℕ}

def proj (q : Col E) (a : E) (k : ℕ) := ∑ i ∈ range k, ⟪q i, a⟫ • q i

theorem proj_inner (hq : ON q k) (a : E) {i t : ℕ} (hi : i < k) (ht : t ≤ k) :
    ⟪q i, proj q a t⟫ = if i < t then ⟪q i, a⟫ else 0 := by
  unfold proj
  rw [inner_sum]
  split
  next h =>
    rw [sum_eq_single_of_mem i (mem_range.mpr h)]
    · rw [real_inner_smul_right, hq i hi i hi]
      simp
    · intro b hb hbi
      rw [real_inner_smul_right, hq i hi b (lt_of_lt_of_le (mem_range.mp hb) ht),
        ite_eq_right (Ne.symm hbi), mul_zero]
  next h =>
    refine sum_eq_zero fun b hb => ?_
    have bt := mem_range.mp hb
    rw [real_inner_smul_right, hq i hi b (by omega), ite_eq_right (by omega), mul_zero]

theorem modified_column (hq : ON q k) (a : E) (t : ℕ) (ht : t ≤ k) :
    (modified (exactOps E) q a t).w = a - proj q a t ∧
    ∀ i < t, (modified (exactOps E) q a t).r i = ⟪q i, a⟫ := by
  induction t with
  | zero => simp [modified, proj]
  | succ t ih =>
    have h : t < k := ht
    obtain ⟨hw, hr⟩ := ih h.le
    have hc : ⟪q t, (modified (exactOps E) q a t).w⟫ = ⟪q t, a⟫ := by
      rw [hw, inner_sub_right, proj_inner hq a h h.le]
      simp
    rw [modified]
    constructor
    · change (modified (exactOps E) q a t).w -
        ⟪q t, (modified (exactOps E) q a t).w⟫ • q t = _
      rw [hc, hw, sub_sub, proj, proj, sum_range_succ]
    · intro i hi
      by_cases hit : i = t
      · subst i
        simp only [ite_true]
        exact hc
      · simp only [ite_eq_right hit]
        exact hr i (by omega)

def nextColumn (alg : Method) (q : Col E) (a : E) (k : ℕ) : Step ℝ E :=
  if k = 0 then ⟨fun _ => 0, a⟩ else step (exactOps E) alg q a k

theorem projection_sum (a : E) (r : Col ℝ) (hr : ∀ i < k, r i = ⟪q i, a⟫) :
    projection (exactOps E) q r k = proj q a k := by
  change acc (0 : E) (· + ·) (fun i => r i • q i) k = _
  rw [acc_sum]
  exact sum_congr rfl fun i hi => by rw [hr i (mem_range.mp hi)]

theorem exact_column (alg : Method) (hq : ON q k) (a : E) :
    (nextColumn alg q a k).w = a - proj q a k ∧
    ∀ i < k, (nextColumn alg q a k).r i = ⟪q i, a⟫ := by
  unfold nextColumn
  split
  next h => subst k; simp [proj]
  next =>
    cases alg with
    | mgs => exact modified_column hq a k le_rfl
    | cgs =>
      exact ⟨congrArg (a - ·) (projection_sum a _ (fun _ _ => rfl)), fun _ _ => rfl⟩
    | gsxo =>
      have hr := solve_identity hq (fun i => ⟪q i, a⟫)
      exact ⟨congrArg (a - ·) (projection_sum a _ hr), hr⟩

theorem exact_orthogonal (alg : Method) (hq : ON q k) (a : E)
    (i : ℕ) (hi : i < k) :
    ⟪q i, (nextColumn alg q a k).w⟫ = 0 := by
  rw [(exact_column alg hq a).1, inner_sub_right, proj_inner hq a hi le_rfl,
    ite_eq_left hi, sub_self]

theorem normal_equations (hq : ON q k) (a : E) (i : ℕ) (hi : i < k) :
    ∑ j ∈ range k, ⟪q i, q j⟫ * (nextColumn .gsxo q a k).r j = ⟪q i, a⟫ := by
  rw [sum_eq_single_of_mem i (mem_range.mpr hi)]
  · rw [hq i hi i hi, (exact_column .gsxo hq a).2 i hi]
    simp
  · intro b hb hbi
    rw [hq i hi b (mem_range.mp hb), ite_eq_right (Ne.symm hbi), zero_mul]

end
end
end Papers.GSXO.V10
