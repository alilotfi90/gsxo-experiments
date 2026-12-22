module

public import Factor
public import Mathlib.LinearAlgebra.LinearIndependent.Lemmas
import Mathlib.Tactic.Ring

/-!
# Exact QR with an upper bidiagonal R

Index j in this file corresponds to column j+1 of the paper.
-/

namespace Papers.GSXO.V10
@[expose] public section
noncomputable section
open Finset
open scoped RealInnerProductSpace

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {u : Col E} {n k : ℕ}

def bidiag (u : Col E) (ρ : ℝ) : Col E
  | 0 => u 0
  | j+1 => u (j+1) - ρ • u j

def upper (ρ : ℝ) (i j : ℕ) : ℝ :=
  if i = j then 1 else if i+1 = j then -ρ else 0

theorem orth_span {S : Set E} {y : E} (x : E)
    (hx : ∀ z ∈ S, ⟪x, z⟫ = 0) (hy : y ∈ Submodule.span ℝ S) :
    ⟪x, y⟫ = 0 := by
  induction hy using Submodule.span_induction with
  | mem z hz => exact hx z hz
  | zero => exact inner_zero_right _
  | add a b _ _ ha hb => rw [inner_add_right, ha, hb, add_zero]
  | smul r a _ ha => rw [real_inner_smul_right, ha, mul_zero]

theorem on_unit (hu : ON u n) {i : ℕ} (hi : i < n) : ‖u i‖ = 1 := by
  have h := hu i hi i hi
  rw [real_inner_self_eq_norm_sq, ite_eq_left rfl] at h
  rw [← Real.sqrt_sq (norm_nonneg _), h, Real.sqrt_one]

theorem later_inner (hu : ON u n) (ρ : ℝ) {j : ℕ} (hk : k < n) (hj : j ≤ k) :
    ⟪u k, bidiag u ρ j⟫ = if k = j then 1 else 0 := by
  cases j with
  | zero => exact hu k hk 0 (by omega)
  | succ j =>
    rw [bidiag, inner_sub_right, real_inner_smul_right, hu k hk (j+1) (by omega),
      hu k hk j (by omega), ite_eq_right (show k ≠ j by omega), mul_zero, sub_zero]

theorem bidiag_independent (hu : ON u n) (ρ : ℝ) :
    LinearIndependent ℝ (fun i : Fin n => bidiag u ρ i.val) := by
  induction n with
  | zero => exact linearIndependent_empty_type
  | succ n ih =>
    rw [linearIndependent_finSucc']
    constructor
    · exact ih (fun i hi j hj => hu i (by omega) j (by omega))
    · intro hmem
      have ho : ⟪u n, bidiag u ρ n⟫ = 0 := by
        apply orth_span (u n) _ hmem
        rintro _ ⟨i, rfl⟩
        change ⟪u n, bidiag u ρ i.val⟫ = 0
        rw [later_inner hu ρ (by omega) i.isLt.le, ite_eq_right (ne_of_gt i.isLt)]
      rw [later_inner hu ρ (by omega) le_rfl, ite_eq_left rfl] at ho
      exact one_ne_zero ho

theorem bidiag_norm (hu : ON u n) (ρ : ℝ) (hk : k+1 < n) :
    ‖bidiag u ρ (k+1)‖ = Real.sqrt (1+ρ^2) := by
  rw [← Real.sqrt_sq (norm_nonneg _), bidiag, norm_sub_sq_real, real_inner_smul_right,
    hu (k+1) hk k (by omega), ite_eq_right (by omega), norm_smul, Real.norm_eq_abs,
    on_unit hu hk, on_unit hu (show k < n by omega), mul_one, sq_abs]
  congr 1
  ring

theorem bidiag_coeff (hu : ON u n) (ρ : ℝ) (hk : k < n) (i : ℕ) (hi : i < k) :
    ⟪u i, bidiag u ρ k⟫ = upper ρ i k := by
  cases k with
  | zero => omega
  | succ k =>
    rw [bidiag, inner_sub_right, real_inner_smul_right,
      hu i (by omega) (k+1) hk, hu i (by omega) k (by omega)]
    by_cases h : i = k
    · subst i
      simp [upper]
    · simp [upper, h, ne_of_lt hi]

theorem bidiag_step (alg : Method) (hu : ON u n) (ρ : ℝ) (hk : k < n)
    {q : Col E} (hq : ∀ i < k, q i = u i) :
    (nextColumn alg q (bidiag u ρ k) k).w = u k ∧
    ∀ i < k, (nextColumn alg q (bidiag u ρ k) k).r i = upper ρ i k := by
  have hon : ON q k := by
    intro i hi j hj
    rw [hq i hi, hq j hj, hu i (by omega) j (by omega)]
  obtain ⟨hw, hr⟩ := exact_column alg hon (bidiag u ρ k)
  refine ⟨?_, ?_⟩
  · rw [hw]
    have hs : proj q (bidiag u ρ k) k =
        ∑ i ∈ range k, upper ρ i k • u i := by
      refine sum_congr rfl fun i hi => ?_
      rw [hq i (mem_range.mp hi), bidiag_coeff hu ρ hk i (mem_range.mp hi)]
    rw [hs]
    cases k with
    | zero => simp [bidiag]
    | succ k =>
      rw [sum_eq_single_of_mem k (mem_range.mpr (Nat.lt_succ_self k))]
      · simp [upper, bidiag]
      · intro i hi hne
        have hi' := mem_range.mp hi
        simp [upper, hne, ne_of_lt hi']
  · intro i hi
    rw [hr i hi, hq i hi, bidiag_coeff hu ρ hk i hi]

/-- The actual exact-arithmetic outputs Q, W and R in the original order. -/
theorem bidiag_factors (alg : Method) (hu : ON u n) (ρ : ℝ)
    (k : ℕ) (hk : k ≤ n) (j : ℕ) (hj : j < k) :
    let p := qr alg (bidiag u ρ) k
    p.q j = u j ∧ p.w j = u j ∧ ∀ i, p.r i j = upper ρ i j := by
  induction k generalizing j with
  | zero => omega
  | succ k ih =>
    rw [qr_succ]
    have h : k < n := hk
    have hq : ∀ i < k, (qr alg (bidiag u ρ) k).q i = u i :=
      fun i hi => (ih h.le i hi).1
    obtain ⟨hw, hr⟩ := bidiag_step alg hu ρ h hq
    by_cases hjk : j = k
    · subst j
      simp only [extend, ite_true, hw, on_unit hu h, inv_one, one_smul, true_and]
      intro i
      split
      next hi => exact hr i hi
      next hi =>
        have hne : i+1 ≠ k := by omega
        simp [upper, hne]
    · simp only [extend, ite_eq_right hjk]
      exact ih h.le j (by omega)

theorem forward_ratio (alg : Method) (hu : ON u n) (ρ : ℝ) (hk : k+1 < n) :
    ‖bidiag u ρ (k+1)‖ / ‖(qr alg (bidiag u ρ) n).w (k+1)‖ =
      Real.sqrt (1+ρ^2) := by
  rw [bidiag_norm hu ρ hk, (bidiag_factors alg hu ρ n le_rfl _ hk).2.1,
    on_unit hu hk, div_one]

end
end
end Papers.GSXO.V10
