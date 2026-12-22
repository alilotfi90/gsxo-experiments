module

public import Bidiagonal
import Mathlib.Data.Fin.Rev
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
# Reversal and the norm of the last vector

In this file there are n+1 columns, indexed 0 through n.  The new final
column is u 0.  Its exact projection is characterized by inner products,
without identifying exact U with a computed floating-point basis.
-/

namespace Papers.GSXO.V10
@[expose] public section
noncomputable section
open Finset
open scoped RealInnerProductSpace

variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {u : Col E} {n : ℕ}

def reverseB (u : Col E) (ρ : ℝ) (n i : ℕ) := bidiag u ρ (n-i)

def witness (u : Col E) (ρ : ℝ) (n : ℕ) :=
  ∑ i ∈ range (n+1), ρ^i • u i

def squares (ρ : ℝ) (n : ℕ) := ∑ i ∈ range (n+1), (ρ^i)^2

theorem reverse_independent (hu : ON u (n+1)) (ρ : ℝ) :
    LinearIndependent ℝ (fun i : Fin (n+1) => reverseB u ρ n i.val) := by
  have hp := (bidiag_independent hu ρ).comp Fin.revPerm Fin.revPerm.injective
  have h : (fun i : Fin (n+1) => reverseB u ρ n i.val) =
      (fun i : Fin (n+1) => bidiag u ρ i.val) ∘ Fin.revPerm := by
    funext i
    change bidiag u ρ (n-i.val) = bidiag u ρ i.rev.val
    congr 1
    simp [Fin.rev]
  rw [h]
  exact hp

theorem squares_pos (ρ : ℝ) (n : ℕ) : 0 < squares ρ n := by
  refine sum_pos' (fun _ _ => sq_nonneg _) ⟨0, mem_range.mpr (by omega), ?_⟩
  simp

theorem witness_inner (hu : ON u (n+1)) (ρ : ℝ) {i : ℕ} (hi : i ≤ n) :
    ⟪witness u ρ n, u i⟫ = ρ^i := by
  rw [witness, sum_inner, sum_eq_single_of_mem i (mem_range.mpr (by omega))]
  · rw [real_inner_smul_left, hu i (by omega) i (by omega)]
    simp
  · intro b hb hbi
    rw [real_inner_smul_left, hu b (mem_range.mp hb) i (by omega), ite_eq_right hbi,
      mul_zero]

theorem witness_orthogonal (hu : ON u (n+1)) (ρ : ℝ) (j : ℕ) (hj : j < n) :
    ⟪witness u ρ n, reverseB u ρ n j⟫ = 0 := by
  have he : n-j = (n-j-1)+1 := by omega
  rw [reverseB, he, bidiag, inner_sub_right, real_inner_smul_right,
    witness_inner hu ρ (by omega), witness_inner hu ρ (by omega), pow_succ, mul_comm, sub_self]

theorem witness_dot (u : Col E) (ρ c : ℝ) (n : ℕ) (v : E)
    (hv : ∀ i ≤ n, ⟪v, u i⟫ = ρ^i * c) :
    ⟪v, witness u ρ n⟫ = squares ρ n * c := by
  rw [witness, inner_sum, squares, sum_mul]
  refine sum_congr rfl fun i hi => ?_
  have hi' := mem_range.mp hi
  rw [real_inner_smul_right, hv i (by omega)]
  ring

theorem witness_sq (hu : ON u (n+1)) (ρ : ℝ) :
    ‖witness u ρ n‖^2 = squares ρ n := by
  rw [← real_inner_self_eq_norm_sq,
    witness_dot u ρ 1 n _ (fun i hi => by rw [witness_inner hu ρ hi, mul_one]), mul_one]

theorem perp_old {a : Col E} {p : Factors ℝ E} {v : E} (hp : QRSpec a n p)
    (hv : ∀ i < n, ⟪v, p.q i⟫ = 0) {j : ℕ} (hj : j < n) : ⟪v, a j⟫ = 0 := by
  rw [← hp.represents j hj, inner_add_right, real_inner_smul_right, hv j hj, mul_zero,
    add_zero, inner_sum]
  refine sum_eq_zero fun i hi => ?_
  have hi' := mem_range.mp hi
  rw [real_inner_smul_right, hv i (by omega), mul_zero]

theorem reverse_coeff {ρ : ℝ} {v : E}
    (hv : ∀ j < n, ⟪v, reverseB u ρ n j⟫ = 0) :
    ∀ i ≤ n, ⟪v, u i⟫ = ρ^i * ⟪v, u 0⟫ := by
  intro i hi
  induction i with
  | zero => simp
  | succ i ih =>
    have he := hv (n-(i+1)) (by omega)
    rw [reverseB, Nat.sub_sub_self hi, bidiag, inner_sub_right, real_inner_smul_right] at he
    rw [sub_eq_zero.mp he, ih (by omega), pow_succ]
    ring

theorem reverse_step (alg : Method) (hu : ON u (n+1)) (ρ : ℝ) :
    let q := (qr alg (reverseB u ρ n) n).q
    (nextColumn alg q (u 0) n).w = (squares ρ n)⁻¹ • witness u ρ n := by
  let p := qr alg (reverseB u ρ n) n
  have hp : QRSpec (reverseB u ρ n) n p :=
    qr_correct alg (reverse_independent hu ρ) n (by omega)
  let w := (nextColumn alg p.q (u 0) n).w
  let z := witness u ρ n
  let S := squares ρ n
  have hw : w = u 0 - proj p.q (u 0) n := (exact_column alg hp.orthogonal _).1
  have hwq : ∀ i < n, ⟪w, p.q i⟫ = 0 := by
    intro i hi
    rw [real_inner_comm]
    exact exact_orthogonal alg hp.orthogonal _ i hi
  have hzq : ∀ i < n, ⟪z, p.q i⟫ = 0 := by
    intro i hi
    refine orth_span z ?_ (hp.generated i hi)
    rintro _ ⟨j, hj, rfl⟩
    exact witness_orthogonal hu ρ j hj
  have dotw : ∀ v : E, (∀ i < n, ⟪v, p.q i⟫ = 0) → ⟪v, w⟫ = ⟪v, u 0⟫ := by
    intro v hv
    rw [hw, inner_sub_right, proj, inner_sum]
    have hh : ∑ i ∈ range n, ⟪v, ⟪p.q i, u 0⟫ • p.q i⟫ = 0 := by
      refine sum_eq_zero fun i hi => ?_
      rw [real_inner_smul_right, hv i (mem_range.mp hi), mul_zero]
    rw [hh, sub_zero]
  have hzw : ⟪z, w⟫ = 1 := by
    rw [dotw z hzq]
    exact (witness_inner hu ρ (Nat.zero_le n)).trans (pow_zero _)
  have hwz : ⟪w, z⟫ = 1 := (real_inner_comm _ _).trans hzw
  have hww : ⟪w, w⟫ = S⁻¹ := by
    rw [dotw w hwq]
    have hs : S * ⟪w, u 0⟫ = 1 := by
      rw [← hwz]
      exact (witness_dot u ρ _ n w
        (reverse_coeff (fun _ hi => perp_old hp hwq hi))).symm
    exact eq_inv_of_mul_eq_one_right hs
  have hs : 0 < S := squares_pos ρ n
  have hzz : ⟪z, z⟫ = S := (real_inner_self_eq_norm_sq _).trans (witness_sq hu ρ)
  change w = S⁻¹ • z
  apply sub_eq_zero.mp
  apply norm_eq_zero.mp
  apply sq_eq_zero_iff.mp
  rw [← real_inner_self_eq_norm_sq, inner_sub_left, inner_sub_right,
    inner_sub_right, real_inner_smul_left, real_inner_smul_right, real_inner_smul_left,
    real_inner_smul_right, hww, hzz, hwz, hzw]
  field_simp
  ring

theorem reversed_last (alg : Method) (hu : ON u (n+1)) (ρ : ℝ) :
    let w := (qr alg (reverseB u ρ n) (n+1)).w n
    w = (squares ρ n)⁻¹ • witness u ρ n ∧
      ‖w‖ = (Real.sqrt (squares ρ n))⁻¹ ∧
      ‖reverseB u ρ n n‖ / ‖w‖ = Real.sqrt (squares ρ n) := by
  have he : reverseB u ρ n n = u 0 := by simp [reverseB, bidiag]
  have hw : (qr alg (reverseB u ρ n) (n+1)).w n =
      (squares ρ n)⁻¹ • witness u ρ n := by
    rw [qr_succ]
    simp only [extend, ite_true, he]
    exact reverse_step alg hu ρ
  have hs := squares_pos ρ n
  have hnorm : ‖witness u ρ n‖ = Real.sqrt (squares ρ n) := by
    rw [← Real.sqrt_sq (norm_nonneg _), witness_sq hu ρ]
  have hh : ‖(squares ρ n)⁻¹ • witness u ρ n‖ = (Real.sqrt (squares ρ n))⁻¹ := by
    rw [norm_smul, Real.norm_eq_abs, abs_inv, abs_of_pos hs, hnorm]
    have hx := Real.sq_sqrt hs.le
    have hp := Real.sqrt_pos.mpr hs
    field_simp
    nlinarith
  simp only [hw, hh, he, on_unit hu (Nat.zero_lt_succ n), one_div, inv_inv, and_self]

end
end
end Papers.GSXO.V10
