module

public import Mathlib.Analysis.Matrix.Spectrum
public import Mathlib.Data.Fin.Rev
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Singular values and targets before rounding

The singular values here are the nonnegative square roots of the eigenvalues
of the real Gram matrix. We retain multiplicity for the permutation result.
-/

namespace Papers.GSXO.V10
@[expose] public section
noncomputable section
open Matrix Polynomial Finset
open scoped Matrix
variable {m n : ℕ}

abbrev Mat (m n : ℕ) := Matrix (Fin m) (Fin n) ℝ

theorem gram_symm (a : Mat m n) : (aᵀ * a).IsHermitian := by
  simpa only [conjTranspose_eq_transpose_of_trivial] using
    isHermitian_conjTranspose_mul_self a

def sv (a : Mat m n) (i : Fin n) : ℝ := Real.sqrt ((gram_symm a).eigenvalues i)

theorem permuted_gram (a : Mat m n) (π : Equiv.Perm (Fin n)) :
    (a.submatrix id π)ᵀ * a.submatrix id π = reindex π.symm π.symm (aᵀ * a) := by
  rw [transpose_submatrix, reindex_apply]
  exact (submatrix_mul _ _ π id π Function.bijective_id).symm

theorem singular_permutation (a : Mat m n) (π : Equiv.Perm (Fin n)) :
    sv (a.submatrix id π) = sv a := by
  have he := ((gram_symm (a.submatrix id π)).eigenvalues_eq_eigenvalues_iff
    (gram_symm a)).mpr (by rw [permuted_gram, charpoly_reindex])
  funext i
  exact congrArg Real.sqrt (congrFun he i)

theorem singular_reversal (a : Mat m n) :
    sv (a.submatrix id Fin.revPerm) = sv a :=
  singular_permutation a Fin.revPerm

theorem left_isometry_gram (u : Mat m n) (hu : uᵀ * u = 1) (r : Mat n n) :
    (u * r)ᵀ * (u * r) = rᵀ * r := by
  rw [transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc uᵀ, hu, one_mul]

theorem left_isometry_sv (u : Mat m n) (hu : uᵀ * u = 1) (r : Mat n n) :
    sv (u * r) = sv r := by
  have he := ((gram_symm (u * r)).eigenvalues_eq_eigenvalues_iff
    (gram_symm r)).mpr (by rw [left_isometry_gram u hu])
  funext i
  exact congrArg Real.sqrt (congrFun he i)

/-- A ratio statement includes attainment of both extreme singular values. -/
def Condition (a : Mat m n) (K : ℝ) : Prop :=
  ∃ l h : ℝ, 0 < l ∧ (∃ i, sv a i = l) ∧ (∃ i, sv a i = h) ∧
    (∀ i, l ≤ sv a i ∧ sv a i ≤ h) ∧ h / l = K

theorem condition_permutation (a : Mat m n) (π : Equiv.Perm (Fin n)) (K : ℝ) :
    Condition (a.submatrix id π) K ↔ Condition a K := by
  unfold Condition
  rw [singular_permutation]

theorem roots_iff (a : Mat m n) (x : ℝ) :
    (aᵀ * a).charpoly.eval x = 0 ↔ ∃ i, (gram_symm a).eigenvalues i = x := by
  rw [(gram_symm a).charpoly_eq, eval_prod]
  rw [Finset.prod_eq_zero_iff]
  simp [sub_eq_zero]
  exact exists_congr fun i => eq_comm

theorem spectrum_uv (u : Mat m n) (v : Mat n n) (d : Fin n → ℝ)
    (hu : uᵀ * u = 1) (hv : vᵀ * v = 1) :
    let a := u * diagonal d * vᵀ
    (aᵀ * a).charpoly = ∏ i, (X - C (d i ^ 2)) := by
  dsimp only
  rw [transpose_mul, transpose_transpose, Matrix.mul_assoc,
    ← Matrix.mul_assoc (u * diagonal d)ᵀ, left_isometry_gram u hu,
    charpoly_mul_comm, Matrix.mul_assoc, hv, mul_one]
  simp only [diagonal_transpose, diagonal_mul_diagonal, charpoly_diagonal, sq]

theorem random_target (u : Mat m n) (v : Mat n n) (d : Fin n → ℝ)
    (hu : uᵀ * u = 1) (hv : vᵀ * v = 1) {K : ℝ} (hK : 1 < K)
    (hd : ∀ i, 1 / K ≤ d i ∧ d i ≤ 1)
    (hl : ∃ i, d i = 1 / K) (hh : ∃ i, d i = 1) :
    Condition (u * diagonal d * vᵀ) K := by
  let a := u * diagonal d * vᵀ
  have hp : 0 < 1 / K := by have hk : 0 < K := by linarith
                            exact one_div_pos.mpr hk
  have hr (x : ℝ) : (∃ i, (gram_symm a).eigenvalues i = x) ↔ ∃ i, d i ^ 2 = x := by
    rw [← roots_iff, show (aᵀ * a).charpoly = _ from spectrum_uv u v d hu hv, eval_prod]
    rw [Finset.prod_eq_zero_iff]
    simp [sub_eq_zero, eq_comm]
  have ht (j : Fin n) : ∃ i, sv a i = d j := by
    obtain ⟨i, hi⟩ := (hr _).mpr ⟨j, rfl⟩
    exact ⟨i, (congrArg Real.sqrt hi).trans (Real.sqrt_sq (hp.le.trans (hd j).1))⟩
  refine ⟨1/K, 1, hp, ?_, ?_, ?_, by simp⟩
  · obtain ⟨j, hj⟩ := hl
    exact hj ▸ ht j
  · obtain ⟨j, hj⟩ := hh
    exact hj ▸ ht j
  · intro i
    obtain ⟨j, hj⟩ := (hr _).mp ⟨i, rfl⟩
    have he : sv a i = d j :=
      (congrArg Real.sqrt hj.symm).trans (Real.sqrt_sq (hp.le.trans (hd j).1))
    change 1 / K ≤ sv a i ∧ sv a i ≤ 1
    rw [he]
    exact hd j

def lauchli (n : ℕ) (μ : ℝ) : Mat (n+1) n :=
  Matrix.of fun i j => Fin.cases (1 / Real.sqrt (n+μ^2))
    (fun t => if t = j then μ / Real.sqrt (n+μ^2) else 0) i

theorem lauchli_gram {μ : ℝ} (hμ : 0 < μ) (n : ℕ) :
    (lauchli n μ)ᵀ * lauchli n μ =
      vecMulVec (fun _ => (1 : ℝ)) (fun _ => 1/(n+μ^2)) -
        scalar (Fin n) (-(μ^2/(n+μ^2))) := by
  have hs : 0 < (n : ℝ)+μ^2 := by positivity
  ext i j
  rw [Matrix.mul_apply, Fin.sum_univ_succ]
  simp only [transpose_apply, lauchli, of_apply, Fin.cases_zero, Fin.cases_succ,
    ite_mul, zero_mul, Finset.sum_ite_eq', mem_univ, ite_true, Matrix.sub_apply, vecMulVec_apply,
    scalar_apply, diagonal_apply, one_mul]
  by_cases hij : i = j <;> simp [hij, ← sq, div_pow, Real.sq_sqrt hs.le]

theorem lauchli_poly {μ : ℝ} (hμ : 0 < μ) (n : ℕ) :
    ((lauchli (n+1) μ)ᵀ * lauchli (n+1) μ).charpoly =
      (X - C (μ^2 / ((n:ℝ)+1+μ^2)))^n * (X - C 1) := by
  rw [lauchli_gram hμ, charpoly_sub_scalar, charpoly_vecMulVec]
  simp only [dotProduct, one_mul, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul,
    Nat.cast_add, Nat.cast_one, Nat.add_sub_cancel, smul_eq_C_mul,
    sub_comp, mul_comp, pow_comp, X_comp, C_comp, map_neg]
  have he : ((n : ℝ)+1)*(1/((n:ℝ)+1+μ^2)) = 1 - μ^2/((n:ℝ)+1+μ^2) := by
    have hs : 0 < ((n:ℝ)+1+μ^2) := by positivity
    field_simp
    ring
  rw [he, map_sub, pow_succ _ n]
  ring

theorem lauchli_target (n : ℕ) (hn : 1 ≤ n) {K : ℝ} (hK : 1 < K) :
    Condition (lauchli (n+1) (Real.sqrt (((n:ℝ)+1)/(K^2-1)))) K := by
  let μ := Real.sqrt (((n:ℝ)+1)/(K^2-1))
  let a := lauchli (n+1) μ
  have hk : 0 < K := by linarith
  have hd : 0 < K^2-1 := by nlinarith
  have hμ : 0 < μ := by unfold μ; positivity
  have hf : μ^2/((n:ℝ)+1+μ^2) = (1/K)^2 := by
    have hg : 0 < ((n:ℝ)+1+μ^2) := by positivity
    have hμ2 : μ^2 = ((n:ℝ)+1)/(K^2-1) := Real.sq_sqrt (by positivity)
    rw [hμ2] at hg ⊢
    field_simp
    ring
  have hr (x : ℝ) : (∃ i, (gram_symm a).eigenvalues i = x) ↔
      x = (1 / K)^2 ∨ x = 1 := by
    rw [← roots_iff, show (aᵀ * a).charpoly = _ from lauchli_poly hμ n, hf]
    simp [mul_eq_zero, sub_eq_zero, show n ≠ 0 by omega]
  have hp : 0 < 1 / K := one_div_pos.mpr hk
  have h1 : 1 / K ≤ 1 := (div_le_self (by norm_num) hK.le)
  refine ⟨1/K, 1, hp, ?_, ?_, ?_, by simp⟩
  · obtain ⟨i, hi⟩ := (hr _).mpr (Or.inl rfl)
    exact ⟨i, (congrArg Real.sqrt hi).trans (Real.sqrt_sq hp.le)⟩
  · obtain ⟨i, hi⟩ := (hr _).mpr (Or.inr rfl)
    exact ⟨i, (congrArg Real.sqrt hi).trans Real.sqrt_one⟩
  · intro i
    change 1 / K ≤ Real.sqrt ((gram_symm a).eigenvalues i) ∧
      Real.sqrt ((gram_symm a).eigenvalues i) ≤ 1
    rcases (hr _).mp ⟨i, rfl⟩ with he | he
    · rw [he, Real.sqrt_sq hp.le]
      exact ⟨le_rfl, h1⟩
    · rw [he, Real.sqrt_one]
      exact ⟨h1, le_rfl⟩

end
end
end Papers.GSXO.V10
