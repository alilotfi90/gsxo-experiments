module

public import Projection

/-!
# Full exact QR, including the active indices of both factors

The finite input is the restriction of a column function to indices less than n.
Independence below is ordinary linear independence of that restricted family.
-/

namespace Papers.GSXO.V10
@[expose] public section
noncomputable section
open Finset
open scoped RealInnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {a : Col E} {k n : ℕ}

def past (a : Col E) (k : ℕ) := Submodule.span ℝ (a '' Set.Iio k)

theorem past_mono (a : Col E) {i j : ℕ} (h : i ≤ j) : past a i ≤ past a j :=
  Submodule.span_mono (Set.image_mono (Set.Iio_subset_Iio h))

theorem independent_step (ha : LinearIndependent ℝ (fun i : Fin n => a i.val))
    (hk : k < n) : a k ∉ past a k := by
  let s : Set (Fin n) := {i | i.val < k}
  have hi : (⟨k, hk⟩ : Fin n) ∉ s := lt_irrefl k
  apply mt (fun h => Submodule.span_mono (s := a '' Set.Iio k)
    (t := (fun i : Fin n => a i.val) '' s) (R := ℝ) ?_ h) (ha.notMem_span_image hi)
  rintro _ ⟨i, hi, rfl⟩
  exact ⟨⟨i, lt_trans hi hk⟩, hi, rfl⟩

def extend (p : Factors ℝ E) (t : Step ℝ E) (k : ℕ) : Factors ℝ E :=
  ⟨fun i => if i = k then ‖t.w‖⁻¹ • t.w else p.q i,
   fun i j => if j = k then
     if i < k then t.r i else if i = k then ‖t.w‖ else 0
     else p.r i j,
   fun i => if i = k then t.w else p.w i⟩

abbrev qr (alg : Method) (a : Col E) (k : ℕ) := run (exactOps E) alg a k

theorem qr_succ (alg : Method) (a : Col E) (k : ℕ) :
    qr alg a (k+1) = extend (qr alg a k)
      (nextColumn alg (qr alg a k).q (a k) k) k := by
  have h : ∀ x : E, (exactOps E).root ((exactOps E).dot x x) = ‖x‖ := by
    intro x
    change Real.sqrt ⟪x, x⟫ = ‖x‖
    rw [real_inner_self_eq_norm_sq, Real.sqrt_sq (norm_nonneg _)]
  unfold qr
  rw [run]
  simp only [h]
  rfl

/-- The diagonal is the norm of the actual unnormalized vector.
The equality in the last field is the j-th column of A = QR. -/
structure QRSpec (a : Col E) (k : ℕ) (p : Factors ℝ E) : Prop where
  orthogonal : ON p.q k
  generated : ∀ i < k, p.q i ∈ past a k
  diagonal : ∀ j < k, p.r j j = ‖p.w j‖ ∧ 0 < p.r j j
  triangular : ∀ j < k, ∀ i : ℕ, j < i → p.r i j = 0
  represents : ∀ j < k,
    (∑ i ∈ range j, p.r i j • p.q i) + p.r j j • p.q j = a j

theorem next_nonzero (alg : Method) {p : Factors ℝ E} (hp : QRSpec a k p)
    (ha : a k ∉ past a k) :
    (nextColumn alg p.q (a k) k).w ≠ 0 ∧
    (nextColumn alg p.q (a k) k).w ∈ past a (k+1) := by
  have hs : proj p.q (a k) k ∈ past a k :=
    (past a k).sum_mem fun i hi => (past a k).smul_mem _ (hp.generated i (mem_range.mp hi))
  rw [(exact_column alg hp.orthogonal (a k)).1]
  constructor
  · intro h
    exact ha (sub_eq_zero.mp h ▸ hs : a k ∈ past a k)
  · apply (past a (k+1)).sub_mem
    · exact Submodule.mem_span_of_mem ⟨k, Nat.lt_succ_self k, rfl⟩
    · exact past_mono a (Nat.le_succ k) hs

theorem extend_on {p : Factors ℝ E} {t : Step ℝ E} (hon : ON p.q k)
    (hw : t.w ≠ 0) (hc : ∀ i < k, ⟪p.q i, t.w⟫ = 0) : ON (extend p t k).q (k+1) := by
  intro i hi j hj
  have hnorm : ‖‖t.w‖⁻¹ • t.w‖ = 1 := by
    rw [norm_smul, Real.norm_eq_abs, abs_inv, abs_norm, inv_mul_cancel₀ (norm_ne_zero_iff.mpr hw)]
  by_cases hik : i = k
  · subst i
    by_cases hjk : j = k
    · subst j
      simp [extend, hnorm]
    · simp [extend, hjk, Ne.symm hjk, real_inner_smul_left,
        real_inner_comm (p.q j) t.w, hc j (by omega)]
  · by_cases hjk : j = k
    · subst j
      simp [extend, hik, real_inner_smul_right, hc i (by omega)]
    · simp [extend, hik, hjk, hon i (by omega) j (by omega)]

theorem extend_spec (alg : Method) {p : Factors ℝ E} (hp : QRSpec a k p)
    (ha : a k ∉ past a k) :
    QRSpec a (k+1) (extend p (nextColumn alg p.q (a k) k) k) := by
  let t := nextColumn alg p.q (a k) k
  change QRSpec a (k+1) (extend p t k)
  obtain ⟨hw, hm⟩ := next_nonzero alg hp ha
  have hd : 0 < ‖t.w‖ := norm_pos_iff.mpr hw
  refine ⟨extend_on hp.orthogonal hw (exact_orthogonal alg hp.orthogonal (a k)),
    ?_, ?_, ?_, ?_⟩
  · intro i hi
    by_cases hik : i = k
    · subst i
      simp only [extend, ite_true]
      exact (past a (k+1)).smul_mem _ hm
    · simp only [extend, ite_eq_right hik]
      exact past_mono a (Nat.le_succ k) (hp.generated i (by omega))
  · intro j hj
    by_cases hjk : j = k
    · subst j
      simp [extend, hd]
    · simp only [extend, ite_eq_right hjk]
      exact hp.diagonal j (by omega)
  · intro j hj i hi
    by_cases hjk : j = k
    · subst j
      simp [extend, not_lt.mpr hi.le, ne_of_gt hi]
    · simp only [extend, ite_eq_right hjk]
      exact hp.triangular j (by omega) i hi
  · intro j hj
    by_cases hjk : j = k
    · subst j
      have hs : (∑ i ∈ range k, (extend p t k).r i k • (extend p t k).q i) =
          proj p.q (a k) k := by
        refine sum_congr rfl fun i hi => ?_
        have hi' := mem_range.mp hi
        have hr : t.r i = ⟪p.q i, a k⟫ := (exact_column alg hp.orthogonal (a k)).2 i hi'
        simp [extend, hi', ne_of_lt hi', hr]
      have ht : t.w = a k - proj p.q (a k) k := (exact_column alg hp.orthogonal _).1
      rw [hs]
      simp only [extend, lt_self_iff_false, ite_false, ite_true]
      rw [smul_smul, mul_inv_cancel₀ hd.ne', one_smul, ht, add_sub_cancel]
    · have hs : (∑ i ∈ range j, (extend p t k).r i j • (extend p t k).q i) =
          ∑ i ∈ range j, p.r i j • p.q i := by
        refine sum_congr rfl fun i hi => ?_
        have hi' := mem_range.mp hi
        have hik : i ≠ k := by omega
        simp [extend, hjk, hik]
      rw [hs]
      simp only [extend, ite_eq_right hjk]
      exact hp.represents j (by omega)

/-- Full rank suffices for every step of every method in exact arithmetic. -/
theorem qr_correct (alg : Method)
    (ha : LinearIndependent ℝ (fun i : Fin n => a i.val)) (k : ℕ) (hk : k ≤ n) :
    QRSpec a k (qr alg a k) := by
  induction k with
  | zero => constructor <;> intro i hi <;> omega
  | succ k ih =>
    rw [qr_succ]
    exact extend_spec alg (ih (by omega)) (independent_step ha hk)

theorem gsxo_correct (ha : LinearIndependent ℝ (fun i : Fin n => a i.val)) :
    QRSpec a n (qr .gsxo a n) :=
  qr_correct .gsxo ha n le_rfl

theorem mgs_correct (ha : LinearIndependent ℝ (fun i : Fin n => a i.val)) :
    QRSpec a n (qr .mgs a n) :=
  qr_correct .mgs ha n le_rfl

/-- The computed Cholesky factor and forward and backward solves in every
GSXO iteration have the stated pivots and satisfy the normal equations. -/
theorem gsxo_solves (ha : LinearIndependent ℝ (fun i : Fin n => a i.val))
    (hk : k < n) (i : ℕ) (hi : i < k) :
    let q := (qr .gsxo a k).q
    gram (exactOps E) q i i - prod (exactOps E) (lower q i i) (lower q i i) i = 1 ∧
      lower q k i i = 1 ∧
      ∑ j ∈ range k, ⟪q i, q j⟫ * (nextColumn .gsxo q (a k) k).r j = ⟪q i, a k⟫ := by
  have hq := (qr_correct .gsxo ha k hk.le).orthogonal
  exact ⟨(cholesky_pivots hq hi).1, (cholesky_pivots hq hi).2, normal_equations hq _ i hi⟩

end
end
end Papers.GSXO.V10
