import Mathlib
import AlignmentTheorem.FrameMatrix
import AlignmentTheorem.CandidateRotation

/-!
# Determinant of the frame matrix

The frame matrix `F = [e₁ e₂ e₃]` has determinant `+1`
(it is right-handed), hence the candidate rotation
`F_b F_aᵀ` has determinant `+1`.
-/

/-- The determinant of a `3 × 3` matrix with columns `x, y, z`
is the scalar triple product `z · (x × y)`. -/
theorem det_eq_triple_of_columns
    (M : Matrix (Fin 3) (Fin 3) ℝ)
    (x y z : Vec3)
    (hx : ∀ i, M i 0 = x.ofLp i)
    (hy : ∀ i, M i 1 = y.ofLp i)
    (hz : ∀ i, M i 2 = z.ofLp i) :
    Matrix.det M = inner ℝ z (cross3 x y) := by
  rw [Matrix.det_fin_three]
  simp only [hx, hy, hz]
  simp [cross3, crossProduct, PiLp.inner_apply,
    Fin.sum_univ_succ] <;> ring

/-- The right-handed frame matrix has determinant one. -/
theorem frameMatrix_det
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    Matrix.det (frameMatrix a1 a2) = 1 := by
  have h :=
    det_eq_triple_of_columns (frameMatrix a1 a2)
      (frameE1 a1) (frameE2 a1 a2) (frameE3 a1 a2)
      (fun i => by first | rfl | simp [frameMatrix, frameVector])
      (fun i => by first | rfl | simp [frameMatrix, frameVector])
      (fun i => by first | rfl | simp [frameMatrix, frameVector])
  rw [h, frameE1_cross_frameE2 a1 a2 ha1 ha,
    real_inner_self_eq_norm_sq, frameE3_norm a1 a2 ha]
  norm_num

/-- The candidate rotation matrix `F_b F_aᵀ` has determinant one. -/
theorem candidateRotationMatrix_det
    (a₁ a₂ b₁ b₂ : Vec3)
    (ha₁ : a₁ ≠ 0)
    (ha : cross3 a₁ a₂ ≠ 0)
    (hb₁ : b₁ ≠ 0)
    (hb : cross3 b₁ b₂ ≠ 0) :
    Matrix.det (candidateRotationMatrix a₁ a₂ b₁ b₂) = 1 := by
  unfold candidateRotationMatrix
  rw [Matrix.det_mul, Matrix.det_transpose,
    frameMatrix_det a₁ a₂ ha₁ ha,
    frameMatrix_det b₁ b₂ hb₁ hb, mul_one]
