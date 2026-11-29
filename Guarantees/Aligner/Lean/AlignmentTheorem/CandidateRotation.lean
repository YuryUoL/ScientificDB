
import Mathlib
import AlignmentTheorem.FrameMatrix
import AlignmentTheorem.FrameMatrixInverse

/-!
# Candidate rotation

Defines the candidate rotation as the linear map induced by
the product of the perturbed and reference frame matrices.

Proves that it maps each reference frame vector to the
corresponding perturbed frame vector.
-/

/-- The linear map represented by a 3 × 3 real matrix. -/
noncomputable def matrixLinearMap
    (M : Matrix (Fin 3) (Fin 3) ℝ) :
    Vec3 →ₗ[ℝ] Vec3 where
  toFun x := WithLp.toLp 2 (M.mulVec x.ofLp)
  map_add' x y := by
    ext i
    simp [Matrix.mulVec]
  map_smul' c x := by
    ext i
    simp [Matrix.mulVec]

/-- The candidate rotation matrix is the perturbed frame
    multiplied by the transpose of the reference frame. -/
noncomputable def candidateRotationMatrix
    (a1 a2 b1 b2 : Vec3) :
    Matrix (Fin 3) (Fin 3) ℝ :=
  frameMatrix b1 b2 *
    Matrix.transpose (frameMatrix a1 a2)

/-- The candidate rotation as a linear map. -/
noncomputable def candidateRotation
    (a1 a2 b1 b2 : Vec3) :
    Vec3 →ₗ[ℝ] Vec3 :=
  matrixLinearMap (candidateRotationMatrix a1 a2 b1 b2)

/-- The transpose of the reference frame matrix sends a
    reference frame vector to its corresponding coordinate
    vector. -/
theorem frameMatrix_transpose_mulVec_column
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (j : Fin 3) :
    (Matrix.transpose (frameMatrix a1 a2)).mulVec
      (frameVector a1 a2 j).ofLp =
      fun i => if i = j then 1 else 0 := by
  funext i
  simp only [Matrix.mulVec, Matrix.transpose_apply]
  change
    (∑ k : Fin 3,
      frameMatrix a1 a2 k i *
        (frameVector a1 a2 j).ofLp k) =
      if i = j then 1 else 0
  simpa [frameMatrix] using
    frameMatrix_orthonormal a1 a2 ha1 ha i j

/-- Multiplication by a frame matrix sends the j-th
    standard coordinate vector to its j-th column. -/
theorem frameMatrix_mulVec_standard
    (a1 a2 : Vec3)
    (j : Fin 3) :
    (frameMatrix a1 a2).mulVec
      (fun i => if i = j then 1 else 0) =
      (frameVector a1 a2 j).ofLp := by
  funext i
  simp only [Matrix.mulVec]
  change
    (∑ k : Fin 3,
      frameMatrix a1 a2 i k *
        (if k = j then 1 else 0)) =
      (frameVector a1 a2 j).ofLp i
  simp [frameMatrix]

/-- The candidate rotation maps every reference frame
    column to the corresponding perturbed frame column. -/
theorem candidateRotation_frameVector
    (a1 a2 b1 b2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (hb1 : b1 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0)
    (j : Fin 3) :
    candidateRotation a1 a2 b1 b2
      (frameVector a1 a2 j) =
      frameVector b1 b2 j := by
  have hcoord :=
    frameMatrix_transpose_mulVec_column
      a1 a2 ha1 ha j
  have hcolumn :=
    frameMatrix_mulVec_standard b1 b2 j
  change
    WithLp.toLp 2
      ((frameMatrix b1 b2 *
        Matrix.transpose (frameMatrix a1 a2)).mulVec
          (frameVector a1 a2 j).ofLp) =
    WithLp.toLp 2 (frameVector b1 b2 j).ofLp
  congr 1
  rw [← Matrix.mulVec_mulVec, hcoord]
  exact hcolumn

/-- The candidate rotation maps the first reference frame
    vector to the first perturbed frame vector. -/
theorem candidateRotation_e1
    (a1 a2 b1 b2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (hb1 : b1 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0) :
    candidateRotation a1 a2 b1 b2 (frameE1 a1) =
      frameE1 b1 := by
  have h := candidateRotation_frameVector
    a1 a2 b1 b2 ha1 ha hb1 hb (0 : Fin 3)
  change
    candidateRotation a1 a2 b1 b2 (frameE1 a1) =
      frameE1 b1 at h
  exact h

/-- The candidate rotation maps the second reference frame
    vector to the second perturbed frame vector. -/
theorem candidateRotation_e2
    (a1 a2 b1 b2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (hb1 : b1 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0) :
    candidateRotation a1 a2 b1 b2 (frameE2 a1 a2) =
      frameE2 b1 b2 := by
  have h := candidateRotation_frameVector
    a1 a2 b1 b2 ha1 ha hb1 hb (1 : Fin 3)
  change
    candidateRotation a1 a2 b1 b2 (frameE2 a1 a2) =
      frameE2 b1 b2 at h
  exact h

/-- The candidate rotation maps the third reference frame
    vector to the third perturbed frame vector. -/
theorem candidateRotation_e3
    (a1 a2 b1 b2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (hb1 : b1 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0) :
    candidateRotation a1 a2 b1 b2 (frameE3 a1 a2) =
      frameE3 b1 b2 := by
  have h := candidateRotation_frameVector
    a1 a2 b1 b2 ha1 ha hb1 hb (2 : Fin 3)
  change
    candidateRotation a1 a2 b1 b2 (frameE3 a1 a2) =
      frameE3 b1 b2 at h
  exact h
