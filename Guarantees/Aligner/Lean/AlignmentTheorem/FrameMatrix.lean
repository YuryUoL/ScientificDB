import Mathlib
import AlignmentTheorem.FrameGeometry

/-!
# Frame matrices

Represents the three frame vectors as columns of a matrix
and establishes the orthonormality of the resulting frame.
-/

/-- Select one of the three frame vectors by its column index. -/
noncomputable def frameVector
    (a1 a2 : Vec3) :
    Fin 3 → Vec3 :=
  fun j =>
    Fin.cases
      (frameE1 a1)
      (fun j =>
        Fin.cases
          (frameE2 a1 a2)
          (fun _ => frameE3 a1 a2)
          j)
      j

/-- Matrix whose columns are the three frame vectors. -/
noncomputable def frameMatrix
    (a1 a2 : Vec3) :
    Matrix (Fin 3) (Fin 3) ℝ :=
  fun i j => (frameVector a1 a2 j).ofLp i

/-- The three frame vectors are pairwise orthogonal and
    each has norm one. -/
theorem frameVector_inner
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (i j : Fin 3) :
    inner ℝ (frameVector a1 a2 i)
      (frameVector a1 a2 j) =
      if i = j then 1 else 0 := by
  fin_cases i
  · fin_cases j
    · change inner ℝ (frameE1 a1) (frameE1 a1) = 1
      rw [real_inner_self_eq_norm_sq, frameE1_norm a1 ha1]
      norm_num
    · change inner ℝ (frameE1 a1) (frameE2 a1 a2) = 0
      exact frameE1_frameE2_orthogonal a1 a2
    · change inner ℝ (frameE1 a1) (frameE3 a1 a2) = 0
      exact frameE1_frameE3_orthogonal a1 a2
  · fin_cases j
    · change inner ℝ (frameE2 a1 a2) (frameE1 a1) = 0
      rw [real_inner_comm]
      exact frameE1_frameE2_orthogonal a1 a2
    · change inner ℝ (frameE2 a1 a2) (frameE2 a1 a2) = 1
      rw [real_inner_self_eq_norm_sq, frameE2_norm a1 a2 ha1 ha]
      norm_num
    · change inner ℝ (frameE2 a1 a2) (frameE3 a1 a2) = 0
      exact frameE2_frameE3_orthogonal a1 a2
  · fin_cases j
    · change inner ℝ (frameE3 a1 a2) (frameE1 a1) = 0
      rw [real_inner_comm]
      exact frameE1_frameE3_orthogonal a1 a2
    · change inner ℝ (frameE3 a1 a2) (frameE2 a1 a2) = 0
      rw [real_inner_comm]
      exact frameE2_frameE3_orthogonal a1 a2
    · change inner ℝ (frameE3 a1 a2) (frameE3 a1 a2) = 1
      rw [real_inner_self_eq_norm_sq, frameE3_norm a1 a2 ha]
      norm_num

/-- The columns of the frame matrix are orthonormal. -/
theorem frameMatrix_orthonormal
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (i j : Fin 3) :
    ∑ k : Fin 3,
      frameMatrix a1 a2 k i *
      frameMatrix a1 a2 k j =
      if i = j then 1 else 0 := by
  have h :=
    frameVector_inner a1 a2 ha1 ha i j
  rw [PiLp.inner_apply] at h
  simpa [frameMatrix, frameVector, mul_comm] using h

/-- The frame matrix is orthogonal:
    its transpose multiplied by itself is the identity. -/
theorem frameMatrix_transpose_mul_self
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    Matrix.transpose (frameMatrix a1 a2) *
      frameMatrix a1 a2 = 1 := by
  ext i j
  simp only [Matrix.mul_apply, Matrix.transpose_apply]
  exact frameMatrix_orthonormal a1 a2 ha1 ha i j

/-- The transpose of the frame matrix is a left inverse. -/
theorem frameMatrix_transpose_left_inverse
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    Matrix.transpose (frameMatrix a1 a2) *
      frameMatrix a1 a2 = 1 :=
  frameMatrix_transpose_mul_self a1 a2 ha1 ha
