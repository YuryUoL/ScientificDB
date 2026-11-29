
import Mathlib
import AlignmentTheorem.FrameMatrix

/-!
# Frame matrix inverse

Packages the orthonormal frame matrix identity:
the transpose multiplied by the frame matrix is the identity.
-/

/-- The transpose of the frame matrix is a left inverse. -/
theorem frameMatrix_left_inverse
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    Matrix.transpose (frameMatrix a1 a2) *
      frameMatrix a1 a2 = 1 := by
  exact frameMatrix_transpose_mul_self a1 a2 ha1 ha

/-- The transpose recovers the coordinates of each frame vector. -/
theorem frameMatrix_coordinate_recovery
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (i j : Fin 3) :
    ∑ k : Fin 3,
      frameMatrix a1 a2 k i *
      frameMatrix a1 a2 k j =
      if i = j then 1 else 0 := by
  exact frameMatrix_orthonormal a1 a2 ha1 ha i j
