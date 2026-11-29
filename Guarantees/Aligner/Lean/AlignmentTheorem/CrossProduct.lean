import Mathlib

/-!
# Cross-product inequalities

Bounds for the norm and perturbation of cross products in 3D.
-/

/-- The three-dimensional real Euclidean space. -/
abbrev Vec3 := EuclideanSpace ℝ (Fin 3)

/-- Cross product, represented as a EuclideanSpace vector. -/
def cross3 (x y : Vec3) : Vec3 :=
  WithLp.toLp 2 (crossProduct x.ofLp y.ofLp)

/-- The norm of a cross product is bounded by
    the product of the norms. -/
theorem crossProduct_norm_le (x y : Vec3) :
    ‖cross3 x y‖ ≤ ‖x‖ * ‖y‖ := by
  rw [cross3, InnerProductGeometry.norm_ofLp_crossProduct]
  simpa only [mul_one] using
    (mul_le_mul_of_nonneg_left
      (Real.sin_le_one (InnerProductGeometry.angle x y))
      (mul_nonneg (norm_nonneg x) (norm_nonneg y)))

/-- Algebraic decomposition of a cross-product perturbation. -/
theorem crossProduct_decomposition
    (x x' y y' : Vec3) :
    cross3 x' y' - cross3 x y =
      cross3 (x' - x) y' + cross3 x (y' - y) := by
  ext i
  fin_cases i <;>
    simp [cross3, crossProduct] <;> ring

/-- A perturbation bound for the cross product.

    Changing both inputs changes the cross product by
    at most the sum of the two individual contributions. -/
theorem crossProduct_perturbation
    (x x' y y' : Vec3) :
    ‖cross3 x' y' - cross3 x y‖ ≤
      ‖x' - x‖ * ‖y'‖ +
      ‖x‖ * ‖y' - y‖ := by
  rw [crossProduct_decomposition]
  calc
    ‖cross3 (x' - x) y' + cross3 x (y' - y)‖
        ≤ ‖cross3 (x' - x) y'‖ +
          ‖cross3 x (y' - y)‖ :=
            norm_add_le _ _
    _ ≤ ‖x' - x‖ * ‖y'‖ +
        ‖x‖ * ‖y' - y‖ :=
          add_le_add
            (crossProduct_norm_le (x' - x) y')
            (crossProduct_norm_le x (y' - y))
