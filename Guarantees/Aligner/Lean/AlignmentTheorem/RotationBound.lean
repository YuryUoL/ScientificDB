
import Mathlib
import AlignmentTheorem.FramePerturbation

/-!
# Rotation action bounds

This module establishes a bound on the difference between
two linear transformations using their action on three frame
vectors.

The result is the algebraic foundation for bounding the
candidate rotation against the ground-truth rotation.
-/

/-- Bound the difference between two linear maps using their
    action on three frame vectors.

    The point x is expressed in the frame (e1,e2,e3).
    The maps R and S send these frame vectors to f_i and g_i.
    The error is bounded by the coordinate-weighted sum of
    the three frame-vector errors.
-/
theorem rotation_action_bound
    (R S : Vec3 →ₗ[ℝ] Vec3)
    (x e1 e2 e3 f1 f2 f3 g1 g2 g3 : Vec3)
    (c1 c2 c3 : ℝ)
    (hx : x = c1 • e1 + c2 • e2 + c3 • e3)
    (hR1 : R e1 = f1)
    (hR2 : R e2 = f2)
    (hR3 : R e3 = f3)
    (hS1 : S e1 = g1)
    (hS2 : S e2 = g2)
    (hS3 : S e3 = g3) :
    ‖R x - S x‖ ≤
      |c1| * ‖f1 - g1‖ +
      |c2| * ‖f2 - g2‖ +
      |c3| * ‖f3 - g3‖ := by
  -- Apply both linear maps to the coordinate representation of x.
  have hRx :
      R x = c1 • f1 + c2 • f2 + c3 • f3 := by
    rw [hx]
    simp only [map_add, map_smul, hR1, hR2, hR3]
  have hSx :
      S x = c1 • g1 + c2 • g2 + c3 • g3 := by
    rw [hx]
    simp only [map_add, map_smul, hS1, hS2, hS3]
  rw [hRx, hSx]
  -- Rearrange the difference into three individual errors.
  have hdecomp :
      (c1 • f1 + c2 • f2 + c3 • f3) -
      (c1 • g1 + c2 • g2 + c3 • g3) =
      c1 • (f1 - g1) +
      c2 • (f2 - g2) +
      c3 • (f3 - g3) := by
    module
  rw [hdecomp]
  -- Apply the triangle inequality twice.
  calc
    ‖c1 • (f1 - g1) +
        c2 • (f2 - g2) +
        c3 • (f3 - g3)‖
        ≤ ‖c1 • (f1 - g1) +
            c2 • (f2 - g2)‖ +
          ‖c3 • (f3 - g3)‖ := norm_add_le _ _
    _ ≤ ‖c1 • (f1 - g1)‖ +
        ‖c2 • (f2 - g2)‖ +
        ‖c3 • (f3 - g3)‖ := by
          exact add_le_add (norm_add_le _ _) (le_refl _)
    -- Convert norms of scalar multiples into absolute values.
    _ = |c1| * ‖f1 - g1‖ +
        |c2| * ‖f2 - g2‖ +
        |c3| * ‖f3 - g3‖ := by
          simp [norm_smul, Real.norm_eq_abs]
