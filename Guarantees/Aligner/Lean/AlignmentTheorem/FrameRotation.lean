
import Mathlib
import AlignmentTheorem.FrameGeometry

/-!
# Frame equivariance under rotations

Proves that the frame constructed from two anchors transforms
consistently under an orientation-preserving orthogonal map.

The assumptions are:
- The linear map preserves vector norms.
- The linear map preserves cross products.
-/

/-- Normalization commutes with a norm-preserving linear map. -/
theorem normalize3_linear_map
    (R : Vec3 →ₗ[ℝ] Vec3)
    (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖)
    (x : Vec3) :
    normalize3 (R x) = R (normalize3 x) := by
  unfold normalize3
  rw [hRnorm x]
  simp only [map_smul]

/-- The first frame vector transforms equivariantly. -/
theorem frameE1_rotation
    (R : Vec3 →ₗ[ℝ] Vec3)
    (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖)
    (a1 : Vec3) :
    frameE1 (R a1) = R (frameE1 a1) := by
  simpa [frameE1] using
    normalize3_linear_map R hRnorm a1

/-- The third frame vector transforms equivariantly when
    the linear map preserves cross products. -/
theorem frameE3_rotation
    (R : Vec3 →ₗ[ℝ] Vec3)
    (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖)
    (hRcross :
      ∀ x y : Vec3,
        R (cross3 x y) = cross3 (R x) (R y))
    (a1 a2 : Vec3) :
    frameE3 (R a1) (R a2) =
      R (frameE3 a1 a2) := by
  calc
    frameE3 (R a1) (R a2) =
        normalize3 (cross3 (R a1) (R a2)) := rfl
    _ = normalize3 (R (cross3 a1 a2)) := by
          rw [← hRcross a1 a2]
    _ = R (normalize3 (cross3 a1 a2)) :=
          normalize3_linear_map R hRnorm _
    _ = R (frameE3 a1 a2) := rfl

/-- The second frame vector transforms equivariantly. -/
theorem frameE2_rotation
    (R : Vec3 →ₗ[ℝ] Vec3)
    (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖)
    (hRcross :
      ∀ x y : Vec3,
        R (cross3 x y) = cross3 (R x) (R y))
    (a1 a2 : Vec3) :
    frameE2 (R a1) (R a2) =
      R (frameE2 a1 a2) := by
  calc
    frameE2 (R a1) (R a2) =
        cross3
          (frameE3 (R a1) (R a2))
          (frameE1 (R a1)) := rfl
    _ = cross3
          (R (frameE3 a1 a2))
          (R (frameE1 a1)) := by
            rw [
              frameE3_rotation R hRnorm hRcross a1 a2,
              frameE1_rotation R hRnorm a1
            ]
    _ = R (cross3
          (frameE3 a1 a2)
          (frameE1 a1)) := by
            rw [← hRcross]
    _ = R (frameE2 a1 a2) := rfl

/-- All three frame vectors transform equivariantly. -/
theorem frame_rotation_equivariance
    (R : Vec3 →ₗ[ℝ] Vec3)
    (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖)
    (hRcross :
      ∀ x y : Vec3,
        R (cross3 x y) = cross3 (R x) (R y))
    (a1 a2 : Vec3) :
    frameE1 (R a1) = R (frameE1 a1) ∧
    frameE2 (R a1) (R a2) = R (frameE2 a1 a2) ∧
    frameE3 (R a1) (R a2) = R (frameE3 a1 a2) := by
  exact ⟨
    frameE1_rotation R hRnorm a1,
    frameE2_rotation R hRnorm hRcross a1 a2,
    frameE3_rotation R hRnorm hRcross a1 a2
  ⟩
