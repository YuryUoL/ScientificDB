
import Mathlib
import AlignmentTheorem.CrossProduct
import AlignmentTheorem.Normalization

/-!
# Frame perturbation bounds

Stability bounds for the three vectors of a right-handed frame
constructed from two non-collinear anchors.
-/

/-- Normalize a nonzero vector in three-dimensional Euclidean space. -/
noncomputable def normalize3 (x : Vec3) : Vec3 :=
  (‖x‖⁻¹ : ℝ) • x

/-- First frame vector. -/
noncomputable def frameE1 (a1 : Vec3) : Vec3 :=
  normalize3 a1

/-- Third frame vector, normal to the anchor plane. -/
noncomputable def frameE3 (a1 a2 : Vec3) : Vec3 :=
  normalize3 (cross3 a1 a2)

/-- Second frame vector, completing the right-handed frame. -/
noncomputable def frameE2 (a1 a2 : Vec3) : Vec3 :=
  cross3 (frameE3 a1 a2) (frameE1 a1)

/-- A normalized nonzero vector has norm one. -/
theorem normalize3_norm (x : Vec3) (hx : x ≠ 0) :
    ‖normalize3 x‖ = 1 := by
  have hxnorm : 0 < ‖x‖ := norm_pos_iff.mpr hx
  unfold normalize3
  rw [norm_smul, Real.norm_eq_abs]
  rw [abs_of_pos (inv_pos.mpr hxnorm)]
  exact inv_mul_cancel₀ (ne_of_gt hxnorm)

/-- The first frame vector is stable under perturbation of its anchor. -/
theorem frameE1_perturbation
    (a1 b1 : Vec3)
    (ha1 : a1 ≠ 0)
    (hb1 : b1 ≠ 0) :
    ‖frameE1 b1 - frameE1 a1‖ ≤
      2 * ‖b1 - a1‖ / ‖a1‖ := by
  have h := normalization_is_lipschitz a1 b1 ha1 hb1
  simpa [frameE1, normalize3, norm_sub_rev] using h

/-- Perturbing the two anchors perturbs their cross product
    by a controlled amount. -/
theorem anchor_cross_perturbation
    (a1 a2 b1 b2 : Vec3) :
    ‖cross3 b1 b2 - cross3 a1 a2‖ ≤
      ‖b1 - a1‖ * ‖b2‖ +
      ‖a1‖ * ‖b2 - a2‖ := by
  exact crossProduct_perturbation a1 b1 a2 b2

/-- The third frame vector is stable under perturbation of
    the two anchors. -/
theorem frameE3_perturbation
    (a1 a2 b1 b2 : Vec3)
    (ha : cross3 a1 a2 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0) :
    ‖frameE3 b1 b2 - frameE3 a1 a2‖ ≤
      2 * ‖cross3 b1 b2 - cross3 a1 a2‖ /
        ‖cross3 a1 a2‖ := by
  have h :=
    normalization_is_lipschitz
      (cross3 a1 a2) (cross3 b1 b2) ha hb
  simpa [frameE3, normalize3, norm_sub_rev] using h

/-- The second frame vector is stable by the sum of the
    perturbations of the first and third frame vectors. -/
theorem frameE2_perturbation
    (a1 a2 b1 b2 : Vec3)
    (hb1 : b1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    ‖frameE2 b1 b2 - frameE2 a1 a2‖ ≤
      ‖frameE3 b1 b2 - frameE3 a1 a2‖ +
      ‖frameE1 b1 - frameE1 a1‖ := by

  have hE1B : ‖frameE1 b1‖ = 1 := by
    simpa [frameE1] using normalize3_norm b1 hb1

  have hE3A : ‖frameE3 a1 a2‖ = 1 := by
    simpa [frameE3] using
      normalize3_norm (cross3 a1 a2) ha

  have h :=
    crossProduct_perturbation
      (frameE3 a1 a2)
      (frameE3 b1 b2)
      (frameE1 a1)
      (frameE1 b1)

  rw [hE1B, hE3A] at h
  simpa [frameE2, one_mul, mul_one] using h
