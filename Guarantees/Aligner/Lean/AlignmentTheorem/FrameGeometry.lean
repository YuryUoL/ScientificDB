
import Mathlib
import AlignmentTheorem.FramePerturbation
import AlignmentTheorem.CrossProduct

/-!
# Frame geometry

Establishes norm and orthogonality properties of the frame
vectors constructed from two non-collinear anchors.
-/

/-- The first frame vector has norm one. -/
theorem frameE1_norm
    (a1 : Vec3)
    (ha1 : a1 ≠ 0) :
    ‖frameE1 a1‖ = 1 := by
  simpa [frameE1] using normalize3_norm a1 ha1

/-- The third frame vector has norm one when the anchors
    are non-collinear. -/
theorem frameE3_norm
    (a1 a2 : Vec3)
    (ha : cross3 a1 a2 ≠ 0) :
    ‖frameE3 a1 a2‖ = 1 := by
  simpa [frameE3] using normalize3_norm (cross3 a1 a2) ha

/-- The second frame vector has norm at most one. -/
theorem frameE2_norm_le_one
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    ‖frameE2 a1 a2‖ ≤ 1 := by
  have hE1 : ‖frameE1 a1‖ = 1 :=
    frameE1_norm a1 ha1
  have hE3 : ‖frameE3 a1 a2‖ = 1 :=
    frameE3_norm a1 a2 ha
  calc
    ‖frameE2 a1 a2‖
        = ‖cross3 (frameE3 a1 a2) (frameE1 a1)‖ := by
          rfl
    _ ≤ ‖frameE3 a1 a2‖ * ‖frameE1 a1‖ :=
          crossProduct_norm_le _ _
    _ = 1 := by rw [hE3, hE1]; norm_num

/-- The cross product is orthogonal to its first argument. -/
theorem cross3_inner_left (x y : Vec3) :
    inner ℝ x (cross3 x y) = 0 := by
  rw [PiLp.inner_apply]
  simp [Fin.sum_univ_succ, cross3, crossProduct]
  ring

/-- The cross product is orthogonal to its second argument. -/
theorem cross3_inner_right (x y : Vec3) :
    inner ℝ y (cross3 x y) = 0 := by
  rw [PiLp.inner_apply]
  simp [Fin.sum_univ_succ, cross3, crossProduct]
  ring

/-- The second frame vector has norm exactly one. -/
theorem frameE2_norm
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    ‖frameE2 a1 a2‖ = 1 := by
  have hE1 : ‖frameE1 a1‖ = 1 :=
    frameE1_norm a1 ha1
  have hE3 : ‖frameE3 a1 a2‖ = 1 :=
    frameE3_norm a1 a2 ha
  have horth :
      inner ℝ (frameE3 a1 a2) (frameE1 a1) = 0 := by
    rw [PiLp.inner_apply]
    simp [Fin.sum_univ_succ, frameE3, frameE1, normalize3,
      cross3, crossProduct]
    ring
  have hangle :
      InnerProductGeometry.angle
        (frameE3 a1 a2) (frameE1 a1) = Real.pi / 2 :=
    (InnerProductGeometry.inner_eq_zero_iff_angle_eq_pi_div_two
      (frameE3 a1 a2) (frameE1 a1)).mp horth
  have hnorm :
      ‖cross3 (frameE3 a1 a2) (frameE1 a1)‖ =
        ‖frameE3 a1 a2‖ * ‖frameE1 a1‖ := by
    rw [cross3, InnerProductGeometry.norm_ofLp_crossProduct]
    rw [hangle]
    simp
  simpa [frameE2, hE1, hE3] using hnorm

/-- The first and third frame vectors are nonzero. -/
theorem frameE1_frameE3_nonzero
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    frameE1 a1 ≠ 0 ∧ frameE3 a1 a2 ≠ 0 := by
  constructor
  · intro h
    have hnorm := frameE1_norm a1 ha1
    rw [h] at hnorm
    simp at hnorm
  · intro h
    have hnorm := frameE3_norm a1 a2 ha
    rw [h] at hnorm
    simp at hnorm

/-- The first and third frame vectors are orthogonal. -/
theorem frameE1_frameE3_orthogonal
    (a1 a2 : Vec3) :
    inner ℝ (frameE1 a1) (frameE3 a1 a2) = 0 := by
  rw [real_inner_comm]
  unfold frameE1 frameE3 normalize3
  rw [PiLp.inner_apply]
  simp [Fin.sum_univ_succ, cross3, crossProduct]
  ring

/-- The first and second frame vectors are orthogonal. -/
theorem frameE1_frameE2_orthogonal
    (a1 a2 : Vec3) :
    inner ℝ (frameE1 a1) (frameE2 a1 a2) = 0 := by
  rw [frameE2]
  exact cross3_inner_right
    (frameE3 a1 a2)
    (frameE1 a1)

/-- The second and third frame vectors are orthogonal. -/
theorem frameE2_frameE3_orthogonal
    (a1 a2 : Vec3) :
    inner ℝ (frameE2 a1 a2) (frameE3 a1 a2) = 0 := by
  rw [real_inner_comm, frameE2]
  exact cross3_inner_left
    (frameE3 a1 a2)
    (frameE1 a1)

/-- The frame is constructed with e2 = e3 × e1. -/
theorem frameE3_cross_frameE1
    (a1 a2 : Vec3) :
    cross3 (frameE3 a1 a2) (frameE1 a1) =
      frameE2 a1 a2 := by
  rfl

/-- Vector triple-product identity:
    x × (y × z) = (x · z)y - (x · y)z. -/
theorem cross3_triple_product
    (x y z : Vec3) :
    cross3 x (cross3 y z) =
      inner ℝ x z • y - inner ℝ x y • z := by
  ext i
  fin_cases i
  · simp [cross3, crossProduct, PiLp.inner_apply,
      Fin.sum_univ_succ]
    ring
  · simp [cross3, crossProduct, PiLp.inner_apply,
      Fin.sum_univ_succ]
    ring
  · simp [cross3, crossProduct, PiLp.inner_apply,
      Fin.sum_univ_succ]
    ring


/-- The frame has positive (right-handed) orientation. -/
theorem frameE1_cross_frameE2
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    cross3 (frameE1 a1) (frameE2 a1 a2) =
      frameE3 a1 a2 := by
  have hE1 : ‖frameE1 a1‖ = 1 :=
    frameE1_norm a1 ha1
  have horth :
      inner ℝ (frameE1 a1) (frameE3 a1 a2) = 0 :=
    frameE1_frameE3_orthogonal a1 a2
  have hself :
      inner ℝ (frameE1 a1) (frameE1 a1) = 1 := by
    rw [real_inner_self_eq_norm_sq, hE1]
    norm_num
  rw [frameE2]
  rw [cross3_triple_product]
  rw [hself, horth]
  simp
