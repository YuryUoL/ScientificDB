
import Mathlib
import AlignmentTheorem.FrameCoordinates

/-!
# Frame coordinate bounds

Establishes combined bounds on the second and third
coordinates of a vector in an orthonormal three-dimensional
frame.
-/

/-- The first coordinate is bounded by the norm of the vector. -/
theorem frameCoordinate_first_abs_le_norm
    (a1 a2 x : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    |frameCoordinate a1 a2 x 0| ≤ ‖x‖ := by
  exact frameCoordinate_abs_le_norm a1 a2 x ha1 ha 0

/-- The sum of the absolute values of the second and third
coordinates is bounded by sqrt(2) times the vector norm. -/
theorem frameCoordinate_second_third_abs_sum_le
    (a1 a2 x : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    |frameCoordinate a1 a2 x 1| +
      |frameCoordinate a1 a2 x 2| ≤
        Real.sqrt 2 * ‖x‖ := by
  let u := frameVector a1 a2 1
  let v := frameVector a1 a2 2
  let p := frameCoordinate a1 a2 x 1
  let q := frameCoordinate a1 a2 x 2

  have hu : ‖u‖ = 1 :=
    frameVector_norm a1 a2 ha1 ha 1
  have hv : ‖v‖ = 1 :=
    frameVector_norm a1 a2 ha1 ha 2

  have huv : inner ℝ u v = 0 :=
    frameVector_inner a1 a2 ha1 ha 1 2

  have hpu : inner ℝ x u = p := by
    rfl
  have hqv : inner ℝ x v = q := by
    rfl

  have hpu' : inner ℝ u x = p := by
    rw [real_inner_comm]
    exact hpu

  have hqv' : inner ℝ v x = q := by
    rw [real_inner_comm]
    exact hqv

  have huu : inner ℝ u u = 1 := by
    rw [real_inner_self_eq_norm_sq, hu]
    norm_num

  have hvv : inner ℝ v v = 1 := by
    rw [real_inner_self_eq_norm_sq, hv]
    norm_num

  have huv' : inner ℝ v u = 0 := by
    rw [real_inner_comm]
    exact huv

  have hprojection :
      0 ≤ inner ℝ (x - p • u - q • v)
        (x - p • u - q • v) := by
    rw [real_inner_self_eq_norm_sq]
    positivity

  have hexpand :
      inner ℝ (x - p • u - q • v)
        (x - p • u - q • v) =
        ‖x‖ ^ 2 - p ^ 2 - q ^ 2 := by
    simp only [
      inner_sub_left,
      inner_sub_right,
      inner_smul_left,
      inner_smul_right
    ]
    simp only [
      hpu,
      hqv,
      hpu',
      hqv',
      huv,
      huv',
      huu,
      hvv,
      real_inner_self_eq_norm_sq
    ]
    <;> ring_nf

  have hsum_squares : p ^ 2 + q ^ 2 ≤ ‖x‖ ^ 2 := by
    rw [hexpand] at hprojection
    nlinarith

  have habs :
      (|p| + |q|) ^ 2 ≤ 2 * ‖x‖ ^ 2 := by
    have hp : |p| ^ 2 = p ^ 2 := sq_abs p
    have hq : |q| ^ 2 = q ^ 2 := sq_abs q
    nlinarith [sq_nonneg (|p| - |q|)]

  have hsqrt : 0 ≤ Real.sqrt 2 :=
    Real.sqrt_nonneg 2

  have hsqrt_sq : (Real.sqrt 2) ^ 2 = 2 := by
    exact Real.sq_sqrt (by norm_num)

  have hn : 0 ≤ ‖x‖ :=
    norm_nonneg x

  have hA : 0 ≤ |p| + |q| :=
    add_nonneg (abs_nonneg p) (abs_nonneg q)

  have hB : 0 ≤ Real.sqrt 2 * ‖x‖ :=
    mul_nonneg hsqrt hn

  have hB_sq :
      (Real.sqrt 2 * ‖x‖) ^ 2 =
        2 * ‖x‖ ^ 2 := by
    rw [mul_pow, hsqrt_sq]

  have hresult :
      |p| + |q| ≤ Real.sqrt 2 * ‖x‖ := by
    nlinarith [habs, hA, hB, hB_sq]

  change |p| + |q| ≤ Real.sqrt 2 * ‖x‖
  exact hresult

/-- The weighted sum of the three absolute coordinates is
bounded by the estimate used in the rotation error proof. -/
theorem frameCoordinate_weighted_bound
    (a1 a2 x : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (E1 E2 E3 rho : ℝ)
    (hE1 : 0 ≤ E1)
    (hE2 : 0 ≤ E2)
    (hE23 : E3 ≤ E2)
    (hx : ‖x‖ ≤ rho) :
    |frameCoordinate a1 a2 x 0| * E1 +
      |frameCoordinate a1 a2 x 1| * E2 +
      |frameCoordinate a1 a2 x 2| * E3 ≤
        rho * E1 + Real.sqrt 2 * rho * E2 := by
  have h0 :=
    frameCoordinate_first_abs_le_norm a1 a2 x ha1 ha

  have h12 :=
    frameCoordinate_second_third_abs_sum_le a1 a2 x ha1 ha

  have hfirst :
      |frameCoordinate a1 a2 x 0| * E1 ≤ rho * E1 := by
    exact mul_le_mul_of_nonneg_right
      (le_trans h0 hx) hE1

  have hsecond :
      (|frameCoordinate a1 a2 x 1| +
       |frameCoordinate a1 a2 x 2|) * E2 ≤
        (Real.sqrt 2 * rho) * E2 := by
    apply mul_le_mul_of_nonneg_right _ hE2
    exact le_trans h12
      (mul_le_mul_of_nonneg_left hx (Real.sqrt_nonneg 2))

  have hthird :
      |frameCoordinate a1 a2 x 2| * E3 ≤
        |frameCoordinate a1 a2 x 2| * E2 := by
    exact mul_le_mul_of_nonneg_left
      hE23 (abs_nonneg _)

  have hcombine :
      |frameCoordinate a1 a2 x 0| * E1 +
        |frameCoordinate a1 a2 x 1| * E2 +
        |frameCoordinate a1 a2 x 2| * E3 ≤
        |frameCoordinate a1 a2 x 0| * E1 +
        |frameCoordinate a1 a2 x 1| * E2 +
        |frameCoordinate a1 a2 x 2| * E2 := by
    exact add_le_add
      (le_refl
        (|frameCoordinate a1 a2 x 0| * E1 +
         |frameCoordinate a1 a2 x 1| * E2))
      hthird

  calc
    |frameCoordinate a1 a2 x 0| * E1 +
        |frameCoordinate a1 a2 x 1| * E2 +
        |frameCoordinate a1 a2 x 2| * E3
        ≤ |frameCoordinate a1 a2 x 0| * E1 +
          |frameCoordinate a1 a2 x 1| * E2 +
          |frameCoordinate a1 a2 x 2| * E2 :=
            hcombine
    _ = |frameCoordinate a1 a2 x 0| * E1 +
        (|frameCoordinate a1 a2 x 1| +
         |frameCoordinate a1 a2 x 2|) * E2 := by
          ring
    _ ≤ rho * E1 + (Real.sqrt 2 * rho) * E2 :=
          add_le_add hfirst hsecond
    _ = rho * E1 + Real.sqrt 2 * rho * E2 := by
          ring
