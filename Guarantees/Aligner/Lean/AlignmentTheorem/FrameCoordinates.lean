import Mathlib
import AlignmentTheorem.FrameMatrix

/-!
# Frame coordinates

Defines the coordinates of a vector in an orthonormal frame
and establishes bounds and reconstruction identities.
-/

/-- The coordinate of a vector along one frame vector. -/
noncomputable def frameCoordinate
    (a1 a2 x : Vec3)
    (j : Fin 3) : ℝ :=
  inner ℝ x (frameVector a1 a2 j)

/-- Every frame vector has norm one. -/
theorem frameVector_norm
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (j : Fin 3) :
    ‖frameVector a1 a2 j‖ = 1 := by
  have h := frameVector_inner a1 a2 ha1 ha j j
  rw [real_inner_self_eq_norm_sq] at h
  simp only [if_true] at h
  have hn := norm_nonneg (frameVector a1 a2 j)
  nlinarith

/-- The absolute value of each frame coordinate is bounded
    by the norm of the original vector. -/
theorem frameCoordinate_abs_le_norm
    (a1 a2 x : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (j : Fin 3) :
    |frameCoordinate a1 a2 x j| ≤ ‖x‖ := by
  rw [frameCoordinate]
  calc
    |inner ℝ x (frameVector a1 a2 j)|
        ≤ ‖x‖ * ‖frameVector a1 a2 j‖ :=
          abs_real_inner_le_norm x (frameVector a1 a2 j)
    _ = ‖x‖ := by
          rw [frameVector_norm a1 a2 ha1 ha j]
          ring

/-- Each frame coordinate is bounded above by the norm
    of the original vector. -/
theorem frameCoordinate_le_norm
    (a1 a2 x : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (j : Fin 3) :
    frameCoordinate a1 a2 x j ≤ ‖x‖ := by
  have h := frameCoordinate_abs_le_norm a1 a2 x ha1 ha j
  exact le_trans (le_abs_self _) h

/-- The three frame vectors form an orthonormal family. -/
theorem frameVector_orthonormal
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    Orthonormal ℝ (frameVector a1 a2) := by
  refine ⟨?_, ?_⟩
  · intro i
    exact frameVector_norm a1 a2 ha1 ha i
  · intro i j hij
    rw [frameVector_inner a1 a2 ha1 ha i j]
    simp [hij]

/-- The three frame vectors span the whole three-dimensional space. -/
theorem frameVector_span
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    Submodule.span ℝ (Set.range (frameVector a1 a2)) = ⊤ := by
  have horth := frameVector_orthonormal a1 a2 ha1 ha
  have hli :
      LinearIndependent ℝ (frameVector a1 a2) :=
    Orthonormal.linearIndependent horth
  have hcard :
      Fintype.card (Fin 3) =
        Module.finrank ℝ Vec3 := by
    simp [Vec3, finrank_euclideanSpace]
  exact LinearIndependent.span_eq_top_of_card_eq_finrank
    hli hcard


/-- The three orthonormal frame vectors reconstruct every
    vector in three-dimensional Euclidean space. -/
theorem frameCoordinates_reconstruct
    (a1 a2 x : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    x = ∑ j : Fin 3,
      (frameCoordinate a1 a2 x j) •
        frameVector a1 a2 j := by
  have horth := frameVector_orthonormal a1 a2 ha1 ha
  have hspan := frameVector_span a1 a2 ha1 ha
  let B : OrthonormalBasis (Fin 3) ℝ Vec3 :=
    OrthonormalBasis.mk horth (le_of_eq hspan.symm)
  have hB : ∀ j : Fin 3, B j = frameVector a1 a2 j := by
    have hfun :
        ⇑B = frameVector a1 a2 :=
      OrthonormalBasis.coe_mk horth (le_of_eq hspan.symm)
    intro j
    exact congrFun hfun j
  calc
    x = ∑ j : Fin 3, inner ℝ (B j) x • B j := by
      exact (B.sum_repr' x).symm
    _ = ∑ j : Fin 3,
        (frameCoordinate a1 a2 x j) •
          frameVector a1 a2 j := by
      apply Finset.sum_congr rfl
      intro j hj
      rw [hB j, frameCoordinate, real_inner_comm]
