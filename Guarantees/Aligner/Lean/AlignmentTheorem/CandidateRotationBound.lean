
import Mathlib
import AlignmentTheorem.CandidateRotation
import AlignmentTheorem.FrameRotation
import AlignmentTheorem.FramePerturbationBounds
import AlignmentTheorem.FrameCoordinateBounds
import AlignmentTheorem.FrameCoordinates
import AlignmentTheorem.FrameNondegeneracy
import AlignmentTheorem.RotationBound

/-!
# Candidate rotation error bound

Bounds the pointwise difference between the candidate rotation
constructed from two perturbed anchors and the ground-truth
rotation.
-/

theorem candidateRotation_pointwise_bound
    (a1 a2 b1 b2 x : Vec3)
    (R : Vec3 →ₗ[ℝ] Vec3)
    (rho eta : ℝ)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (ha1_norm : ‖a1‖ ≤ rho)
    (ha2_norm : ‖a2‖ ≤ rho)
    (hrho : 0 < rho)
    (heta : 0 ≤ eta)
    (heta_small :
      eta < ‖cross3 a1 a2‖ / (4 * rho))
    (heta_le_rho : eta ≤ rho / 4)
    (herror1 : ‖b1 - R a1‖ ≤ eta)
    (herror2 : ‖b2 - R a2‖ ≤ eta)
    (hRnorm : ∀ y : Vec3, ‖R y‖ = ‖y‖)
    (hRcross :
      ∀ y z : Vec3,
        R (cross3 y z) = cross3 (R y) (R z))
    (hx : ‖x‖ ≤ rho) :
    ‖candidateRotation a1 a2 b1 b2 x - R x‖ ≤
      rho * (2 * eta / ‖a1‖) +
        Real.sqrt 2 * rho *
          (2 * eta / ‖a1‖ +
            9 * rho * eta /
              (2 * ‖cross3 a1 a2‖)) := by

  have ha1R : R a1 ≠ 0 := by
    intro hzero
    apply ha1
    apply norm_eq_zero.mp
    calc
      ‖a1‖ = ‖R a1‖ := (hRnorm a1).symm
      _ = 0 := by simp [hzero]

  have haR : cross3 (R a1) (R a2) ≠ 0 := by
    intro hzero
    apply ha
    apply norm_eq_zero.mp
    calc
      ‖cross3 a1 a2‖ =
          ‖R (cross3 a1 a2)‖ :=
            (hRnorm (cross3 a1 a2)).symm
      _ = ‖cross3 (R a1) (R a2)‖ := by
            rw [hRcross]
      _ = 0 := by simp [hzero]

  have hcrossnorm :
      ‖cross3 (R a1) (R a2)‖ =
        ‖cross3 a1 a2‖ := by
    calc
      ‖cross3 (R a1) (R a2)‖ =
          ‖R (cross3 a1 a2)‖ := by
            rw [← hRcross]
      _ = ‖cross3 a1 a2‖ := hRnorm _

  have ha1R_norm : ‖R a1‖ ≤ rho := by
    rw [hRnorm]
    exact ha1_norm

  have ha2R_norm : ‖R a2‖ ≤ rho := by
    rw [hRnorm]
    exact ha2_norm

  have hsmallR :
      eta <
        ‖cross3 (R a1) (R a2)‖ / (4 * rho) := by
    rw [hcrossnorm]
    exact heta_small

  have hwell :=
    perturbed_frame_well_defined
      (R a1) (R a2) b1 b2 rho eta
      haR ha1R_norm ha2R_norm hrho heta
      hsmallR herror1 herror2

  have hb1 : b1 ≠ 0 := hwell.1
  have hb : cross3 b1 b2 ≠ 0 := hwell.2

  have hE1 :
      ‖frameE1 b1 - frameE1 (R a1)‖ ≤
        2 * eta / ‖a1‖ := by
    have h :=
      frameE1_perturbation_bound
        (R a1) b1 eta ha1R hb1 heta herror1
    simpa only [hRnorm a1] using h

  have hE3 :
      ‖frameE3 b1 b2 - frameE3 (R a1) (R a2)‖ ≤
        9 * rho * eta /
          (2 * ‖cross3 a1 a2‖) := by
    have h :=
      frameE3_perturbation_bound
        (R a1) (R a2) b1 b2 rho eta
        haR hb ha1R_norm ha2R_norm
        herror1 herror2
        (le_of_lt hrho) heta heta_le_rho
    rw [hcrossnorm] at h
    exact h

  have hE2 :
      ‖frameE2 b1 b2 - frameE2 (R a1) (R a2)‖ ≤
        2 * eta / ‖a1‖ +
          9 * rho * eta /
            (2 * ‖cross3 a1 a2‖) := by
    have h :=
      frameE2_perturbation_bound
        (R a1) (R a2) b1 b2 rho eta
        ha1R hb1 hb haR
        ha1R_norm ha2R_norm
        herror1 herror2
        (le_of_lt hrho) heta heta_le_rho
    rw [hcrossnorm] at h
    simpa only [hRnorm a1] using h

  have hE1_nonneg :
      0 ≤ 2 * eta / ‖a1‖ := by
    positivity

  have hE3_nonneg :
      0 ≤ 9 * rho * eta /
        (2 * ‖cross3 a1 a2‖) := by
    have hden : 0 < 2 * ‖cross3 a1 a2‖ :=
      mul_pos (by norm_num)
        (norm_pos_iff.mpr ha)
    positivity

  let E1 : ℝ := 2 * eta / ‖a1‖
  let E3 : ℝ :=
    9 * rho * eta / (2 * ‖cross3 a1 a2‖)
  let E2 : ℝ := E1 + E3

  have hE1' : 0 ≤ E1 := hE1_nonneg
  have hE3' : 0 ≤ E3 := hE3_nonneg

  have hE2' : 0 ≤ E2 := by
    dsimp [E2]
    positivity

  have hE3E2 : E3 ≤ E2 := by
    dsimp [E2]
    linarith [hE1']

  have hE1_bound :
      ‖frameE1 b1 - frameE1 (R a1)‖ ≤ E1 := by
    exact hE1

  have hE2_bound :
      ‖frameE2 b1 b2 -
        frameE2 (R a1) (R a2)‖ ≤ E2 := by
    exact hE2

  have hE3_bound :
      ‖frameE3 b1 b2 -
        frameE3 (R a1) (R a2)‖ ≤ E3 := by
    exact hE3

  have hcoordinates :=
    frameCoordinates_reconstruct a1 a2 x ha1 ha

  let c1 := frameCoordinate a1 a2 x 0
  let c2 := frameCoordinate a1 a2 x 1
  let c3 := frameCoordinate a1 a2 x 2

  have hx_repr :
      x =
        c1 • frameE1 a1 +
        c2 • frameE2 a1 a2 +
        c3 • frameE3 a1 a2 := by
    have hcoordinates_expanded :
        x =
          c1 • frameE1 a1 +
          (c2 • frameE2 a1 a2 +
            c3 • frameE3 a1 a2) := by
      simpa [c1, c2, c3, frameVector, Fin.sum_univ_succ]
        using hcoordinates
    calc
      x =
          c1 • frameE1 a1 +
          (c2 • frameE2 a1 a2 +
            c3 • frameE3 a1 a2) :=
              hcoordinates_expanded
      _ =
          c1 • frameE1 a1 +
          c2 • frameE2 a1 a2 +
          c3 • frameE3 a1 a2 := by
            rw [← add_assoc]

  have hC1 :
      candidateRotation a1 a2 b1 b2 (frameE1 a1) =
        frameE1 b1 := by
    have h :=
      candidateRotation_frameVector
        a1 a2 b1 b2 ha1 ha hb1 hb (0 : Fin 3)
    change
      candidateRotation a1 a2 b1 b2 (frameE1 a1) =
        frameE1 b1 at h
    exact h

  have hC2 :
      candidateRotation a1 a2 b1 b2 (frameE2 a1 a2) =
        frameE2 b1 b2 := by
    have h :=
      candidateRotation_frameVector
        a1 a2 b1 b2 ha1 ha hb1 hb (1 : Fin 3)
    change
      candidateRotation a1 a2 b1 b2 (frameE2 a1 a2) =
        frameE2 b1 b2 at h
    exact h

  have hC3 :
      candidateRotation a1 a2 b1 b2 (frameE3 a1 a2) =
        frameE3 b1 b2 := by
    have h :=
      candidateRotation_frameVector
        a1 a2 b1 b2 ha1 ha hb1 hb (2 : Fin 3)
    change
      candidateRotation a1 a2 b1 b2 (frameE3 a1 a2) =
        frameE3 b1 b2 at h
    exact h

  have hR1 :
      R (frameE1 a1) = frameE1 (R a1) :=
    (frameE1_rotation R hRnorm a1).symm

  have hR2 :
      R (frameE2 a1 a2) =
        frameE2 (R a1) (R a2) :=
    (frameE2_rotation R hRnorm hRcross a1 a2).symm

  have hR3 :
      R (frameE3 a1 a2) =
        frameE3 (R a1) (R a2) :=
    (frameE3_rotation R hRnorm hRcross a1 a2).symm

  have hrotation :=
    rotation_action_bound
      (candidateRotation a1 a2 b1 b2) R
      x
      (frameE1 a1) (frameE2 a1 a2) (frameE3 a1 a2)
      (frameE1 b1) (frameE2 b1 b2) (frameE3 b1 b2)
      (frameE1 (R a1))
      (frameE2 (R a1) (R a2))
      (frameE3 (R a1) (R a2))
      c1 c2 c3
      hx_repr hC1 hC2 hC3 hR1 hR2 hR3

  have hweighted :=
    frameCoordinate_weighted_bound
      a1 a2 x ha1 ha E1 E2 E3 rho
      hE1' hE2' hE3E2 hx

  have hrotationE :
      ‖candidateRotation a1 a2 b1 b2 x - R x‖ ≤
        |c1| * E1 + |c2| * E2 + |c3| * E3 := by
    calc
      ‖candidateRotation a1 a2 b1 b2 x - R x‖
          ≤ |c1| *
              ‖frameE1 b1 - frameE1 (R a1)‖ +
            |c2| *
              ‖frameE2 b1 b2 -
                frameE2 (R a1) (R a2)‖ +
            |c3| *
              ‖frameE3 b1 b2 -
                frameE3 (R a1) (R a2)‖ :=
                hrotation
      _ ≤ |c1| * E1 + |c2| * E2 + |c3| * E3 := by
            exact add_le_add
              (add_le_add
                (mul_le_mul_of_nonneg_left
                  hE1_bound (abs_nonneg c1))
                (mul_le_mul_of_nonneg_left
                  hE2_bound (abs_nonneg c2)))
              (mul_le_mul_of_nonneg_left
                hE3_bound (abs_nonneg c3))

  calc
    ‖candidateRotation a1 a2 b1 b2 x - R x‖
        ≤ |c1| * E1 + |c2| * E2 + |c3| * E3 :=
          hrotationE
    _ ≤ rho * E1 + Real.sqrt 2 * rho * E2 := by
          simpa [c1, c2, c3] using hweighted
    _ = rho * (2 * eta / ‖a1‖) +
        Real.sqrt 2 * rho *
          (2 * eta / ‖a1‖ +
            9 * rho * eta /
              (2 * ‖cross3 a1 a2‖)) := by
          simp [E1, E2, E3]
