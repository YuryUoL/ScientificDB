
import Mathlib
import AlignmentTheorem.FramePerturbation
import AlignmentTheorem.FrameGeometry

/-!
# Quantitative frame perturbation bounds

Establishes the explicit first, second, and third column
error bounds used in the near-optimality theorem.
-/

/-- The norm of the perturbed second anchor is bounded by
    rho + eta. -/
theorem perturbed_anchor_norm_bound
    (a2 b2 : Vec3)
    (rho eta : ℝ)
    (ha2 : ‖a2‖ ≤ rho)
    (herror : ‖b2 - a2‖ ≤ eta) :
    ‖b2‖ ≤ rho + eta := by
  have hdecomp : b2 = (b2 - a2) + a2 := by
    abel
  rw [hdecomp]
  calc
    ‖(b2 - a2) + a2‖
        ≤ ‖b2 - a2‖ + ‖a2‖ :=
          norm_add_le _ _
    _ ≤ eta + rho :=
          add_le_add herror ha2
    _ = rho + eta := by ring

/-- Perturbing both anchors changes their cross product
    by at most eta * (2 * rho + eta). -/
theorem anchor_cross_perturbation_rho
    (a1 a2 b1 b2 : Vec3)
    (rho eta : ℝ)
    (ha1 : ‖a1‖ ≤ rho)
    (ha2 : ‖a2‖ ≤ rho)
    (herror1 : ‖b1 - a1‖ ≤ eta)
    (herror2 : ‖b2 - a2‖ ≤ eta)
    (hrho : 0 ≤ rho)
    (heta : 0 ≤ eta) :
    ‖cross3 b1 b2 - cross3 a1 a2‖ ≤
      eta * (2 * rho + eta) := by
  have hb2 :=
    perturbed_anchor_norm_bound a2 b2 rho eta ha2 herror2
  have h :=
    anchor_cross_perturbation a1 a2 b1 b2
  have hfirst :
      ‖b1 - a1‖ * ‖b2‖ ≤ eta * (rho + eta) := by
    calc
      ‖b1 - a1‖ * ‖b2‖
          ≤ eta * ‖b2‖ :=
            mul_le_mul_of_nonneg_right herror1
              (norm_nonneg _)
      _ ≤ eta * (rho + eta) :=
            mul_le_mul_of_nonneg_left hb2 heta
  have hsecond :
      ‖a1‖ * ‖b2 - a2‖ ≤ rho * eta := by
    calc
      ‖a1‖ * ‖b2 - a2‖
          ≤ rho * ‖b2 - a2‖ :=
            mul_le_mul_of_nonneg_right ha1
              (norm_nonneg _)
      _ ≤ rho * eta :=
            mul_le_mul_of_nonneg_left herror2 hrho
  calc
    ‖cross3 b1 b2 - cross3 a1 a2‖
        ≤ ‖b1 - a1‖ * ‖b2‖ +
          ‖a1‖ * ‖b2 - a2‖ := h
    _ ≤ eta * (rho + eta) + rho * eta :=
          add_le_add hfirst hsecond
    _ = eta * (2 * rho + eta) := by ring

/-- If eta is at most rho / 4, the cross-product
    perturbation is bounded by 9 * rho * eta / 4. -/
theorem anchor_cross_perturbation_bound
    (a1 a2 b1 b2 : Vec3)
    (rho eta : ℝ)
    (ha1 : ‖a1‖ ≤ rho)
    (ha2 : ‖a2‖ ≤ rho)
    (herror1 : ‖b1 - a1‖ ≤ eta)
    (herror2 : ‖b2 - a2‖ ≤ eta)
    (hrho : 0 ≤ rho)
    (heta : 0 ≤ eta)
    (heta_small : eta ≤ rho / 4) :
    ‖cross3 b1 b2 - cross3 a1 a2‖ ≤
      9 * rho * eta / 4 := by
  have h :=
    anchor_cross_perturbation_rho
      a1 a2 b1 b2 rho eta ha1 ha2
      herror1 herror2 hrho heta
  have hquad : eta * eta ≤ rho * eta / 4 := by
    nlinarith [
      mul_le_mul_of_nonneg_right heta_small heta
    ]
  calc
    ‖cross3 b1 b2 - cross3 a1 a2‖
        ≤ eta * (2 * rho + eta) := h
    _ = 2 * rho * eta + eta * eta := by ring
    _ ≤ 2 * rho * eta + rho * eta / 4 := by
          exact add_le_add
            (le_refl (2 * rho * eta)) hquad
    _ = 9 * rho * eta / 4 := by ring

/-- First-column perturbation bound:
    E1 = 2 * eta / ‖a1‖. -/
theorem frameE1_perturbation_bound
    (a1 b1 : Vec3)
    (eta : ℝ)
    (ha1 : a1 ≠ 0)
    (hb1 : b1 ≠ 0)
    (heta : 0 ≤ eta)
    (herror : ‖b1 - a1‖ ≤ eta) :
    ‖frameE1 b1 - frameE1 a1‖ ≤
      2 * eta / ‖a1‖ := by
  have hnorm : 0 < ‖a1‖ :=
    norm_pos_iff.mpr ha1
  have h :=
    frameE1_perturbation a1 b1 ha1 hb1
  calc
    ‖frameE1 b1 - frameE1 a1‖
        ≤ 2 * ‖b1 - a1‖ / ‖a1‖ := h
    _ ≤ 2 * eta / ‖a1‖ := by
          apply div_le_div_of_nonneg_right
          · exact mul_le_mul_of_nonneg_left
              herror (by norm_num)
          · exact le_of_lt hnorm

/-- Third-column perturbation bound:
    E3 = 9 * rho * eta / (2 * ‖a1 × a2‖). -/
theorem frameE3_perturbation_bound
    (a1 a2 b1 b2 : Vec3)
    (rho eta : ℝ)
    (ha : cross3 a1 a2 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0)
    (ha1 : ‖a1‖ ≤ rho)
    (ha2 : ‖a2‖ ≤ rho)
    (herror1 : ‖b1 - a1‖ ≤ eta)
    (herror2 : ‖b2 - a2‖ ≤ eta)
    (hrho : 0 ≤ rho)
    (heta : 0 ≤ eta)
    (heta_small : eta ≤ rho / 4) :
    ‖frameE3 b1 b2 - frameE3 a1 a2‖ ≤
      9 * rho * eta /
        (2 * ‖cross3 a1 a2‖) := by
  have hdelta : 0 < ‖cross3 a1 a2‖ :=
    norm_pos_iff.mpr ha
  have hcross :=
    anchor_cross_perturbation_bound
      a1 a2 b1 b2 rho eta ha1 ha2
      herror1 herror2 hrho heta heta_small
  have h :=
    frameE3_perturbation a1 a2 b1 b2 ha hb
  calc
    ‖frameE3 b1 b2 - frameE3 a1 a2‖
        ≤ 2 * ‖cross3 b1 b2 - cross3 a1 a2‖ /
          ‖cross3 a1 a2‖ := h
    _ ≤ 2 * (9 * rho * eta / 4) /
          ‖cross3 a1 a2‖ := by
          apply div_le_div_of_nonneg_right
          · exact mul_le_mul_of_nonneg_left
              hcross (by norm_num)
          · exact le_of_lt hdelta
    _ = 9 * rho * eta /
          (2 * ‖cross3 a1 a2‖) := by ring

/-- Second-column perturbation bound:
    E2 = E1 + E3. -/
theorem frameE2_perturbation_bound
    (a1 a2 b1 b2 : Vec3)
    (rho eta : ℝ)
    (ha1_nonzero : a1 ≠ 0)
    (hb1 : b1 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (ha1 : ‖a1‖ ≤ rho)
    (ha2 : ‖a2‖ ≤ rho)
    (herror1 : ‖b1 - a1‖ ≤ eta)
    (herror2 : ‖b2 - a2‖ ≤ eta)
    (hrho : 0 ≤ rho)
    (heta : 0 ≤ eta)
    (heta_small : eta ≤ rho / 4) :
    ‖frameE2 b1 b2 - frameE2 a1 a2‖ ≤
      2 * eta / ‖a1‖ +
      9 * rho * eta /
        (2 * ‖cross3 a1 a2‖) := by
  have hE1 :
      ‖frameE1 b1 - frameE1 a1‖ ≤
        2 * eta / ‖a1‖ :=
    frameE1_perturbation_bound
      a1 b1 eta ha1_nonzero hb1 heta herror1
  have hE3 :
      ‖frameE3 b1 b2 - frameE3 a1 a2‖ ≤
        9 * rho * eta /
          (2 * ‖cross3 a1 a2‖) :=
    frameE3_perturbation_bound
      a1 a2 b1 b2 rho eta ha hb ha1 ha2
      herror1 herror2 hrho heta heta_small
  have h :=
    frameE2_perturbation a1 a2 b1 b2 hb1 ha
  calc
    ‖frameE2 b1 b2 - frameE2 a1 a2‖
        ≤ ‖frameE3 b1 b2 - frameE3 a1 a2‖ +
          ‖frameE1 b1 - frameE1 a1‖ := h
    _ ≤ 9 * rho * eta /
          (2 * ‖cross3 a1 a2‖) +
        2 * eta / ‖a1‖ :=
          add_le_add hE3 hE1
    _ = 2 * eta / ‖a1‖ +
        9 * rho * eta /
          (2 * ‖cross3 a1 a2‖) := by ring
