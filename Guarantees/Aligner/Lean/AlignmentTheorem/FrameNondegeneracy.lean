import Mathlib
import AlignmentTheorem.FramePerturbationBounds
import AlignmentTheorem.CrossProduct

/-!
# Frame non-degeneracy

Proves that the perturbed anchors define a valid frame
under the non-degeneracy condition

  eta < ‖a1 × a2‖ / (4 * rho).

In particular, both the first perturbed anchor and the
perturbed cross product are nonzero.
-/

/-- A nonzero cross product implies that both anchors
    are nonzero. -/
theorem anchors_nonzero_of_cross_ne_zero
    (a1 a2 : Vec3)
    (ha : cross3 a1 a2 ≠ 0) :
    a1 ≠ 0 ∧ a2 ≠ 0 := by
  constructor
  · intro h
    apply ha
    simp [h, cross3]
  · intro h
    apply ha
    simp [h, cross3]

/-- The cross-product magnitude is bounded by rho squared. -/
theorem anchor_cross_norm_le_rho_sq
    (a1 a2 : Vec3)
    (rho : ℝ)
    (ha1 : ‖a1‖ ≤ rho)
    (ha2 : ‖a2‖ ≤ rho)
    (hrho : 0 ≤ rho) :
    ‖cross3 a1 a2‖ ≤ rho * rho := by
  calc
    ‖cross3 a1 a2‖ ≤ ‖a1‖ * ‖a2‖ :=
      crossProduct_norm_le a1 a2
    _ ≤ rho * rho := by
      exact mul_le_mul ha1 ha2
        (norm_nonneg _) hrho

/-- The non-degeneracy condition implies eta ≤ rho / 4. -/
theorem eta_le_rho_div_four
    (a1 a2 : Vec3)
    (rho eta : ℝ)
    (ha1 : ‖a1‖ ≤ rho)
    (ha2 : ‖a2‖ ≤ rho)
    (hrho : 0 < rho)
    (heta : 0 ≤ eta)
    (hsmall :
      eta < ‖cross3 a1 a2‖ / (4 * rho)) :
    eta ≤ rho / 4 := by
  have hdelta :=
    anchor_cross_norm_le_rho_sq a1 a2 rho ha1 ha2
      (le_of_lt hrho)
  have hmul :
      eta * (4 * rho) < ‖cross3 a1 a2‖ :=
    (lt_div_iff₀ (by positivity : 0 < 4 * rho)).mp hsmall
  nlinarith

/-- The non-degeneracy condition implies eta < ‖a1‖. -/
theorem eta_lt_anchor_norm
    (a1 a2 : Vec3)
    (rho eta : ℝ)
    (ha1 : ‖a1‖ ≤ rho)
    (ha2 : ‖a2‖ ≤ rho)
    (ha : cross3 a1 a2 ≠ 0)
    (hrho : 0 < rho)
    (heta : 0 ≤ eta)
    (hsmall :
      eta < ‖cross3 a1 a2‖ / (4 * rho)) :
    eta < ‖a1‖ := by
  have hdelta :
      ‖cross3 a1 a2‖ ≤ ‖a1‖ * rho := by
    calc
      ‖cross3 a1 a2‖ ≤ ‖a1‖ * ‖a2‖ :=
        crossProduct_norm_le a1 a2
      _ ≤ ‖a1‖ * rho :=
        mul_le_mul_of_nonneg_left ha2 (norm_nonneg _)
  have hmul :
      eta * (4 * rho) < ‖cross3 a1 a2‖ :=
    (lt_div_iff₀ (by positivity : 0 < 4 * rho)).mp hsmall
  have ha1pos : 0 < ‖a1‖ :=
    norm_pos_iff.mpr
      (anchors_nonzero_of_cross_ne_zero a1 a2 ha).1
  nlinarith

/-- The first perturbed anchor is nonzero. -/
theorem perturbed_anchor_nonzero
    (a1 a2 b1 : Vec3)
    (rho eta : ℝ)
    (ha1 : ‖a1‖ ≤ rho)
    (ha2 : ‖a2‖ ≤ rho)
    (ha : cross3 a1 a2 ≠ 0)
    (hrho : 0 < rho)
    (heta : 0 ≤ eta)
    (hsmall :
      eta < ‖cross3 a1 a2‖ / (4 * rho))
    (herror : ‖b1 - a1‖ ≤ eta) :
    b1 ≠ 0 := by
  have hnorm :=
    eta_lt_anchor_norm a1 a2 rho eta ha1 ha2 ha
      hrho heta hsmall
  intro hb
  have hbound : ‖a1‖ ≤ eta := by
    simpa [hb] using herror
  linarith

/-- The perturbed cross product is nonzero. -/
theorem perturbed_cross_nonzero
    (a1 a2 b1 b2 : Vec3)
    (rho eta : ℝ)
    (ha : cross3 a1 a2 ≠ 0)
    (ha1 : ‖a1‖ ≤ rho)
    (ha2 : ‖a2‖ ≤ rho)
    (hrho : 0 < rho)
    (heta : 0 ≤ eta)
    (hsmall :
      eta < ‖cross3 a1 a2‖ / (4 * rho))
    (herror1 : ‖b1 - a1‖ ≤ eta)
    (herror2 : ‖b2 - a2‖ ≤ eta) :
    cross3 b1 b2 ≠ 0 := by
  have heta_small :
      eta ≤ rho / 4 :=
    eta_le_rho_div_four a1 a2 rho eta
      ha1 ha2 hrho heta hsmall
  have hdelta :
      0 < ‖cross3 a1 a2‖ :=
    norm_pos_iff.mpr ha
  have hcross :=
    anchor_cross_perturbation_bound
      a1 a2 b1 b2 rho eta ha1 ha2
      herror1 herror2 (le_of_lt hrho) heta heta_small
  have hmul :
      eta * (4 * rho) < ‖cross3 a1 a2‖ :=
    (lt_div_iff₀ (by positivity : 0 < 4 * rho)).mp hsmall
  have hstrict :
      9 * rho * eta / 4 < ‖cross3 a1 a2‖ := by
    nlinarith
  intro hb
  have hnorm :
      ‖cross3 b1 b2 - cross3 a1 a2‖ =
        ‖cross3 a1 a2‖ := by
    rw [hb]
    simp
  rw [hnorm] at hcross
  linarith

/-- Both perturbed anchors define a valid frame:
    the first anchor and their cross product are nonzero. -/
theorem perturbed_frame_well_defined
    (a1 a2 b1 b2 : Vec3)
    (rho eta : ℝ)
    (ha : cross3 a1 a2 ≠ 0)
    (ha1 : ‖a1‖ ≤ rho)
    (ha2 : ‖a2‖ ≤ rho)
    (hrho : 0 < rho)
    (heta : 0 ≤ eta)
    (hsmall :
      eta < ‖cross3 a1 a2‖ / (4 * rho))
    (herror1 : ‖b1 - a1‖ ≤ eta)
    (herror2 : ‖b2 - a2‖ ≤ eta) :
    b1 ≠ 0 ∧ cross3 b1 b2 ≠ 0 := by
  constructor
  · exact perturbed_anchor_nonzero
      a1 a2 b1 rho eta ha1 ha2 ha hrho
      heta hsmall herror1
  · exact perturbed_cross_nonzero
      a1 a2 b1 b2 rho eta ha ha1 ha2 hrho
      heta hsmall herror1 herror2
