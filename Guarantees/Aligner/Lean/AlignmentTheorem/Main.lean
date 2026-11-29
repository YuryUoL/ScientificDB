import Mathlib
import AlignmentTheorem.PointCloud
import AlignmentTheorem.Matching
import AlignmentTheorem.CenteringError
import AlignmentTheorem.CandidateRotation
import AlignmentTheorem.CandidateRotationBound
import AlignmentTheorem.FrameNondegeneracy
import AlignmentTheorem.FrameDeterminant

/-!
# Final alignment theorem

Transfers a matching-error bound from the original point clouds
to their centered versions, then bounds the error of the
candidate frame-induced rotation and translation.

Main results:
* `original_cloud_candidate_alignment_bound` : pointwise bound with the
  sharp constants `2 + 9√2 ρ²/Δ + (4+4√2) ρ/‖a₁‖`.
* `original_cloud_candidate_alignment_bound_simplified` : pointwise bound
  `(2 + 23 ρ²/Δ) ε`.
* `candidateBottleneck_le` : the bottleneck (max over points) version.
* `candidate_rotation_matrix_orthogonal` : the candidate matrix is orthogonal.
* `exists_orthogonal_candidate_alignment` : an orthogonal candidate with the
  bottleneck bound exists.
-/

/-- The candidate translation that aligns the centroids of the two clouds.
The rotation is built from the anchors `i₁, i₂` of `A` and their
matched counterparts `π i₁, π i₂` in `B`. -/
noncomputable def candidateTranslation
    {n : ℕ}
    (A B : PointCloud n)
    (i₁ i₂ : Fin n)
    (π : Equiv.Perm (Fin n)) : Vec3 :=
  cloudCentroid B -
    candidateRotation
      (centeredCloud A i₁)
      (centeredCloud A i₂)
      (centeredCloud B (π i₁))
      (centeredCloud B (π i₂))
      (cloudCentroid A)

/-- Pointwise alignment error of the candidate rigid transformation. -/
noncomputable def candidateMatchingError
    {n : ℕ}
    (A B : PointCloud n)
    (i₁ i₂ : Fin n)
    (π : Equiv.Perm (Fin n))
    (i : Fin n) : ℝ :=
  ‖candidateRotation
      (centeredCloud A i₁)
      (centeredCloud A i₂)
      (centeredCloud B (π i₁))
      (centeredCloud B (π i₂))
      (A i)
    + candidateTranslation A B i₁ i₂ π
    - B (π i)‖

/-- Bottleneck distance (maximum pointwise error) of the candidate. -/
noncomputable def candidateBottleneck
    {n : ℕ}
    (A B : PointCloud n)
    (i₁ i₂ : Fin n)
    (π : Equiv.Perm (Fin n)) : ℝ :=
  ⨆ i : Fin n, candidateMatchingError A B i₁ i₂ π i

/-! ## Centroid identities -/

/-- A constant sum over `Fin n` is `n` times the constant (real scalar). -/
theorem sum_const_vec3 {n : ℕ} (v : Vec3) :
    ∑ _i : Fin n, v = (n : ℝ) • v := by
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin]
  exact (Nat.cast_smul_eq_nsmul ℝ n v).symm

/-- The sum of the points equals the number of points multiplied
by the centroid, provided the centered cloud has zero sum. -/
theorem pointCloud_sum_eq_card_smul_centroid
    {n : ℕ}
    (P : PointCloud n)
    (hcenter : IsCentered (centeredCloud P)) :
    ∑ i : Fin n, P i =
      (n : ℝ) • cloudCentroid P := by
  have h : ∑ i : Fin n, centeredCloud P i = 0 := hcenter
  simp only [centeredCloud, centeredPoint,
    Finset.sum_sub_distrib] at h
  rw [sum_const_vec3] at h
  exact sub_eq_zero.mp h

/-- Subtracting the centroid always produces a centered cloud
(when the cloud is nonempty). -/
theorem centeredCloud_isCentered
    {n : ℕ}
    (P : PointCloud n)
    (hn : 0 < n) :
    IsCentered (centeredCloud P) := by
  have hn' : (n : ℝ) ≠ 0 := by exact_mod_cast hn.ne'
  show ∑ i : Fin n, centeredCloud P i = 0
  simp only [centeredCloud, centeredPoint, Finset.sum_sub_distrib]
  rw [sum_const_vec3]
  simp only [cloudCentroid, smul_smul, mul_inv_cancel₀ hn', one_smul,
    sub_self]

/-- The translation error is bounded by the matching error
when both centered clouds have zero sum. -/
theorem centroid_adjusted_translation_bound
    {n : ℕ}
    (A B : PointCloud n)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (t : Vec3)
    (ε : ℝ)
    (hn : 0 < n)
    (hε : 0 ≤ ε)
    (hAcenter : IsCentered (centeredCloud A))
    (hBcenter : IsCentered (centeredCloud B))
    (hmatch : HasMatchingError A B π R t ε) :
    ‖R (cloudCentroid A) + t - cloudCentroid B‖ ≤ ε := by
  have hsumA :=
    pointCloud_sum_eq_card_smul_centroid A hAcenter
  have hsumB0 :=
    pointCloud_sum_eq_card_smul_centroid B hBcenter
  have hsumB :
      ∑ i : Fin n, B (π i) =
        (n : ℝ) • cloudCentroid B := by
    rw [Equiv.sum_comp π B]
    exact hsumB0
  have hsum :
      ∑ i : Fin n, matchingResidual A B π R t i =
        (n : ℝ) •
          (R (cloudCentroid A) + t - cloudCentroid B) := by
    have h1 :
        ∑ i : Fin n, matchingResidual A B π R t i =
          R (∑ i : Fin n, A i) + ∑ _i : Fin n, t -
            ∑ i : Fin n, B (π i) := by
      simp only [matchingResidual, Finset.sum_sub_distrib,
        Finset.sum_add_distrib, map_sum]
    rw [h1, hsumA, hsumB, sum_const_vec3, map_smul]
    module
  exact
    centering_error_bound n hn
      (R (cloudCentroid A) + t - cloudCentroid B)
      (matchingResidual A B π R t) ε hε hsum hmatch

/-- Removing the original translation and centering both clouds
increases the matching error by at most a factor of two. -/
theorem centered_matching_error_of_original
    {n : ℕ}
    (A B : PointCloud n)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (t : Vec3)
    (ε : ℝ)
    (hn : 0 < n)
    (hAcenter : IsCentered (centeredCloud A))
    (hBcenter : IsCentered (centeredCloud B))
    (hε : 0 ≤ ε)
    (hmatch : HasMatchingError A B π R t ε) :
    HasCenteredMatchingError
      (centeredCloud A) (centeredCloud B) π R (2 * ε) := by
  have ht :=
    centroid_adjusted_translation_bound
      A B π R t ε hn hε hAcenter hBcenter hmatch
  intro i
  have hi : ‖R (A i) + t - B (π i)‖ ≤ ε := hmatch i
  have hidentity :
      R (centeredCloud A i) - centeredCloud B (π i) =
        (R (A i) + t - B (π i)) -
          (R (cloudCentroid A) + t - cloudCentroid B) := by
    simp only [centeredCloud, centeredPoint, map_sub]
    abel
  change ‖R (centeredCloud A i) - centeredCloud B (π i)‖ ≤ 2 * ε
  rw [hidentity]
  calc
    ‖(R (A i) + t - B (π i)) -
        (R (cloudCentroid A) + t - cloudCentroid B)‖
        ≤ ‖R (A i) + t - B (π i)‖ +
            ‖R (cloudCentroid A) + t - cloudCentroid B‖ :=
      norm_sub_le _ _
    _ ≤ ε + ε := add_le_add hi ht
    _ = 2 * ε := by ring

/-! ## Residual identity for any linear map -/

/-- For any linear map `L`, the residual of `x ↦ L x + (c_B - L c_A)`
on original points equals the residual of `L` on centered points. -/
theorem candidate_residual_eq
    {n : ℕ}
    (A B : PointCloud n)
    (π : Equiv.Perm (Fin n))
    (L : Vec3 →ₗ[ℝ] Vec3)
    (i : Fin n) :
    L (A i) + (cloudCentroid B - L (cloudCentroid A)) - B (π i) =
      L (centeredCloud A i) - centeredCloud B (π i) := by
  simp only [centeredCloud, centeredPoint, map_sub]
  abel

/-! ## Generic core estimate -/

/-- Core estimate, stated for abstract vectors so that no definition
needs to be unfolded. `x` and `y` are a centered matched pair. -/
theorem candidate_alignment_core
    (a₁ a₂ b₁ b₂ x y : Vec3)
    (R : Vec3 →ₗ[ℝ] Vec3)
    (rho ε : ℝ)
    (hε : 0 ≤ ε)
    (hrho : 0 < rho)
    (ha : cross3 a₁ a₂ ≠ 0)
    (ha₁norm : ‖a₁‖ ≤ rho)
    (ha₂norm : ‖a₂‖ ≤ rho)
    (hsmall : 2 * ε < ‖cross3 a₁ a₂‖ / (4 * rho))
    (herror1 : ‖b₁ - R a₁‖ ≤ 2 * ε)
    (herror2 : ‖b₂ - R a₂‖ ≤ 2 * ε)
    (hRnorm : ∀ z : Vec3, ‖R z‖ = ‖z‖)
    (hRcross :
      ∀ z w : Vec3,
        R (cross3 z w) = cross3 (R z) (R w))
    (hx : ‖x‖ ≤ rho)
    (hxy : ‖R x - y‖ ≤ 2 * ε) :
    ‖candidateRotation a₁ a₂ b₁ b₂ x - y‖ ≤
      2 * ε +
      rho * (4 * ε / ‖a₁‖) +
      Real.sqrt 2 * rho *
        (4 * ε / ‖a₁‖ +
          9 * rho * ε / ‖cross3 a₁ a₂‖) := by
  have ha₁ : a₁ ≠ 0 := (anchors_nonzero_of_cross_ne_zero a₁ a₂ ha).1
  have heta : 0 ≤ 2 * ε := by linarith
  have heta_le_rho : 2 * ε ≤ rho / 4 :=
    eta_le_rho_div_four a₁ a₂ rho (2 * ε)
      ha₁norm ha₂norm hrho heta hsmall
  have hbound :=
    candidateRotation_pointwise_bound
      a₁ a₂ b₁ b₂ x R rho (2 * ε)
      ha₁ ha ha₁norm ha₂norm hrho heta hsmall heta_le_rho
      herror1 herror2 hRnorm hRcross hx
  have hrot :
      ‖candidateRotation a₁ a₂ b₁ b₂ x - R x‖ ≤
        rho * (4 * ε / ‖a₁‖) +
          Real.sqrt 2 * rho *
            (4 * ε / ‖a₁‖ +
              9 * rho * ε / ‖cross3 a₁ a₂‖) :=
    hbound.trans_eq (by ring)
  have htri :=
    norm_sub_le_norm_sub_add_norm_sub
      (candidateRotation a₁ a₂ b₁ b₂ x) (R x) y
  linarith

/-! ## Main theorem -/

/-- Pointwise error bound for the candidate alignment of the
original point clouds.

The candidate rotation is constructed from two matched anchors
of the centered clouds. The candidate translation aligns their
centroids.
-/
theorem original_cloud_candidate_alignment_bound
    {n : ℕ}
    (A B : PointCloud n)
    (i₁ i₂ : Fin n)
    (_hi : i₁ ≠ i₂)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (t : Vec3)
    (rho ε : ℝ)
    (hn : 0 < n)
    (hε : 0 ≤ ε)
    (hAcenter : IsCentered (centeredCloud A))
    (hBcenter : IsCentered (centeredCloud B))
    (hAradius : HasRadiusBound (centeredCloud A) rho)
    (hrho : 0 < rho)
    (ha :
      cross3 (centeredCloud A i₁)
        (centeredCloud A i₂) ≠ 0)
    (hsmall :
      2 * ε <
        ‖cross3 (centeredCloud A i₁)
          (centeredCloud A i₂)‖ / (4 * rho))
    (hmatch : HasMatchingError A B π R t ε)
    (hRnorm : ∀ y : Vec3, ‖R y‖ = ‖y‖)
    (hRcross :
      ∀ y z : Vec3,
        R (cross3 y z) = cross3 (R y) (R z)) :
    ∀ i : Fin n,
      candidateMatchingError A B i₁ i₂ π i ≤
        2 * ε +
        rho * (4 * ε /
          ‖centeredCloud A i₁‖) +
        Real.sqrt 2 * rho *
          (4 * ε / ‖centeredCloud A i₁‖ +
            9 * rho * ε /
              ‖cross3 (centeredCloud A i₁)
                (centeredCloud A i₂)‖) := by
  have hcentered :=
    centered_matching_error_of_original
      A B π R t ε hn hAcenter hBcenter hε hmatch
  have herror1 :
      ‖centeredCloud B (π i₁) - R (centeredCloud A i₁)‖ ≤ 2 * ε := by
    have h : ‖R (centeredCloud A i₁) - centeredCloud B (π i₁)‖ ≤ 2 * ε :=
      hcentered i₁
    rwa [norm_sub_rev] at h
  have herror2 :
      ‖centeredCloud B (π i₂) - R (centeredCloud A i₂)‖ ≤ 2 * ε := by
    have h : ‖R (centeredCloud A i₂) - centeredCloud B (π i₂)‖ ≤ 2 * ε :=
      hcentered i₂
    rwa [norm_sub_rev] at h
  intro i
  have hxy :
      ‖R (centeredCloud A i) - centeredCloud B (π i)‖ ≤ 2 * ε :=
    hcentered i
  unfold candidateMatchingError candidateTranslation
  rw [candidate_residual_eq A B π]
  exact
    candidate_alignment_core
      (centeredCloud A i₁) (centeredCloud A i₂)
      (centeredCloud B (π i₁)) (centeredCloud B (π i₂))
      (centeredCloud A i) (centeredCloud B (π i))
      R rho ε hε hrho ha (hAradius i₁) (hAradius i₂) hsmall
      herror1 herror2 hRnorm hRcross (hAradius i) hxy

/-! ## Corollary: the simplified `23 ρ² / Δ` bound -/

/-- Real-number inequality turning the sharp constants into `23 ρ²/Δ`.
Uses `Δ ≤ a ρ` (so `ρ/a ≤ ρ²/Δ`) and `13 √2 + 4 < 23`. -/
theorem simplify_bound
    (rho ε a Δ : ℝ)
    (hrho : 0 < rho)
    (hε : 0 ≤ ε)
    (ha : 0 < a)
    (hΔ : 0 < Δ)
    (hΔle : Δ ≤ a * rho) :
    2 * ε + rho * (4 * ε / a) +
        Real.sqrt 2 * rho * (4 * ε / a + 9 * rho * ε / Δ) ≤
      (2 + 23 * rho ^ 2 / Δ) * ε := by
  have hs : Real.sqrt 2 ≤ 1.415 :=
    Real.sqrt_le_iff.mpr ⟨by norm_num, by norm_num⟩
  have hs0 : 0 ≤ Real.sqrt 2 := Real.sqrt_nonneg 2
  have hu0 : 0 ≤ rho * ε / a := by positivity
  have hw0 : 0 ≤ rho ^ 2 * ε / Δ := by positivity
  have huw : rho * ε / a ≤ rho ^ 2 * ε / Δ := by
    rw [div_le_div_iff₀ ha hΔ]
    have h := mul_le_mul_of_nonneg_left hΔle (mul_nonneg hrho.le hε)
    calc
      rho * ε * Δ ≤ rho * ε * (a * rho) := h
      _ = rho ^ 2 * ε * a := by ring
  have key :
      2 * ε + rho * (4 * ε / a) +
          Real.sqrt 2 * rho * (4 * ε / a + 9 * rho * ε / Δ) =
        2 * ε + (4 + 4 * Real.sqrt 2) * (rho * ε / a) +
          9 * Real.sqrt 2 * (rho ^ 2 * ε / Δ) := by
    ring
  have key2 :
      (2 + 23 * rho ^ 2 / Δ) * ε =
        2 * ε + 23 * (rho ^ 2 * ε / Δ) := by
    ring
  rw [key, key2]
  have h3 :=
    mul_le_mul_of_nonneg_left huw
      (by positivity : (0 : ℝ) ≤ 4 + 4 * Real.sqrt 2)
  have h4 := mul_le_mul_of_nonneg_right hs hw0
  nlinarith

/-- Pointwise bound with the simplified constant `2 + 23 ρ²/Δ_A`. -/
theorem original_cloud_candidate_alignment_bound_simplified
    {n : ℕ}
    (A B : PointCloud n)
    (i₁ i₂ : Fin n)
    (hi : i₁ ≠ i₂)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (t : Vec3)
    (rho ε : ℝ)
    (hn : 0 < n)
    (hε : 0 ≤ ε)
    (hAcenter : IsCentered (centeredCloud A))
    (hBcenter : IsCentered (centeredCloud B))
    (hAradius : HasRadiusBound (centeredCloud A) rho)
    (hrho : 0 < rho)
    (ha :
      cross3 (centeredCloud A i₁)
        (centeredCloud A i₂) ≠ 0)
    (hsmall :
      2 * ε <
        ‖cross3 (centeredCloud A i₁)
          (centeredCloud A i₂)‖ / (4 * rho))
    (hmatch : HasMatchingError A B π R t ε)
    (hRnorm : ∀ y : Vec3, ‖R y‖ = ‖y‖)
    (hRcross :
      ∀ y z : Vec3,
        R (cross3 y z) = cross3 (R y) (R z)) :
    ∀ i : Fin n,
      candidateMatchingError A B i₁ i₂ π i ≤
        (2 + 23 * rho ^ 2 /
          ‖cross3 (centeredCloud A i₁)
            (centeredCloud A i₂)‖) * ε := by
  intro i
  have h :=
    original_cloud_candidate_alignment_bound
      A B i₁ i₂ hi π R t rho ε hn hε hAcenter hBcenter hAradius
      hrho ha hsmall hmatch hRnorm hRcross i
  have ha₁ : centeredCloud A i₁ ≠ 0 :=
    (anchors_nonzero_of_cross_ne_zero _ _ ha).1
  have hapos : 0 < ‖centeredCloud A i₁‖ := norm_pos_iff.mpr ha₁
  have hΔpos : 0 < ‖cross3 (centeredCloud A i₁) (centeredCloud A i₂)‖ :=
    norm_pos_iff.mpr ha
  have hΔle :
      ‖cross3 (centeredCloud A i₁) (centeredCloud A i₂)‖ ≤
        ‖centeredCloud A i₁‖ * rho :=
    (crossProduct_norm_le _ _).trans
      (mul_le_mul_of_nonneg_left (hAradius i₂) (norm_nonneg _))
  exact h.trans
    (simplify_bound rho ε _ _ hrho hε hapos hΔpos hΔle)

/-! ## Corollary: bottleneck form -/

/-- The bottleneck distance of the candidate is at most
`(2 + 23 ρ²/Δ_A) ε`. -/
theorem candidateBottleneck_le
    {n : ℕ}
    (A B : PointCloud n)
    (i₁ i₂ : Fin n)
    (hi : i₁ ≠ i₂)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (t : Vec3)
    (rho ε : ℝ)
    (hn : 0 < n)
    (hε : 0 ≤ ε)
    (hAcenter : IsCentered (centeredCloud A))
    (hBcenter : IsCentered (centeredCloud B))
    (hAradius : HasRadiusBound (centeredCloud A) rho)
    (hrho : 0 < rho)
    (ha :
      cross3 (centeredCloud A i₁)
        (centeredCloud A i₂) ≠ 0)
    (hsmall :
      2 * ε <
        ‖cross3 (centeredCloud A i₁)
          (centeredCloud A i₂)‖ / (4 * rho))
    (hmatch : HasMatchingError A B π R t ε)
    (hRnorm : ∀ y : Vec3, ‖R y‖ = ‖y‖)
    (hRcross :
      ∀ y z : Vec3,
        R (cross3 y z) = cross3 (R y) (R z)) :
    candidateBottleneck A B i₁ i₂ π ≤
      (2 + 23 * rho ^ 2 /
        ‖cross3 (centeredCloud A i₁)
          (centeredCloud A i₂)‖) * ε := by
  haveI : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  unfold candidateBottleneck
  exact ciSup_le
    (original_cloud_candidate_alignment_bound_simplified
      A B i₁ i₂ hi π R t rho ε hn hε hAcenter hBcenter hAradius
      hrho ha hsmall hmatch hRnorm hRcross)

/-! ## The candidate is a legitimate (orthogonal) frame change -/

/-- The perturbed anchors give a well-defined frame:
`b₁ ≠ 0` and `b₁ × b₂ ≠ 0`. -/
theorem matched_anchors_nondegenerate
    (a₁ a₂ b₁ b₂ : Vec3)
    (R : Vec3 →ₗ[ℝ] Vec3)
    (rho ε : ℝ)
    (hε : 0 ≤ ε)
    (hrho : 0 < rho)
    (ha : cross3 a₁ a₂ ≠ 0)
    (ha₁norm : ‖a₁‖ ≤ rho)
    (ha₂norm : ‖a₂‖ ≤ rho)
    (hsmall : 2 * ε < ‖cross3 a₁ a₂‖ / (4 * rho))
    (herror1 : ‖b₁ - R a₁‖ ≤ 2 * ε)
    (herror2 : ‖b₂ - R a₂‖ ≤ 2 * ε)
    (hRnorm : ∀ z : Vec3, ‖R z‖ = ‖z‖)
    (hRcross :
      ∀ z w : Vec3,
        R (cross3 z w) = cross3 (R z) (R w)) :
    b₁ ≠ 0 ∧ cross3 b₁ b₂ ≠ 0 := by
  have hcr : cross3 (R a₁) (R a₂) ≠ 0 := by
    rw [← hRcross]
    intro h
    apply ha
    have h2 := hRnorm (cross3 a₁ a₂)
    rw [h, norm_zero] at h2
    exact norm_eq_zero.mp h2.symm
  have hsmall' :
      2 * ε < ‖cross3 (R a₁) (R a₂)‖ / (4 * rho) := by
    rw [← hRcross, hRnorm]
    exact hsmall
  have h1 : ‖R a₁‖ ≤ rho := by
    rw [hRnorm]
    exact ha₁norm
  have h2 : ‖R a₂‖ ≤ rho := by
    rw [hRnorm]
    exact ha₂norm
  have heta : 0 ≤ 2 * ε := by linarith
  exact
    perturbed_frame_well_defined (R a₁) (R a₂) b₁ b₂ rho (2 * ε)
      hcr h1 h2 hrho heta hsmall' herror1 herror2

/-- The candidate rotation matrix `F_b F_aᵀ` is orthogonal. -/
theorem candidate_rotation_matrix_orthogonal
    (a₁ a₂ b₁ b₂ : Vec3)
    (ha₁ : a₁ ≠ 0)
    (ha : cross3 a₁ a₂ ≠ 0)
    (hb₁ : b₁ ≠ 0)
    (hb : cross3 b₁ b₂ ≠ 0) :
    Matrix.transpose (candidateRotationMatrix a₁ a₂ b₁ b₂) *
      candidateRotationMatrix a₁ a₂ b₁ b₂ = 1 := by
  have hA :
      Matrix.transpose (frameMatrix a₁ a₂) * frameMatrix a₁ a₂ = 1 :=
    frameMatrix_transpose_mul_self a₁ a₂ ha₁ ha
  have hB :
      Matrix.transpose (frameMatrix b₁ b₂) * frameMatrix b₁ b₂ = 1 :=
    frameMatrix_transpose_mul_self b₁ b₂ hb₁ hb
  have hA' :
      frameMatrix a₁ a₂ * Matrix.transpose (frameMatrix a₁ a₂) = 1 := by
    first
      | exact mul_eq_one_comm.mp hA
      | exact Matrix.mul_eq_one_comm.mp hA
      | (have hu := Matrix.isUnit_det_of_left_inverse hA
         have h := Matrix.mul_nonsing_inv (frameMatrix a₁ a₂) hu
         rwa [Matrix.inv_eq_left_inv hA] at h)
  unfold candidateRotationMatrix
  rw [Matrix.transpose_mul, Matrix.transpose_transpose,
    Matrix.mul_assoc,
    ← Matrix.mul_assoc (Matrix.transpose (frameMatrix b₁ b₂))
      (frameMatrix b₁ b₂) (Matrix.transpose (frameMatrix a₁ a₂)),
    hB, Matrix.one_mul, hA']

/-- Existence of an orthogonal-matrix rigid motion achieving the
`(2 + 23 ρ²/Δ_A) ε` bottleneck bound. -/
theorem exists_orthogonal_candidate_alignment
    {n : ℕ}
    (A B : PointCloud n)
    (i₁ i₂ : Fin n)
    (hi : i₁ ≠ i₂)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (t : Vec3)
    (rho ε : ℝ)
    (hn : 0 < n)
    (hε : 0 ≤ ε)
    (hAradius : HasRadiusBound (centeredCloud A) rho)
    (hrho : 0 < rho)
    (ha :
      cross3 (centeredCloud A i₁)
        (centeredCloud A i₂) ≠ 0)
    (hsmall :
      2 * ε <
        ‖cross3 (centeredCloud A i₁)
          (centeredCloud A i₂)‖ / (4 * rho))
    (hmatch : HasMatchingError A B π R t ε)
    (hRnorm : ∀ y : Vec3, ‖R y‖ = ‖y‖)
    (hRcross :
      ∀ y z : Vec3,
        R (cross3 y z) = cross3 (R y) (R z)) :
    ∃ (M : Matrix (Fin 3) (Fin 3) ℝ) (s : Vec3),
      Matrix.transpose M * M = 1 ∧
      ∀ j : Fin n,
        ‖matrixLinearMap M (A j) + s - B (π j)‖ ≤
          (2 + 23 * rho ^ 2 /
            ‖cross3 (centeredCloud A i₁)
              (centeredCloud A i₂)‖) * ε := by
  have hAcenter := centeredCloud_isCentered A hn
  have hBcenter := centeredCloud_isCentered B hn
  have hcentered :=
    centered_matching_error_of_original
      A B π R t ε hn hAcenter hBcenter hε hmatch
  have herror1 :
      ‖centeredCloud B (π i₁) - R (centeredCloud A i₁)‖ ≤ 2 * ε := by
    have h : ‖R (centeredCloud A i₁) - centeredCloud B (π i₁)‖ ≤ 2 * ε :=
      hcentered i₁
    rwa [norm_sub_rev] at h
  have herror2 :
      ‖centeredCloud B (π i₂) - R (centeredCloud A i₂)‖ ≤ 2 * ε := by
    have h : ‖R (centeredCloud A i₂) - centeredCloud B (π i₂)‖ ≤ 2 * ε :=
      hcentered i₂
    rwa [norm_sub_rev] at h
  have hnd :=
    matched_anchors_nondegenerate
      (centeredCloud A i₁) (centeredCloud A i₂)
      (centeredCloud B (π i₁)) (centeredCloud B (π i₂))
      R rho ε hε hrho ha (hAradius i₁) (hAradius i₂) hsmall
      herror1 herror2 hRnorm hRcross
  have ha₁ : centeredCloud A i₁ ≠ 0 :=
    (anchors_nonzero_of_cross_ne_zero _ _ ha).1
  refine
    ⟨candidateRotationMatrix
        (centeredCloud A i₁) (centeredCloud A i₂)
        (centeredCloud B (π i₁)) (centeredCloud B (π i₂)),
      candidateTranslation A B i₁ i₂ π,
      candidate_rotation_matrix_orthogonal _ _ _ _ ha₁ ha hnd.1 hnd.2,
      ?_⟩
  intro j
  have h :=
    original_cloud_candidate_alignment_bound_simplified
      A B i₁ i₂ hi π R t rho ε hn hε hAcenter hBcenter hAradius
      hrho ha hsmall hmatch hRnorm hRcross j
  unfold candidateMatchingError at h
  exact h

/-- `R_cand = F_b F_aᵀ`, by definition. -/
theorem candidateRotationMatrix_def
    (a₁ a₂ b₁ b₂ : Vec3) :
    candidateRotationMatrix a₁ a₂ b₁ b₂ =
      frameMatrix b₁ b₂ * Matrix.transpose (frameMatrix a₁ a₂) :=
  rfl

/-- `t_cand = c_B - R_cand c_A`, by definition. -/
theorem candidateTranslation_def
    {n : ℕ}
    (A B : PointCloud n)
    (i₁ i₂ : Fin n)
    (π : Equiv.Perm (Fin n)) :
    candidateTranslation A B i₁ i₂ π =
      cloudCentroid B -
        matrixLinearMap
          (candidateRotationMatrix
            (centeredCloud A i₁) (centeredCloud A i₂)
            (centeredCloud B (π i₁)) (centeredCloud B (π i₂)))
          (cloudCentroid A) := by
  first
    | rfl
    | simp [candidateTranslation, candidateRotation]

/-- Final theorem about the *defined* candidate
`R_cand = F_b F_aᵀ ∈ SO(3)` and `t_cand = c_B - R_cand c_A`. -/
theorem candidate_alignment_final
    {n : ℕ}
    (A B : PointCloud n)
    (i₁ i₂ : Fin n)
    (hi : i₁ ≠ i₂)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (t : Vec3)
    (rho ε : ℝ)
    (hn : 0 < n)
    (hε : 0 ≤ ε)
    (hAradius : HasRadiusBound (centeredCloud A) rho)
    (hrho : 0 < rho)
    (ha :
      cross3 (centeredCloud A i₁)
        (centeredCloud A i₂) ≠ 0)
    (hsmall :
      2 * ε <
        ‖cross3 (centeredCloud A i₁)
          (centeredCloud A i₂)‖ / (4 * rho))
    (hmatch : HasMatchingError A B π R t ε)
    (hRnorm : ∀ y : Vec3, ‖R y‖ = ‖y‖)
    (hRcross :
      ∀ y z : Vec3,
        R (cross3 y z) = cross3 (R y) (R z)) :
    -- R_cand = F_b F_aᵀ
    candidateRotationMatrix
        (centeredCloud A i₁) (centeredCloud A i₂)
        (centeredCloud B (π i₁)) (centeredCloud B (π i₂)) =
      frameMatrix (centeredCloud B (π i₁)) (centeredCloud B (π i₂)) *
        Matrix.transpose
          (frameMatrix (centeredCloud A i₁) (centeredCloud A i₂)) ∧
    -- R_cand ∈ SO(3)
    Matrix.transpose
        (candidateRotationMatrix
          (centeredCloud A i₁) (centeredCloud A i₂)
          (centeredCloud B (π i₁)) (centeredCloud B (π i₂))) *
      candidateRotationMatrix
        (centeredCloud A i₁) (centeredCloud A i₂)
        (centeredCloud B (π i₁)) (centeredCloud B (π i₂)) = 1 ∧
    Matrix.det
        (candidateRotationMatrix
          (centeredCloud A i₁) (centeredCloud A i₂)
          (centeredCloud B (π i₁)) (centeredCloud B (π i₂))) = 1 ∧
    -- t_cand = c_B - R_cand c_A
    candidateTranslation A B i₁ i₂ π =
      cloudCentroid B -
        matrixLinearMap
          (candidateRotationMatrix
            (centeredCloud A i₁) (centeredCloud A i₂)
            (centeredCloud B (π i₁)) (centeredCloud B (π i₂)))
          (cloudCentroid A) ∧
    -- bottleneck bound
    candidateBottleneck A B i₁ i₂ π ≤
      (2 + 23 * rho ^ 2 /
        ‖cross3 (centeredCloud A i₁)
          (centeredCloud A i₂)‖) * ε := by
  have hAcenter := centeredCloud_isCentered A hn
  have hBcenter := centeredCloud_isCentered B hn
  have hcentered :=
    centered_matching_error_of_original
      A B π R t ε hn hAcenter hBcenter hε hmatch
  have herror1 :
      ‖centeredCloud B (π i₁) - R (centeredCloud A i₁)‖ ≤ 2 * ε := by
    have h : ‖R (centeredCloud A i₁) - centeredCloud B (π i₁)‖ ≤ 2 * ε :=
      hcentered i₁
    rwa [norm_sub_rev] at h
  have herror2 :
      ‖centeredCloud B (π i₂) - R (centeredCloud A i₂)‖ ≤ 2 * ε := by
    have h : ‖R (centeredCloud A i₂) - centeredCloud B (π i₂)‖ ≤ 2 * ε :=
      hcentered i₂
    rwa [norm_sub_rev] at h
  have hnd :=
    matched_anchors_nondegenerate
      (centeredCloud A i₁) (centeredCloud A i₂)
      (centeredCloud B (π i₁)) (centeredCloud B (π i₂))
      R rho ε hε hrho ha (hAradius i₁) (hAradius i₂) hsmall
      herror1 herror2 hRnorm hRcross
  have ha₁ : centeredCloud A i₁ ≠ 0 :=
    (anchors_nonzero_of_cross_ne_zero _ _ ha).1
  refine
    ⟨candidateRotationMatrix_def _ _ _ _,
      ?_, ?_,
      candidateTranslation_def A B i₁ i₂ π,
      ?_⟩
  · exact candidate_rotation_matrix_orthogonal _ _ _ _ ha₁ ha hnd.1 hnd.2
  · exact candidateRotationMatrix_det _ _ _ _ ha₁ ha hnd.1 hnd.2
  · exact candidateBottleneck_le A B i₁ i₂ hi π R t rho ε hn hε hAcenter
      hBcenter hAradius hrho ha hsmall hmatch hRnorm hRcross

/-! ## Soundness check

Each of these should print only the standard axioms:
`propext`, `Classical.choice`, `Quot.sound`
(and never `sorryAx`).
-/

#print axioms original_cloud_candidate_alignment_bound
#print axioms original_cloud_candidate_alignment_bound_simplified
#print axioms candidateBottleneck_le
#print axioms candidate_rotation_matrix_orthogonal
#print axioms exists_orthogonal_candidate_alignment
#print axioms frameMatrix_det
#print axioms candidate_alignment_final
