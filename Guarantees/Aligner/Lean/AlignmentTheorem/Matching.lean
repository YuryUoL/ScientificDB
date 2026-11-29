import Mathlib
import AlignmentTheorem.PointCloud

/-!
# Point-cloud matching

Defines permutation-based correspondences, matching residuals,
and uniform matching-error assumptions.
-/

/-- The residual of a matched pair under a rigid motion. -/
def matchingResidual
    {n : ℕ}
    (A B : PointCloud n)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (t : Vec3)
    (i : Fin n) : Vec3 :=
  R (A i) + t - B (π i)

/-- Every matched pair has error at most epsilon. -/
def HasMatchingError
    {n : ℕ}
    (A B : PointCloud n)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (t : Vec3)
    (ε : ℝ) : Prop :=
  ∀ i : Fin n,
    ‖matchingResidual A B π R t i‖ ≤ ε

/-- The centered residual of a matched pair. -/
def centeredMatchingResidual
    {n : ℕ}
    (A B : PointCloud n)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (i : Fin n) : Vec3 :=
  R (A i) - B (π i)

/-- Every centered matched pair has error at most eta. -/
def HasCenteredMatchingError
    {n : ℕ}
    (A B : PointCloud n)
    (π : Equiv.Perm (Fin n))
    (R : Vec3 →ₗ[ℝ] Vec3)
    (η : ℝ) : Prop :=
  ∀ i : Fin n,
    ‖centeredMatchingResidual A B π R i‖ ≤ η

/-- The second cloud's point matched to the first anchor. -/
def matchedAnchor1
    {n : ℕ}
    (B : PointCloud n)
    (π : Equiv.Perm (Fin n))
    (i₁ : Fin n) : Vec3 :=
  B (π i₁)

/-- The second cloud's point matched to the second anchor. -/
def matchedAnchor2
    {n : ℕ}
    (B : PointCloud n)
    (π : Equiv.Perm (Fin n))
    (i₂ : Fin n) : Vec3 :=
  B (π i₂)
