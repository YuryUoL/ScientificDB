
import Mathlib
import AlignmentTheorem.CrossProduct

/-!
# Point clouds

Defines finite 3D point clouds, their centroids, centered
coordinates, and basic radius and centering conditions.
-/

/-- A finite point cloud in three-dimensional Euclidean space. -/
abbrev PointCloud (n : ℕ) := Fin n → Vec3

/-- The centroid of a finite point cloud. -/
noncomputable def cloudCentroid
    {n : ℕ}
    (P : PointCloud n) : Vec3 :=
  (n : ℝ)⁻¹ • ∑ i : Fin n, P i

/-- The centered coordinate of a point in a cloud. -/
def centeredPoint
    {n : ℕ}
    (P : PointCloud n)
    (c : Vec3)
    (i : Fin n) : Vec3 :=
  P i - c

/-- The point cloud obtained by subtracting its centroid. -/
noncomputable def centeredCloud
    {n : ℕ}
    (P : PointCloud n) : PointCloud n :=
  fun i => centeredPoint P (cloudCentroid P) i

/-- A point cloud is centered when its coordinate sum is zero. -/
def IsCentered
    {n : ℕ}
    (P : PointCloud n) : Prop :=
  ∑ i : Fin n, P i = 0

/-- Every point of the cloud lies within radius rho of the origin. -/
def HasRadiusBound
    {n : ℕ}
    (P : PointCloud n)
    (rho : ℝ) : Prop :=
  ∀ i : Fin n, ‖P i‖ ≤ rho
