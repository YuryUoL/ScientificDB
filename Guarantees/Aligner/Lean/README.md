# Formal Verification of 3D Point-Cloud Alignment

This project contains a Lean 4 / Mathlib formalization of a conditional alignment-error guarantee for three-dimensional point clouds.

The formalization constructs a candidate rigid transformation from two corresponding anchor vectors. It combines point-cloud centering, orthonormal frame construction, perturbation estimates, and rotation-matrix properties to establish a bound on the resulting alignment error.

## Main Result

The main theorem is defined in `Main.lean`:

`candidate_alignment_final`

It establishes the following properties of the candidate rigid transformation:

- **Frame-induced rotation:** The candidate rotation matrix is \(R_{\mathrm{cand}} = F_B F_A^\mathsf{T}\), where \(F_A\) and \(F_B\) are orthonormal frames constructed from corresponding anchor vectors.
- **Orthogonality:** The rotation matrix satisfies \(R_{\mathrm{cand}}^\mathsf{T}R_{\mathrm{cand}}=I\).
- **Orientation preservation:** Its determinant is \(+1\), so the candidate rotation belongs to \(SO(3)\).
- **Centroid alignment:** The translation is \(t_{\mathrm{cand}}=c_B-R_{\mathrm{cand}}c_A\), where \(c_A\) and \(c_B\) are the point-cloud centroids.
- **Bottleneck alignment guarantee:** The maximum pointwise alignment error satisfies

\[
d_{\mathrm{B}} \leq
\left(2+\frac{23\rho^2}{\Delta_A}\right)\varepsilon,
\]

where \(\rho\) bounds the radius of the centered source point cloud and

\[
\Delta_A =
\left\|
(a_1-c_A)\times(a_2-c_A)
\right\|
\]

measures the nondegeneracy of the selected anchor pair.

## Additional Results

The formalization also establishes:

| Result | Description |
|---|---|
| `original_cloud_candidate_alignment_bound` | Pointwise alignment-error bound with sharper constants. |
| `original_cloud_candidate_alignment_bound_simplified` | Simplified pointwise alignment-error bound. |
| `candidateBottleneck_le` | Bottleneck matching-error bound. |
| `candidate_rotation_matrix_orthogonal` | Orthogonality of the candidate rotation matrix. |
| `exists_orthogonal_candidate_alignment` | Existence of an orthogonal candidate alignment satisfying the error guarantee. |
| `candidate_alignment_final` | Final theorem combining the candidate rotation, translation, and bottleneck guarantee. |

The sharper pointwise estimate is

\[
\begin{aligned}
\|R_{\mathrm{cand}}x-y\|
\leq {} & 2\varepsilon
+\frac{4\rho\varepsilon}{\|a_1\|}\\
&+\sqrt{2}\rho
\left(
\frac{4\varepsilon}{\|a_1\|}
+\frac{9\rho\varepsilon}{\|a_1\times a_2\|}
\right).
\end{aligned}
\]

Here \(a_1\) and \(a_2\) are the centered anchor vectors. The estimate is transferred to the original point clouds using centroid alignment.

## Mathematical Assumptions

The main theorem is conditional on:

1. **Known correspondence:** A permutation specifies the correspondence between the two point clouds.
2. **Ground-truth rigid alignment:** A supplied linear isometry and translation give a matching error bounded by \(\varepsilon\).
3. **Bounded geometry:** The centered source point cloud has radius at most \(\rho\).
4. **Nondegenerate anchors:** The selected anchor vectors have nonzero cross product.
5. **Small perturbation:** The matching error is sufficiently small relative to the cross-product magnitude of the selected anchor vectors.

These assumptions ensure that the candidate frame is well-defined and that its perturbation can be controlled.

## Project Structure

- `Main.lean` — main theorem, candidate transformation, and final alignment-error guarantee.
- `AlignmentTheorem/` — supporting definitions, geometric constructions, intermediate lemmas, and proofs.
- `Visualizations/` — visualizations and diagrams of the formalization.
- `lean_context_for_claude.md` — supplementary development context.
- `lean_summary.txt` — supplementary summary of the formalization.

## Formal Verification

The Lean development includes `#print axioms` checks for the principal theorems.

These checks can be used to inspect the axioms on which the results depend and verify that the proofs do not rely on `sorryAx`.

## Build

Requirements:

- Lean 4.36.0
- Mathlib compatible with Lean 4.36.0

Build the complete project from this directory:

```bash
lake build
```

The Lean version and dependencies are specified by:

- `lean-toolchain`
- `lakefile.toml`
- `lake-manifest.json`

To inspect the axioms of the main results, use:

```lean
#print axioms original_cloud_candidate_alignment_bound
#print axioms original_cloud_candidate_alignment_bound_simplified
#print axioms candidateBottleneck_le
#print axioms candidate_rotation_matrix_orthogonal
#print axioms exists_orthogonal_candidate_alignment
#print axioms candidate_alignment_final
```
