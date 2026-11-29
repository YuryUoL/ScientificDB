# LEAN PROJECT CONTEXT FOR CLAUDE

This document contains the project source,
declaration signatures, imports, and diagnostics.

Project root: `/home/yury/Projects/Lean/AlignmentTheorem`
Lean source files: 23

# 1. PROJECT CONFIGURATION

## lean-toolchain

```text
leanprover/lean4:v4.36.0

```


## lakefile.toml

```text
name = "AlignmentTheorem"
version = "0.1.0"
keywords = ["math"]
defaultTargets = ["AlignmentTheorem"]

[leanOptions]
pp.unicode.fun = true
relaxedAutoImplicit = false
weak.linter.mathlibStandardSet = true
maxSynthPendingDepth = 3

[[require]]
name = "mathlib"
scope = "leanprover-community"
rev = "v4.36.0"

[[lean_lib]]
name = "AlignmentTheorem"

```


## lake-manifest.json

```text
{"version": "1.3.0",
 "packagesDir": ".lake/packages",
 "packages":
 [{"url": "https://github.com/leanprover-community/mathlib4",
   "type": "git",
   "subDir": null,
   "scope": "leanprover-community",
   "rev": "fc4f59e577feb1a4956671bc04ac18aaaf8cd842",
   "name": "mathlib",
   "manifestFile": "lake-manifest.json",
   "inputRev": "v4.36.0",
   "inherited": false,
   "configFile": "lakefile.lean"},
  {"url": "https://github.com/leanprover-community/plausible",
   "type": "git",
   "subDir": null,
   "scope": "leanprover-community",
   "rev": "054b228ce0ac61d767c6e71ba73a24728f191b72",
   "name": "plausible",
   "manifestFile": "lake-manifest.json",
   "inputRev": "main",
   "inherited": true,
   "configFile": "lakefile.toml"},
  {"url": "https://github.com/leanprover-community/LeanSearchClient",
   "type": "git",
   "subDir": null,
   "scope": "leanprover-community",
   "rev": "4fb58e749ef3fc0395fe274f6cab70c2ea85f1c9",
   "name": "LeanSearchClient",
   "manifestFile": "lake-manifest.json",
   "inputRev": "main",
   "inherited": true,
   "configFile": "lakefile.toml"},
  {"url": "https://github.com/leanprover-community/import-graph",
   "type": "git",
   "subDir": null,
   "scope": "leanprover-community",
   "rev": "8370c640afcd1cc3fb1cb9bf1560cc66eafee5e0",
   "name": "importGraph",
   "manifestFile": "lake-manifest.json",
   "inputRev": "main",
   "inherited": true,
   "configFile": "lakefile.toml"},
  {"url": "https://github.com/leanprover-community/ProofWidgets4",
   "type": "git",
   "subDir": null,
   "scope": "leanprover-community",
   "rev": "2f0f3520daeac2d9310ff25b7a877a0e5cdaa203",
   "name": "proofwidgets",
   "manifestFile": "lake-manifest.json",
   "inputRev": "main",
   "inherited": true,
   "configFile": "lakefile.lean"},
  {"url": "https://github.com/leanprover-community/aesop",
   "type": "git",
   "subDir": null,
   "scope": "leanprover-community",
   "rev": "66ff77cf0c4c898799e4b94d14db55f7a02d0c5a",
   "name": "aesop",
   "manifestFile": "lake-manifest.json",
   "inputRev": "master",
   "inherited": true,
   "configFile": "lakefile.toml"},
  {"url": "https://github.com/leanprover-community/quote4",
   "type": "git",
   "subDir": null,
   "scope": "leanprover-community",
   "rev": "ff055a2fcc835935e0ae607339b455a5f5896b4b",
   "name": "Qq",
   "manifestFile": "lake-manifest.json",
   "inputRev": "master",
   "inherited": true,
   "configFile": "lakefile.toml"},
  {"url": "https://github.com/leanprover-community/batteries",
   "type": "git",
   "subDir": null,
   "scope": "leanprover-community",
   "rev": "b4b25a3886a16daacaf6615c2eea7170a6e8f458",
   "name": "batteries",
   "manifestFile": "lake-manifest.json",
   "inputRev": "main",
   "inherited": true,
   "configFile": "lakefile.toml"},
  {"url": "https://github.com/leanprover/lean4-cli",
   "type": "git",
   "subDir": null,
   "scope": "leanprover",
   "rev": "50810f72af7618bee62fe9800dc26e806c188703",
   "name": "Cli",
   "manifestFile": "lake-manifest.json",
   "inputRev": "v4.36.0",
   "inherited": true,
   "configFile": "lakefile.toml"}],
 "name": "FirstProof",
 "lakeDir": ".lake",
 "fixedToolchain": false}

```


# 2. FILE OVERVIEW

## AlignmentTheorem/AlignmentTheorem.lean
Declarations: 0
Imports:
- `import AlignmentTheorem.Basic`
- `import AlignmentTheorem.Normalization`
- `import AlignmentTheorem.CrossProduct`
- `import AlignmentTheorem.FramePerturbation`
- `import AlignmentTheorem.RotationBound`
- `import AlignmentTheorem.FinalTheorem`

## AlignmentTheorem/Basic.lean
Declarations: 0
Imports:
- `import Mathlib`
- `import Mathlib`

## AlignmentTheorem/CandidateRotation.lean
Declarations: 9
Imports:
- `import Mathlib`
- `import AlignmentTheorem.FrameMatrix`
- `import AlignmentTheorem.FrameMatrixInverse`
Declarations:
- `def matrixLinearMap` (line 17)
- `def candidateRotationMatrix` (line 30)
- `def candidateRotation` (line 37)
- `theorem frameMatrix_transpose_mulVec_column` (line 45)
- `theorem frameMatrix_mulVec_standard` (line 65)
- `theorem candidateRotation_frameVector` (line 82)
- `theorem candidateRotation_e1` (line 109)
- `theorem candidateRotation_e2` (line 126)
- `theorem candidateRotation_e3` (line 143)

## AlignmentTheorem/CandidateRotationBound.lean
Declarations: 1
Imports:
- `import Mathlib`
- `import AlignmentTheorem.CandidateRotation`
- `import AlignmentTheorem.FrameRotation`
- `import AlignmentTheorem.FramePerturbationBounds`
- `import AlignmentTheorem.FrameCoordinateBounds`
- `import AlignmentTheorem.FrameCoordinates`
- `import AlignmentTheorem.FrameNondegeneracy`
- `import AlignmentTheorem.RotationBound`
Declarations:
- `theorem candidateRotation_pointwise_bound` (line 19)

## AlignmentTheorem/CenteringError.lean
Declarations: 2
Imports:
- `import Mathlib`
Declarations:
- `theorem centering_error_bound` (line 13)
- `theorem centered_matching_error` (line 64)

## AlignmentTheorem/CrossProduct.lean
Declarations: 5
Imports:
- `import Mathlib`
Declarations:
- `abbrev Vec3` (line 10)
- `def cross3` (line 13)
- `theorem crossProduct_norm_le` (line 18)
- `theorem crossProduct_decomposition` (line 27)
- `theorem crossProduct_perturbation` (line 39)

## AlignmentTheorem/FinalTheorem.lean
Declarations: 0
Imports:
- `import Mathlib`

## AlignmentTheorem/FrameCoordinateBounds.lean
Declarations: 3
Imports:
- `import Mathlib`
- `import AlignmentTheorem.FrameCoordinates`
Declarations:
- `theorem frameCoordinate_first_abs_le_norm` (line 14)
- `theorem frameCoordinate_second_third_abs_sum_le` (line 23)
- `theorem frameCoordinate_weighted_bound` (line 136)

## AlignmentTheorem/FrameCoordinates.lean
Declarations: 7
Imports:
- `import Mathlib`
- `import AlignmentTheorem.FrameMatrix`
Declarations:
- `def frameCoordinate` (line 12)
- `theorem frameVector_norm` (line 18)
- `theorem frameCoordinate_abs_le_norm` (line 32)
- `theorem frameCoordinate_le_norm` (line 49)
- `theorem frameVector_orthonormal` (line 59)
- `theorem frameVector_span` (line 72)
- `theorem frameCoordinates_reconstruct` (line 91)

## AlignmentTheorem/FrameGeometry.lean
Declarations: 13
Imports:
- `import Mathlib`
- `import AlignmentTheorem.FramePerturbation`
- `import AlignmentTheorem.CrossProduct`
Declarations:
- `theorem frameE1_norm` (line 14)
- `theorem frameE3_norm` (line 22)
- `theorem frameE2_norm_le_one` (line 29)
- `theorem cross3_inner_left` (line 47)
- `theorem cross3_inner_right` (line 54)
- `theorem frameE2_norm` (line 61)
- `theorem frameE1_frameE3_nonzero` (line 90)
- `theorem frameE1_frameE3_orthogonal` (line 106)
- `theorem frameE1_frameE2_orthogonal` (line 116)
- `theorem frameE2_frameE3_orthogonal` (line 125)
- `theorem frameE3_cross_frameE1` (line 134)
- `theorem cross3_triple_product` (line 142)
- `theorem frameE1_cross_frameE2` (line 160)

## AlignmentTheorem/FrameMatrix.lean
Declarations: 6
Imports:
- `import Mathlib`
- `import AlignmentTheorem.FrameGeometry`
Declarations:
- `def frameVector` (line 12)
- `def frameMatrix` (line 26)
- `theorem frameVector_inner` (line 33)
- `theorem frameMatrix_orthonormal` (line 71)
- `theorem frameMatrix_transpose_mul_self` (line 87)
- `theorem frameMatrix_transpose_left_inverse` (line 98)

## AlignmentTheorem/FrameMatrixInverse.lean
Declarations: 2
Imports:
- `import Mathlib`
- `import AlignmentTheorem.FrameMatrix`
Declarations:
- `theorem frameMatrix_left_inverse` (line 13)
- `theorem frameMatrix_coordinate_recovery` (line 22)

## AlignmentTheorem/FrameNondegeneracy.lean
Declarations: 7
Imports:
- `import Mathlib`
- `import AlignmentTheorem.FramePerturbationBounds`
- `import AlignmentTheorem.CrossProduct`
Declarations:
- `theorem anchors_nonzero_of_cross_ne_zero` (line 19)
- `theorem anchor_cross_norm_le_rho_sq` (line 32)
- `theorem eta_le_rho_div_four` (line 47)
- `theorem eta_lt_anchor_norm` (line 66)
- `theorem perturbed_anchor_nonzero` (line 93)
- `theorem perturbed_cross_nonzero` (line 114)
- `theorem perturbed_frame_well_defined` (line 155)

## AlignmentTheorem/FramePerturbation.lean
Declarations: 9
Imports:
- `import Mathlib`
- `import AlignmentTheorem.CrossProduct`
- `import AlignmentTheorem.Normalization`
Declarations:
- `def normalize3` (line 14)
- `def frameE1` (line 18)
- `def frameE3` (line 22)
- `def frameE2` (line 26)
- `theorem normalize3_norm` (line 30)
- `theorem frameE1_perturbation` (line 39)
- `theorem anchor_cross_perturbation` (line 50)
- `theorem frameE3_perturbation` (line 59)
- `theorem frameE2_perturbation` (line 73)

## AlignmentTheorem/FramePerturbationBounds.lean
Declarations: 6
Imports:
- `import Mathlib`
- `import AlignmentTheorem.FramePerturbation`
- `import AlignmentTheorem.FrameGeometry`
Declarations:
- `theorem perturbed_anchor_norm_bound` (line 15)
- `theorem anchor_cross_perturbation_rho` (line 34)
- `theorem anchor_cross_perturbation_bound` (line 77)
- `theorem frameE1_perturbation_bound` (line 108)
- `theorem frameE3_perturbation_bound` (line 132)
- `theorem frameE2_perturbation_bound` (line 170)

## AlignmentTheorem/FrameRotation.lean
Declarations: 5
Imports:
- `import Mathlib`
- `import AlignmentTheorem.FrameGeometry`
Declarations:
- `theorem normalize3_linear_map` (line 17)
- `theorem frameE1_rotation` (line 27)
- `theorem frameE3_rotation` (line 37)
- `theorem frameE2_rotation` (line 56)
- `theorem frame_rotation_equivariance` (line 84)

## AlignmentTheorem/Main.lean
Declarations: 1
Imports:
- `import AlignmentTheorem`
Declarations:
- `def main` (line 3)

## AlignmentTheorem/Matching.lean
Declarations: 6
Imports:
- `import Mathlib`
- `import AlignmentTheorem.PointCloud`
Declarations:
- `def matchingResidual` (line 12)
- `def HasMatchingError` (line 22)
- `def centeredMatchingResidual` (line 33)
- `def HasCenteredMatchingError` (line 42)
- `def matchedAnchor1` (line 52)
- `def matchedAnchor2` (line 60)

## AlignmentTheorem/Normalization.lean
Declarations: 1
Imports:
- `import Mathlib`
Declarations:
- `theorem normalization_is_lipschitz` (line 14)

## AlignmentTheorem/PointCloud.lean
Declarations: 6
Imports:
- `import Mathlib`
- `import AlignmentTheorem.CrossProduct`
Declarations:
- `abbrev PointCloud` (line 13)
- `def cloudCentroid` (line 16)
- `def centeredPoint` (line 22)
- `def centeredCloud` (line 30)
- `def IsCentered` (line 36)
- `def HasRadiusBound` (line 42)

## AlignmentTheorem/RotationBound.lean
Declarations: 1
Imports:
- `import Mathlib`
- `import AlignmentTheorem.FramePerturbation`
Declarations:
- `theorem rotation_action_bound` (line 24)

## AlignmentTheorem.lean
Declarations: 0
Imports:
- `import AlignmentTheorem.Basic`

## Main.lean
Declarations: 1
Imports:
- `import AlignmentTheorem`
Declarations:
- `def main` (line 3)

# 3. GLOBAL DECLARATION INDEX

| Declaration | Kind | File | Line |
|---|---|---|---:|
| `matrixLinearMap` | def | `AlignmentTheorem/CandidateRotation.lean` | 17 |
| `candidateRotationMatrix` | def | `AlignmentTheorem/CandidateRotation.lean` | 30 |
| `candidateRotation` | def | `AlignmentTheorem/CandidateRotation.lean` | 37 |
| `frameMatrix_transpose_mulVec_column` | theorem | `AlignmentTheorem/CandidateRotation.lean` | 45 |
| `frameMatrix_mulVec_standard` | theorem | `AlignmentTheorem/CandidateRotation.lean` | 65 |
| `candidateRotation_frameVector` | theorem | `AlignmentTheorem/CandidateRotation.lean` | 82 |
| `candidateRotation_e1` | theorem | `AlignmentTheorem/CandidateRotation.lean` | 109 |
| `candidateRotation_e2` | theorem | `AlignmentTheorem/CandidateRotation.lean` | 126 |
| `candidateRotation_e3` | theorem | `AlignmentTheorem/CandidateRotation.lean` | 143 |
| `candidateRotation_pointwise_bound` | theorem | `AlignmentTheorem/CandidateRotationBound.lean` | 19 |
| `centering_error_bound` | theorem | `AlignmentTheorem/CenteringError.lean` | 13 |
| `centered_matching_error` | theorem | `AlignmentTheorem/CenteringError.lean` | 64 |
| `Vec3` | abbrev | `AlignmentTheorem/CrossProduct.lean` | 10 |
| `cross3` | def | `AlignmentTheorem/CrossProduct.lean` | 13 |
| `crossProduct_norm_le` | theorem | `AlignmentTheorem/CrossProduct.lean` | 18 |
| `crossProduct_decomposition` | theorem | `AlignmentTheorem/CrossProduct.lean` | 27 |
| `crossProduct_perturbation` | theorem | `AlignmentTheorem/CrossProduct.lean` | 39 |
| `frameCoordinate_first_abs_le_norm` | theorem | `AlignmentTheorem/FrameCoordinateBounds.lean` | 14 |
| `frameCoordinate_second_third_abs_sum_le` | theorem | `AlignmentTheorem/FrameCoordinateBounds.lean` | 23 |
| `frameCoordinate_weighted_bound` | theorem | `AlignmentTheorem/FrameCoordinateBounds.lean` | 136 |
| `frameCoordinate` | def | `AlignmentTheorem/FrameCoordinates.lean` | 12 |
| `frameVector_norm` | theorem | `AlignmentTheorem/FrameCoordinates.lean` | 18 |
| `frameCoordinate_abs_le_norm` | theorem | `AlignmentTheorem/FrameCoordinates.lean` | 32 |
| `frameCoordinate_le_norm` | theorem | `AlignmentTheorem/FrameCoordinates.lean` | 49 |
| `frameVector_orthonormal` | theorem | `AlignmentTheorem/FrameCoordinates.lean` | 59 |
| `frameVector_span` | theorem | `AlignmentTheorem/FrameCoordinates.lean` | 72 |
| `frameCoordinates_reconstruct` | theorem | `AlignmentTheorem/FrameCoordinates.lean` | 91 |
| `frameE1_norm` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 14 |
| `frameE3_norm` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 22 |
| `frameE2_norm_le_one` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 29 |
| `cross3_inner_left` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 47 |
| `cross3_inner_right` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 54 |
| `frameE2_norm` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 61 |
| `frameE1_frameE3_nonzero` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 90 |
| `frameE1_frameE3_orthogonal` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 106 |
| `frameE1_frameE2_orthogonal` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 116 |
| `frameE2_frameE3_orthogonal` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 125 |
| `frameE3_cross_frameE1` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 134 |
| `cross3_triple_product` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 142 |
| `frameE1_cross_frameE2` | theorem | `AlignmentTheorem/FrameGeometry.lean` | 160 |
| `frameVector` | def | `AlignmentTheorem/FrameMatrix.lean` | 12 |
| `frameMatrix` | def | `AlignmentTheorem/FrameMatrix.lean` | 26 |
| `frameVector_inner` | theorem | `AlignmentTheorem/FrameMatrix.lean` | 33 |
| `frameMatrix_orthonormal` | theorem | `AlignmentTheorem/FrameMatrix.lean` | 71 |
| `frameMatrix_transpose_mul_self` | theorem | `AlignmentTheorem/FrameMatrix.lean` | 87 |
| `frameMatrix_transpose_left_inverse` | theorem | `AlignmentTheorem/FrameMatrix.lean` | 98 |
| `frameMatrix_left_inverse` | theorem | `AlignmentTheorem/FrameMatrixInverse.lean` | 13 |
| `frameMatrix_coordinate_recovery` | theorem | `AlignmentTheorem/FrameMatrixInverse.lean` | 22 |
| `anchors_nonzero_of_cross_ne_zero` | theorem | `AlignmentTheorem/FrameNondegeneracy.lean` | 19 |
| `anchor_cross_norm_le_rho_sq` | theorem | `AlignmentTheorem/FrameNondegeneracy.lean` | 32 |
| `eta_le_rho_div_four` | theorem | `AlignmentTheorem/FrameNondegeneracy.lean` | 47 |
| `eta_lt_anchor_norm` | theorem | `AlignmentTheorem/FrameNondegeneracy.lean` | 66 |
| `perturbed_anchor_nonzero` | theorem | `AlignmentTheorem/FrameNondegeneracy.lean` | 93 |
| `perturbed_cross_nonzero` | theorem | `AlignmentTheorem/FrameNondegeneracy.lean` | 114 |
| `perturbed_frame_well_defined` | theorem | `AlignmentTheorem/FrameNondegeneracy.lean` | 155 |
| `normalize3` | def | `AlignmentTheorem/FramePerturbation.lean` | 14 |
| `frameE1` | def | `AlignmentTheorem/FramePerturbation.lean` | 18 |
| `frameE3` | def | `AlignmentTheorem/FramePerturbation.lean` | 22 |
| `frameE2` | def | `AlignmentTheorem/FramePerturbation.lean` | 26 |
| `normalize3_norm` | theorem | `AlignmentTheorem/FramePerturbation.lean` | 30 |
| `frameE1_perturbation` | theorem | `AlignmentTheorem/FramePerturbation.lean` | 39 |
| `anchor_cross_perturbation` | theorem | `AlignmentTheorem/FramePerturbation.lean` | 50 |
| `frameE3_perturbation` | theorem | `AlignmentTheorem/FramePerturbation.lean` | 59 |
| `frameE2_perturbation` | theorem | `AlignmentTheorem/FramePerturbation.lean` | 73 |
| `perturbed_anchor_norm_bound` | theorem | `AlignmentTheorem/FramePerturbationBounds.lean` | 15 |
| `anchor_cross_perturbation_rho` | theorem | `AlignmentTheorem/FramePerturbationBounds.lean` | 34 |
| `anchor_cross_perturbation_bound` | theorem | `AlignmentTheorem/FramePerturbationBounds.lean` | 77 |
| `frameE1_perturbation_bound` | theorem | `AlignmentTheorem/FramePerturbationBounds.lean` | 108 |
| `frameE3_perturbation_bound` | theorem | `AlignmentTheorem/FramePerturbationBounds.lean` | 132 |
| `frameE2_perturbation_bound` | theorem | `AlignmentTheorem/FramePerturbationBounds.lean` | 170 |
| `normalize3_linear_map` | theorem | `AlignmentTheorem/FrameRotation.lean` | 17 |
| `frameE1_rotation` | theorem | `AlignmentTheorem/FrameRotation.lean` | 27 |
| `frameE3_rotation` | theorem | `AlignmentTheorem/FrameRotation.lean` | 37 |
| `frameE2_rotation` | theorem | `AlignmentTheorem/FrameRotation.lean` | 56 |
| `frame_rotation_equivariance` | theorem | `AlignmentTheorem/FrameRotation.lean` | 84 |
| `main` | def | `AlignmentTheorem/Main.lean` | 3 |
| `matchingResidual` | def | `AlignmentTheorem/Matching.lean` | 12 |
| `HasMatchingError` | def | `AlignmentTheorem/Matching.lean` | 22 |
| `centeredMatchingResidual` | def | `AlignmentTheorem/Matching.lean` | 33 |
| `HasCenteredMatchingError` | def | `AlignmentTheorem/Matching.lean` | 42 |
| `matchedAnchor1` | def | `AlignmentTheorem/Matching.lean` | 52 |
| `matchedAnchor2` | def | `AlignmentTheorem/Matching.lean` | 60 |
| `normalization_is_lipschitz` | theorem | `AlignmentTheorem/Normalization.lean` | 14 |
| `PointCloud` | abbrev | `AlignmentTheorem/PointCloud.lean` | 13 |
| `cloudCentroid` | def | `AlignmentTheorem/PointCloud.lean` | 16 |
| `centeredPoint` | def | `AlignmentTheorem/PointCloud.lean` | 22 |
| `centeredCloud` | def | `AlignmentTheorem/PointCloud.lean` | 30 |
| `IsCentered` | def | `AlignmentTheorem/PointCloud.lean` | 36 |
| `HasRadiusBound` | def | `AlignmentTheorem/PointCloud.lean` | 42 |
| `rotation_action_bound` | theorem | `AlignmentTheorem/RotationBound.lean` | 24 |
| `main` | def | `Main.lean` | 3 |

# 4. DECLARATION SIGNATURES

These signatures expose theorem assumptions and hypotheses without requiring Claude to locate them manually.

## matrixLinearMap (def, AlignmentTheorem/CandidateRotation.lean:17)

```lean
noncomputable def matrixLinearMap (M : Matrix (Fin 3) (Fin 3) ℝ) : Vec3 →ₗ[ℝ] Vec3 where toFun x
```

## candidateRotationMatrix (def, AlignmentTheorem/CandidateRotation.lean:30)

```lean
noncomputable def candidateRotationMatrix (a1 a2 b1 b2 : Vec3) : Matrix (Fin 3) (Fin 3) ℝ
```

## candidateRotation (def, AlignmentTheorem/CandidateRotation.lean:37)

```lean
noncomputable def candidateRotation (a1 a2 b1 b2 : Vec3) : Vec3 →ₗ[ℝ] Vec3
```

## frameMatrix_transpose_mulVec_column (theorem, AlignmentTheorem/CandidateRotation.lean:45)

```lean
theorem frameMatrix_transpose_mulVec_column (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (j : Fin 3) : (Matrix.transpose (frameMatrix a1 a2)).mulVec (frameVector a1 a2 j).ofLp = fun i => if i = j then 1 else 0
```

## frameMatrix_mulVec_standard (theorem, AlignmentTheorem/CandidateRotation.lean:65)

```lean
theorem frameMatrix_mulVec_standard (a1 a2 : Vec3) (j : Fin 3) : (frameMatrix a1 a2).mulVec (fun i => if i = j then 1 else 0) = (frameVector a1 a2 j).ofLp
```

## candidateRotation_frameVector (theorem, AlignmentTheorem/CandidateRotation.lean:82)

```lean
theorem candidateRotation_frameVector (a1 a2 b1 b2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (hb1 : b1 ≠ 0) (hb : cross3 b1 b2 ≠ 0) (j : Fin 3) : candidateRotation a1 a2 b1 b2 (frameVector a1 a2 j) = frameVector b1 b2 j
```

## candidateRotation_e1 (theorem, AlignmentTheorem/CandidateRotation.lean:109)

```lean
theorem candidateRotation_e1 (a1 a2 b1 b2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (hb1 : b1 ≠ 0) (hb : cross3 b1 b2 ≠ 0) : candidateRotation a1 a2 b1 b2 (frameE1 a1) = frameE1 b1
```

## candidateRotation_e2 (theorem, AlignmentTheorem/CandidateRotation.lean:126)

```lean
theorem candidateRotation_e2 (a1 a2 b1 b2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (hb1 : b1 ≠ 0) (hb : cross3 b1 b2 ≠ 0) : candidateRotation a1 a2 b1 b2 (frameE2 a1 a2) = frameE2 b1 b2
```

## candidateRotation_e3 (theorem, AlignmentTheorem/CandidateRotation.lean:143)

```lean
theorem candidateRotation_e3 (a1 a2 b1 b2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (hb1 : b1 ≠ 0) (hb : cross3 b1 b2 ≠ 0) : candidateRotation a1 a2 b1 b2 (frameE3 a1 a2) = frameE3 b1 b2
```

## candidateRotation_pointwise_bound (theorem, AlignmentTheorem/CandidateRotationBound.lean:19)

```lean
theorem candidateRotation_pointwise_bound (a1 a2 b1 b2 x : Vec3) (R : Vec3 →ₗ[ℝ] Vec3) (rho eta : ℝ) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (ha1_norm : ‖a1‖ ≤ rho) (ha2_norm : ‖a2‖ ≤ rho) (hrho : 0 < rho) (heta : 0 ≤ eta) eta < ‖cross3 a1 a2‖ / (4 * rho)) (heta_le_rho : eta ≤ rho / 4) (herror1 : ‖b1 - R a1‖ ≤ eta) (herror2 : ‖b2 - R a2‖ ≤ eta) (hRnorm : ∀ y : Vec3, ‖R y‖ = ‖y‖) R (cross3 y z) = cross3 (R y) (R z)) (hx : ‖x‖ ≤ rho) : ‖candidateRotation a1 a2 b1 b2 x - R x‖ ≤ rho * (2 * eta / ‖a1‖) + Real.sqrt 2 * rho * (2 * ‖cross3 a1 a2‖))
```

## centering_error_bound (theorem, AlignmentTheorem/CenteringError.lean:13)

```lean
theorem centering_error_bound {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (n : ℕ) (hn : 0 < n) (t : E) (residual : Fin n → E) (ε : ℝ) (hε : 0 ≤ ε) ∑ i : Fin n, residual i = (n : ℝ) • t) ∀ i : Fin n, ‖residual i‖ ≤ ε) : ‖t‖ ≤ ε
```

## centered_matching_error (theorem, AlignmentTheorem/CenteringError.lean:64)

```lean
theorem centered_matching_error {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (x y t : E) (ε : ℝ) (hmatch : ‖x + t - y‖ ≤ ε) (htranslation : ‖t‖ ≤ ε) : ‖x - y‖ ≤ 2 * ε
```

## Vec3 (abbrev, AlignmentTheorem/CrossProduct.lean:10)

```lean
abbrev Vec3
```

## cross3 (def, AlignmentTheorem/CrossProduct.lean:13)

```lean
def cross3 (x y : Vec3) : Vec3
```

## crossProduct_norm_le (theorem, AlignmentTheorem/CrossProduct.lean:18)

```lean
theorem crossProduct_norm_le (x y : Vec3) : ‖cross3 x y‖ ≤ ‖x‖ * ‖y‖
```

## crossProduct_decomposition (theorem, AlignmentTheorem/CrossProduct.lean:27)

```lean
theorem crossProduct_decomposition (x x' y y' : Vec3) : cross3 x' y' - cross3 x y = cross3 (x' - x) y' + cross3 x (y' - y)
```

## crossProduct_perturbation (theorem, AlignmentTheorem/CrossProduct.lean:39)

```lean
theorem crossProduct_perturbation (x x' y y' : Vec3) : ‖cross3 x' y' - cross3 x y‖ ≤ ‖x' - x‖ * ‖y'‖ + ‖x‖ * ‖y' - y‖
```

## frameCoordinate_first_abs_le_norm (theorem, AlignmentTheorem/FrameCoordinateBounds.lean:14)

```lean
theorem frameCoordinate_first_abs_le_norm (a1 a2 x : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : |frameCoordinate a1 a2 x 0| ≤ ‖x‖
```

## frameCoordinate_second_third_abs_sum_le (theorem, AlignmentTheorem/FrameCoordinateBounds.lean:23)

```lean
theorem frameCoordinate_second_third_abs_sum_le (a1 a2 x : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : |frameCoordinate a1 a2 x 1| + |frameCoordinate a1 a2 x 2| ≤ Real.sqrt 2 * ‖x‖
```

## frameCoordinate_weighted_bound (theorem, AlignmentTheorem/FrameCoordinateBounds.lean:136)

```lean
theorem frameCoordinate_weighted_bound (a1 a2 x : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (E1 E2 E3 rho : ℝ) (hE1 : 0 ≤ E1) (hE2 : 0 ≤ E2) (hE23 : E3 ≤ E2) (hx : ‖x‖ ≤ rho) : |frameCoordinate a1 a2 x 0| * E1 + |frameCoordinate a1 a2 x 1| * E2 + |frameCoordinate a1 a2 x 2| * E3 ≤ rho * E1 + Real.sqrt 2 * rho * E2
```

## frameCoordinate (def, AlignmentTheorem/FrameCoordinates.lean:12)

```lean
noncomputable def frameCoordinate (a1 a2 x : Vec3) (j : Fin 3) : ℝ
```

## frameVector_norm (theorem, AlignmentTheorem/FrameCoordinates.lean:18)

```lean
theorem frameVector_norm (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (j : Fin 3) : ‖frameVector a1 a2 j‖ = 1
```

## frameCoordinate_abs_le_norm (theorem, AlignmentTheorem/FrameCoordinates.lean:32)

```lean
theorem frameCoordinate_abs_le_norm (a1 a2 x : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (j : Fin 3) : |frameCoordinate a1 a2 x j| ≤ ‖x‖
```

## frameCoordinate_le_norm (theorem, AlignmentTheorem/FrameCoordinates.lean:49)

```lean
theorem frameCoordinate_le_norm (a1 a2 x : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (j : Fin 3) : frameCoordinate a1 a2 x j ≤ ‖x‖
```

## frameVector_orthonormal (theorem, AlignmentTheorem/FrameCoordinates.lean:59)

```lean
theorem frameVector_orthonormal (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : Orthonormal ℝ (frameVector a1 a2)
```

## frameVector_span (theorem, AlignmentTheorem/FrameCoordinates.lean:72)

```lean
theorem frameVector_span (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : Submodule.span ℝ (Set.range (frameVector a1 a2)) = ⊤
```

## frameCoordinates_reconstruct (theorem, AlignmentTheorem/FrameCoordinates.lean:91)

```lean
theorem frameCoordinates_reconstruct (a1 a2 x : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : x = ∑ j : Fin 3, (frameCoordinate a1 a2 x j) • frameVector a1 a2 j
```

## frameE1_norm (theorem, AlignmentTheorem/FrameGeometry.lean:14)

```lean
theorem frameE1_norm (a1 : Vec3) (ha1 : a1 ≠ 0) : ‖frameE1 a1‖ = 1
```

## frameE3_norm (theorem, AlignmentTheorem/FrameGeometry.lean:22)

```lean
theorem frameE3_norm (a1 a2 : Vec3) (ha : cross3 a1 a2 ≠ 0) : ‖frameE3 a1 a2‖ = 1
```

## frameE2_norm_le_one (theorem, AlignmentTheorem/FrameGeometry.lean:29)

```lean
theorem frameE2_norm_le_one (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : ‖frameE2 a1 a2‖ ≤ 1
```

## cross3_inner_left (theorem, AlignmentTheorem/FrameGeometry.lean:47)

```lean
theorem cross3_inner_left (x y : Vec3) : inner ℝ x (cross3 x y) = 0
```

## cross3_inner_right (theorem, AlignmentTheorem/FrameGeometry.lean:54)

```lean
theorem cross3_inner_right (x y : Vec3) : inner ℝ y (cross3 x y) = 0
```

## frameE2_norm (theorem, AlignmentTheorem/FrameGeometry.lean:61)

```lean
theorem frameE2_norm (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : ‖frameE2 a1 a2‖ = 1
```

## frameE1_frameE3_nonzero (theorem, AlignmentTheorem/FrameGeometry.lean:90)

```lean
theorem frameE1_frameE3_nonzero (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : frameE1 a1 ≠ 0 ∧ frameE3 a1 a2 ≠ 0
```

## frameE1_frameE3_orthogonal (theorem, AlignmentTheorem/FrameGeometry.lean:106)

```lean
theorem frameE1_frameE3_orthogonal (a1 a2 : Vec3) : inner ℝ (frameE1 a1) (frameE3 a1 a2) = 0
```

## frameE1_frameE2_orthogonal (theorem, AlignmentTheorem/FrameGeometry.lean:116)

```lean
theorem frameE1_frameE2_orthogonal (a1 a2 : Vec3) : inner ℝ (frameE1 a1) (frameE2 a1 a2) = 0
```

## frameE2_frameE3_orthogonal (theorem, AlignmentTheorem/FrameGeometry.lean:125)

```lean
theorem frameE2_frameE3_orthogonal (a1 a2 : Vec3) : inner ℝ (frameE2 a1 a2) (frameE3 a1 a2) = 0
```

## frameE3_cross_frameE1 (theorem, AlignmentTheorem/FrameGeometry.lean:134)

```lean
theorem frameE3_cross_frameE1 (a1 a2 : Vec3) : cross3 (frameE3 a1 a2) (frameE1 a1) = frameE2 a1 a2
```

## cross3_triple_product (theorem, AlignmentTheorem/FrameGeometry.lean:142)

```lean
theorem cross3_triple_product (x y z : Vec3) : cross3 x (cross3 y z) = inner ℝ x z • y - inner ℝ x y • z
```

## frameE1_cross_frameE2 (theorem, AlignmentTheorem/FrameGeometry.lean:160)

```lean
theorem frameE1_cross_frameE2 (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : cross3 (frameE1 a1) (frameE2 a1 a2) = frameE3 a1 a2
```

## frameVector (def, AlignmentTheorem/FrameMatrix.lean:12)

```lean
noncomputable def frameVector (a1 a2 : Vec3) : Fin 3 → Vec3
```

## frameMatrix (def, AlignmentTheorem/FrameMatrix.lean:26)

```lean
noncomputable def frameMatrix (a1 a2 : Vec3) : Matrix (Fin 3) (Fin 3) ℝ
```

## frameVector_inner (theorem, AlignmentTheorem/FrameMatrix.lean:33)

```lean
theorem frameVector_inner (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (i j : Fin 3) : inner ℝ (frameVector a1 a2 i) (frameVector a1 a2 j) = if i = j then 1 else 0
```

## frameMatrix_orthonormal (theorem, AlignmentTheorem/FrameMatrix.lean:71)

```lean
theorem frameMatrix_orthonormal (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (i j : Fin 3) : ∑ k : Fin 3, frameMatrix a1 a2 k i * frameMatrix a1 a2 k j = if i = j then 1 else 0
```

## frameMatrix_transpose_mul_self (theorem, AlignmentTheorem/FrameMatrix.lean:87)

```lean
theorem frameMatrix_transpose_mul_self (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : Matrix.transpose (frameMatrix a1 a2) * frameMatrix a1 a2 = 1
```

## frameMatrix_transpose_left_inverse (theorem, AlignmentTheorem/FrameMatrix.lean:98)

```lean
theorem frameMatrix_transpose_left_inverse (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : Matrix.transpose (frameMatrix a1 a2) * frameMatrix a1 a2 = 1
```

## frameMatrix_left_inverse (theorem, AlignmentTheorem/FrameMatrixInverse.lean:13)

```lean
theorem frameMatrix_left_inverse (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : Matrix.transpose (frameMatrix a1 a2) * frameMatrix a1 a2 = 1
```

## frameMatrix_coordinate_recovery (theorem, AlignmentTheorem/FrameMatrixInverse.lean:22)

```lean
theorem frameMatrix_coordinate_recovery (a1 a2 : Vec3) (ha1 : a1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (i j : Fin 3) : ∑ k : Fin 3, frameMatrix a1 a2 k i * frameMatrix a1 a2 k j = if i = j then 1 else 0
```

## anchors_nonzero_of_cross_ne_zero (theorem, AlignmentTheorem/FrameNondegeneracy.lean:19)

```lean
theorem anchors_nonzero_of_cross_ne_zero (a1 a2 : Vec3) (ha : cross3 a1 a2 ≠ 0) : a1 ≠ 0 ∧ a2 ≠ 0
```

## anchor_cross_norm_le_rho_sq (theorem, AlignmentTheorem/FrameNondegeneracy.lean:32)

```lean
theorem anchor_cross_norm_le_rho_sq (a1 a2 : Vec3) (rho : ℝ) (ha1 : ‖a1‖ ≤ rho) (ha2 : ‖a2‖ ≤ rho) (hrho : 0 ≤ rho) : ‖cross3 a1 a2‖ ≤ rho * rho
```

## eta_le_rho_div_four (theorem, AlignmentTheorem/FrameNondegeneracy.lean:47)

```lean
theorem eta_le_rho_div_four (a1 a2 : Vec3) (rho eta : ℝ) (ha1 : ‖a1‖ ≤ rho) (ha2 : ‖a2‖ ≤ rho) (hrho : 0 < rho) (heta : 0 ≤ eta) eta < ‖cross3 a1 a2‖ / (4 * rho)) : eta ≤ rho / 4
```

## eta_lt_anchor_norm (theorem, AlignmentTheorem/FrameNondegeneracy.lean:66)

```lean
theorem eta_lt_anchor_norm (a1 a2 : Vec3) (rho eta : ℝ) (ha1 : ‖a1‖ ≤ rho) (ha2 : ‖a2‖ ≤ rho) (ha : cross3 a1 a2 ≠ 0) (hrho : 0 < rho) (heta : 0 ≤ eta) eta < ‖cross3 a1 a2‖ / (4 * rho)) : eta < ‖a1‖
```

## perturbed_anchor_nonzero (theorem, AlignmentTheorem/FrameNondegeneracy.lean:93)

```lean
theorem perturbed_anchor_nonzero (a1 a2 b1 : Vec3) (rho eta : ℝ) (ha1 : ‖a1‖ ≤ rho) (ha2 : ‖a2‖ ≤ rho) (ha : cross3 a1 a2 ≠ 0) (hrho : 0 < rho) (heta : 0 ≤ eta) eta < ‖cross3 a1 a2‖ / (4 * rho)) (herror : ‖b1 - a1‖ ≤ eta) : b1 ≠ 0
```

## perturbed_cross_nonzero (theorem, AlignmentTheorem/FrameNondegeneracy.lean:114)

```lean
theorem perturbed_cross_nonzero (a1 a2 b1 b2 : Vec3) (rho eta : ℝ) (ha : cross3 a1 a2 ≠ 0) (ha1 : ‖a1‖ ≤ rho) (ha2 : ‖a2‖ ≤ rho) (hrho : 0 < rho) (heta : 0 ≤ eta) eta < ‖cross3 a1 a2‖ / (4 * rho)) (herror1 : ‖b1 - a1‖ ≤ eta) (herror2 : ‖b2 - a2‖ ≤ eta) : cross3 b1 b2 ≠ 0
```

## perturbed_frame_well_defined (theorem, AlignmentTheorem/FrameNondegeneracy.lean:155)

```lean
theorem perturbed_frame_well_defined (a1 a2 b1 b2 : Vec3) (rho eta : ℝ) (ha : cross3 a1 a2 ≠ 0) (ha1 : ‖a1‖ ≤ rho) (ha2 : ‖a2‖ ≤ rho) (hrho : 0 < rho) (heta : 0 ≤ eta) eta < ‖cross3 a1 a2‖ / (4 * rho)) (herror1 : ‖b1 - a1‖ ≤ eta) (herror2 : ‖b2 - a2‖ ≤ eta) : b1 ≠ 0 ∧ cross3 b1 b2 ≠ 0
```

## normalize3 (def, AlignmentTheorem/FramePerturbation.lean:14)

```lean
noncomputable def normalize3 (x : Vec3) : Vec3
```

## frameE1 (def, AlignmentTheorem/FramePerturbation.lean:18)

```lean
noncomputable def frameE1 (a1 : Vec3) : Vec3
```

## frameE3 (def, AlignmentTheorem/FramePerturbation.lean:22)

```lean
noncomputable def frameE3 (a1 a2 : Vec3) : Vec3
```

## frameE2 (def, AlignmentTheorem/FramePerturbation.lean:26)

```lean
noncomputable def frameE2 (a1 a2 : Vec3) : Vec3
```

## normalize3_norm (theorem, AlignmentTheorem/FramePerturbation.lean:30)

```lean
theorem normalize3_norm (x : Vec3) (hx : x ≠ 0) : ‖normalize3 x‖ = 1
```

## frameE1_perturbation (theorem, AlignmentTheorem/FramePerturbation.lean:39)

```lean
theorem frameE1_perturbation (a1 b1 : Vec3) (ha1 : a1 ≠ 0) (hb1 : b1 ≠ 0) : ‖frameE1 b1 - frameE1 a1‖ ≤ 2 * ‖b1 - a1‖ / ‖a1‖
```

## anchor_cross_perturbation (theorem, AlignmentTheorem/FramePerturbation.lean:50)

```lean
theorem anchor_cross_perturbation (a1 a2 b1 b2 : Vec3) : ‖cross3 b1 b2 - cross3 a1 a2‖ ≤ ‖b1 - a1‖ * ‖b2‖ + ‖a1‖ * ‖b2 - a2‖
```

## frameE3_perturbation (theorem, AlignmentTheorem/FramePerturbation.lean:59)

```lean
theorem frameE3_perturbation (a1 a2 b1 b2 : Vec3) (ha : cross3 a1 a2 ≠ 0) (hb : cross3 b1 b2 ≠ 0) : ‖frameE3 b1 b2 - frameE3 a1 a2‖ ≤ 2 * ‖cross3 b1 b2 - cross3 a1 a2‖ / ‖cross3 a1 a2‖
```

## frameE2_perturbation (theorem, AlignmentTheorem/FramePerturbation.lean:73)

```lean
theorem frameE2_perturbation (a1 a2 b1 b2 : Vec3) (hb1 : b1 ≠ 0) (ha : cross3 a1 a2 ≠ 0) : ‖frameE2 b1 b2 - frameE2 a1 a2‖ ≤ ‖frameE3 b1 b2 - frameE3 a1 a2‖ + ‖frameE1 b1 - frameE1 a1‖
```

## perturbed_anchor_norm_bound (theorem, AlignmentTheorem/FramePerturbationBounds.lean:15)

```lean
theorem perturbed_anchor_norm_bound (a2 b2 : Vec3) (rho eta : ℝ) (ha2 : ‖a2‖ ≤ rho) (herror : ‖b2 - a2‖ ≤ eta) : ‖b2‖ ≤ rho + eta
```

## anchor_cross_perturbation_rho (theorem, AlignmentTheorem/FramePerturbationBounds.lean:34)

```lean
theorem anchor_cross_perturbation_rho (a1 a2 b1 b2 : Vec3) (rho eta : ℝ) (ha1 : ‖a1‖ ≤ rho) (ha2 : ‖a2‖ ≤ rho) (herror1 : ‖b1 - a1‖ ≤ eta) (herror2 : ‖b2 - a2‖ ≤ eta) (hrho : 0 ≤ rho) (heta : 0 ≤ eta) : ‖cross3 b1 b2 - cross3 a1 a2‖ ≤ eta * (2 * rho + eta)
```

## anchor_cross_perturbation_bound (theorem, AlignmentTheorem/FramePerturbationBounds.lean:77)

```lean
theorem anchor_cross_perturbation_bound (a1 a2 b1 b2 : Vec3) (rho eta : ℝ) (ha1 : ‖a1‖ ≤ rho) (ha2 : ‖a2‖ ≤ rho) (herror1 : ‖b1 - a1‖ ≤ eta) (herror2 : ‖b2 - a2‖ ≤ eta) (hrho : 0 ≤ rho) (heta : 0 ≤ eta) (heta_small : eta ≤ rho / 4) : ‖cross3 b1 b2 - cross3 a1 a2‖ ≤ 9 * rho * eta / 4
```

## frameE1_perturbation_bound (theorem, AlignmentTheorem/FramePerturbationBounds.lean:108)

```lean
theorem frameE1_perturbation_bound (a1 b1 : Vec3) (eta : ℝ) (ha1 : a1 ≠ 0) (hb1 : b1 ≠ 0) (heta : 0 ≤ eta) (herror : ‖b1 - a1‖ ≤ eta) : ‖frameE1 b1 - frameE1 a1‖ ≤ 2 * eta / ‖a1‖
```

## frameE3_perturbation_bound (theorem, AlignmentTheorem/FramePerturbationBounds.lean:132)

```lean
theorem frameE3_perturbation_bound (a1 a2 b1 b2 : Vec3) (rho eta : ℝ) (ha : cross3 a1 a2 ≠ 0) (hb : cross3 b1 b2 ≠ 0) (ha1 : ‖a1‖ ≤ rho) (ha2 : ‖a2‖ ≤ rho) (herror1 : ‖b1 - a1‖ ≤ eta) (herror2 : ‖b2 - a2‖ ≤ eta) (hrho : 0 ≤ rho) (heta : 0 ≤ eta) (heta_small : eta ≤ rho / 4) : ‖frameE3 b1 b2 - frameE3 a1 a2‖ ≤ 9 * rho * eta / (2 * ‖cross3 a1 a2‖)
```

## frameE2_perturbation_bound (theorem, AlignmentTheorem/FramePerturbationBounds.lean:170)

```lean
theorem frameE2_perturbation_bound (a1 a2 b1 b2 : Vec3) (rho eta : ℝ) (ha1_nonzero : a1 ≠ 0) (hb1 : b1 ≠ 0) (hb : cross3 b1 b2 ≠ 0) (ha : cross3 a1 a2 ≠ 0) (ha1 : ‖a1‖ ≤ rho) (ha2 : ‖a2‖ ≤ rho) (herror1 : ‖b1 - a1‖ ≤ eta) (herror2 : ‖b2 - a2‖ ≤ eta) (hrho : 0 ≤ rho) (heta : 0 ≤ eta) (heta_small : eta ≤ rho / 4) : ‖frameE2 b1 b2 - frameE2 a1 a2‖ ≤ 2 * eta / ‖a1‖ + 9 * rho * eta / (2 * ‖cross3 a1 a2‖)
```

## normalize3_linear_map (theorem, AlignmentTheorem/FrameRotation.lean:17)

```lean
theorem normalize3_linear_map (R : Vec3 →ₗ[ℝ] Vec3) (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖) (x : Vec3) : normalize3 (R x) = R (normalize3 x)
```

## frameE1_rotation (theorem, AlignmentTheorem/FrameRotation.lean:27)

```lean
theorem frameE1_rotation (R : Vec3 →ₗ[ℝ] Vec3) (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖) (a1 : Vec3) : frameE1 (R a1) = R (frameE1 a1)
```

## frameE3_rotation (theorem, AlignmentTheorem/FrameRotation.lean:37)

```lean
theorem frameE3_rotation (R : Vec3 →ₗ[ℝ] Vec3) (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖) R (cross3 x y) = cross3 (R x) (R y)) (a1 a2 : Vec3) : frameE3 (R a1) (R a2) = R (frameE3 a1 a2)
```

## frameE2_rotation (theorem, AlignmentTheorem/FrameRotation.lean:56)

```lean
theorem frameE2_rotation (R : Vec3 →ₗ[ℝ] Vec3) (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖) R (cross3 x y) = cross3 (R x) (R y)) (a1 a2 : Vec3) : frameE2 (R a1) (R a2) = R (frameE2 a1 a2)
```

## frame_rotation_equivariance (theorem, AlignmentTheorem/FrameRotation.lean:84)

```lean
theorem frame_rotation_equivariance (R : Vec3 →ₗ[ℝ] Vec3) (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖) R (cross3 x y) = cross3 (R x) (R y)) (a1 a2 : Vec3) : frameE1 (R a1) = R (frameE1 a1) ∧ frameE2 (R a1) (R a2) = R (frameE2 a1 a2) ∧ frameE3 (R a1) (R a2) = R (frameE3 a1 a2)
```

## main (def, AlignmentTheorem/Main.lean:3)

```lean
def main : IO Unit
```

## matchingResidual (def, AlignmentTheorem/Matching.lean:12)

```lean
def matchingResidual {n : ℕ} (A B : PointCloud n) (π : Equiv.Perm (Fin n)) (R : Vec3 →ₗ[ℝ] Vec3) (t : Vec3) (i : Fin n) : Vec3
```

## HasMatchingError (def, AlignmentTheorem/Matching.lean:22)

```lean
def HasMatchingError {n : ℕ} (A B : PointCloud n) (π : Equiv.Perm (Fin n)) (R : Vec3 →ₗ[ℝ] Vec3) (t : Vec3) (ε : ℝ) : Prop
```

## centeredMatchingResidual (def, AlignmentTheorem/Matching.lean:33)

```lean
def centeredMatchingResidual {n : ℕ} (A B : PointCloud n) (π : Equiv.Perm (Fin n)) (R : Vec3 →ₗ[ℝ] Vec3) (i : Fin n) : Vec3
```

## HasCenteredMatchingError (def, AlignmentTheorem/Matching.lean:42)

```lean
def HasCenteredMatchingError {n : ℕ} (A B : PointCloud n) (π : Equiv.Perm (Fin n)) (R : Vec3 →ₗ[ℝ] Vec3) (η : ℝ) : Prop
```

## matchedAnchor1 (def, AlignmentTheorem/Matching.lean:52)

```lean
def matchedAnchor1 {n : ℕ} (B : PointCloud n) (π : Equiv.Perm (Fin n)) (i₁ : Fin n) : Vec3
```

## matchedAnchor2 (def, AlignmentTheorem/Matching.lean:60)

```lean
def matchedAnchor2 {n : ℕ} (B : PointCloud n) (π : Equiv.Perm (Fin n)) (i₂ : Fin n) : Vec3
```

## normalization_is_lipschitz (theorem, AlignmentTheorem/Normalization.lean:14)

```lean
theorem normalization_is_lipschitz {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (x y : E) (hx : x ≠ 0) (hy : y ≠ 0) : ‖(‖x‖⁻¹ : ℝ) • x - (‖y‖⁻¹ : ℝ) • y‖ ≤ 2 * ‖x - y‖ / ‖x‖
```

## PointCloud (abbrev, AlignmentTheorem/PointCloud.lean:13)

```lean
abbrev PointCloud (n : ℕ)
```

## cloudCentroid (def, AlignmentTheorem/PointCloud.lean:16)

```lean
noncomputable def cloudCentroid {n : ℕ} (P : PointCloud n) : Vec3
```

## centeredPoint (def, AlignmentTheorem/PointCloud.lean:22)

```lean
def centeredPoint {n : ℕ} (P : PointCloud n) (c : Vec3) (i : Fin n) : Vec3
```

## centeredCloud (def, AlignmentTheorem/PointCloud.lean:30)

```lean
noncomputable def centeredCloud {n : ℕ} (P : PointCloud n) : PointCloud n
```

## IsCentered (def, AlignmentTheorem/PointCloud.lean:36)

```lean
def IsCentered {n : ℕ} (P : PointCloud n) : Prop
```

## HasRadiusBound (def, AlignmentTheorem/PointCloud.lean:42)

```lean
def HasRadiusBound {n : ℕ} (P : PointCloud n) (rho : ℝ) : Prop
```

## rotation_action_bound (theorem, AlignmentTheorem/RotationBound.lean:24)

```lean
theorem rotation_action_bound (R S : Vec3 →ₗ[ℝ] Vec3) (x e1 e2 e3 f1 f2 f3 g1 g2 g3 : Vec3) (c1 c2 c3 : ℝ) (hx : x = c1 • e1 + c2 • e2 + c3 • e3) (hR1 : R e1 = f1) (hR2 : R e2 = f2) (hR3 : R e3 = f3) (hS1 : S e1 = g1) (hS2 : S e2 = g2) (hS3 : S e3 = g3) : ‖R x - S x‖ ≤ |c1| * ‖f1 - g1‖ + |c2| * ‖f2 - g2‖ + |c3| * ‖f3 - g3‖
```

## main (def, Main.lean:3)

```lean
def main : IO Unit
```

# 5. POTENTIAL PROOF ISSUES

- `noncomputable` in `AlignmentTheorem/CandidateRotation.lean:17`: `noncomputable def matrixLinearMap`
- `noncomputable` in `AlignmentTheorem/CandidateRotation.lean:30`: `noncomputable def candidateRotationMatrix`
- `noncomputable` in `AlignmentTheorem/CandidateRotation.lean:37`: `noncomputable def candidateRotation`
- `noncomputable` in `AlignmentTheorem/FrameCoordinates.lean:12`: `noncomputable def frameCoordinate`
- `noncomputable` in `AlignmentTheorem/FrameMatrix.lean:12`: `noncomputable def frameVector`
- `noncomputable` in `AlignmentTheorem/FrameMatrix.lean:26`: `noncomputable def frameMatrix`
- `noncomputable` in `AlignmentTheorem/FramePerturbation.lean:14`: `noncomputable def normalize3 (x : Vec3) : Vec3 :=`
- `noncomputable` in `AlignmentTheorem/FramePerturbation.lean:18`: `noncomputable def frameE1 (a1 : Vec3) : Vec3 :=`
- `noncomputable` in `AlignmentTheorem/FramePerturbation.lean:22`: `noncomputable def frameE3 (a1 a2 : Vec3) : Vec3 :=`
- `noncomputable` in `AlignmentTheorem/FramePerturbation.lean:26`: `noncomputable def frameE2 (a1 a2 : Vec3) : Vec3 :=`
- `noncomputable` in `AlignmentTheorem/PointCloud.lean:16`: `noncomputable def cloudCentroid`
- `noncomputable` in `AlignmentTheorem/PointCloud.lean:30`: `noncomputable def centeredCloud`

# 6. COMPLETE LEAN SOURCE

The following sections contain the complete contents of every project Lean source file.

---

## FILE: `AlignmentTheorem/AlignmentTheorem.lean`

```lean
import AlignmentTheorem.Basic
import AlignmentTheorem.Normalization
import AlignmentTheorem.CrossProduct
import AlignmentTheorem.FramePerturbation
import AlignmentTheorem.RotationBound
import AlignmentTheorem.FinalTheorem
```

---

## FILE: `AlignmentTheorem/Basic.lean`

```lean
import Mathlib
import Mathlib
```

---

## FILE: `AlignmentTheorem/CandidateRotation.lean`

```lean

import Mathlib
import AlignmentTheorem.FrameMatrix
import AlignmentTheorem.FrameMatrixInverse

/-!
# Candidate rotation

Defines the candidate rotation as the linear map induced by
the product of the perturbed and reference frame matrices.

Proves that it maps each reference frame vector to the
corresponding perturbed frame vector.
-/

/-- The linear map represented by a 3 × 3 real matrix. -/
noncomputable def matrixLinearMap
    (M : Matrix (Fin 3) (Fin 3) ℝ) :
    Vec3 →ₗ[ℝ] Vec3 where
  toFun x := WithLp.toLp 2 (M.mulVec x.ofLp)
  map_add' x y := by
    ext i
    simp [Matrix.mulVec]
  map_smul' c x := by
    ext i
    simp [Matrix.mulVec]

/-- The candidate rotation matrix is the perturbed frame
    multiplied by the transpose of the reference frame. -/
noncomputable def candidateRotationMatrix
    (a1 a2 b1 b2 : Vec3) :
    Matrix (Fin 3) (Fin 3) ℝ :=
  frameMatrix b1 b2 *
    Matrix.transpose (frameMatrix a1 a2)

/-- The candidate rotation as a linear map. -/
noncomputable def candidateRotation
    (a1 a2 b1 b2 : Vec3) :
    Vec3 →ₗ[ℝ] Vec3 :=
  matrixLinearMap (candidateRotationMatrix a1 a2 b1 b2)

/-- The transpose of the reference frame matrix sends a
    reference frame vector to its corresponding coordinate
    vector. -/
theorem frameMatrix_transpose_mulVec_column
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (j : Fin 3) :
    (Matrix.transpose (frameMatrix a1 a2)).mulVec
      (frameVector a1 a2 j).ofLp =
      fun i => if i = j then 1 else 0 := by
  funext i
  simp only [Matrix.mulVec, Matrix.transpose_apply]
  change
    (∑ k : Fin 3,
      frameMatrix a1 a2 k i *
        (frameVector a1 a2 j).ofLp k) =
      if i = j then 1 else 0
  simpa [frameMatrix] using
    frameMatrix_orthonormal a1 a2 ha1 ha i j

/-- Multiplication by a frame matrix sends the j-th
    standard coordinate vector to its j-th column. -/
theorem frameMatrix_mulVec_standard
    (a1 a2 : Vec3)
    (j : Fin 3) :
    (frameMatrix a1 a2).mulVec
      (fun i => if i = j then 1 else 0) =
      (frameVector a1 a2 j).ofLp := by
  funext i
  simp only [Matrix.mulVec]
  change
    (∑ k : Fin 3,
      frameMatrix a1 a2 i k *
        (if k = j then 1 else 0)) =
      (frameVector a1 a2 j).ofLp i
  simp [frameMatrix]

/-- The candidate rotation maps every reference frame
    column to the corresponding perturbed frame column. -/
theorem candidateRotation_frameVector
    (a1 a2 b1 b2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (hb1 : b1 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0)
    (j : Fin 3) :
    candidateRotation a1 a2 b1 b2
      (frameVector a1 a2 j) =
      frameVector b1 b2 j := by
  have hcoord :=
    frameMatrix_transpose_mulVec_column
      a1 a2 ha1 ha j
  have hcolumn :=
    frameMatrix_mulVec_standard b1 b2 j
  change
    WithLp.toLp 2
      ((frameMatrix b1 b2 *
        Matrix.transpose (frameMatrix a1 a2)).mulVec
          (frameVector a1 a2 j).ofLp) =
    WithLp.toLp 2 (frameVector b1 b2 j).ofLp
  congr 1
  rw [← Matrix.mulVec_mulVec, hcoord]
  exact hcolumn

/-- The candidate rotation maps the first reference frame
    vector to the first perturbed frame vector. -/
theorem candidateRotation_e1
    (a1 a2 b1 b2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (hb1 : b1 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0) :
    candidateRotation a1 a2 b1 b2 (frameE1 a1) =
      frameE1 b1 := by
  have h := candidateRotation_frameVector
    a1 a2 b1 b2 ha1 ha hb1 hb (0 : Fin 3)
  change
    candidateRotation a1 a2 b1 b2 (frameE1 a1) =
      frameE1 b1 at h
  exact h

/-- The candidate rotation maps the second reference frame
    vector to the second perturbed frame vector. -/
theorem candidateRotation_e2
    (a1 a2 b1 b2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (hb1 : b1 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0) :
    candidateRotation a1 a2 b1 b2 (frameE2 a1 a2) =
      frameE2 b1 b2 := by
  have h := candidateRotation_frameVector
    a1 a2 b1 b2 ha1 ha hb1 hb (1 : Fin 3)
  change
    candidateRotation a1 a2 b1 b2 (frameE2 a1 a2) =
      frameE2 b1 b2 at h
  exact h

/-- The candidate rotation maps the third reference frame
    vector to the third perturbed frame vector. -/
theorem candidateRotation_e3
    (a1 a2 b1 b2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (hb1 : b1 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0) :
    candidateRotation a1 a2 b1 b2 (frameE3 a1 a2) =
      frameE3 b1 b2 := by
  have h := candidateRotation_frameVector
    a1 a2 b1 b2 ha1 ha hb1 hb (2 : Fin 3)
  change
    candidateRotation a1 a2 b1 b2 (frameE3 a1 a2) =
      frameE3 b1 b2 at h
  exact h
```

---

## FILE: `AlignmentTheorem/CandidateRotationBound.lean`

```lean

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
```

---

## FILE: `AlignmentTheorem/CenteringError.lean`

```lean

import Mathlib

/-!
# Centering error

Proves that averaging bounded residuals gives a bound on the
translation error, followed by the centered matching error bound.
-/

/-- Averaging bounded residuals whose sum equals n times t
    gives a bound on the norm of t. -/
theorem centering_error_bound
    {E : Type*}
    [NormedAddCommGroup E]
    [NormedSpace ℝ E]
    (n : ℕ)
    (hn : 0 < n)
    (t : E)
    (residual : Fin n → E)
    (ε : ℝ)
    (hε : 0 ≤ ε)
    (hsum :
      ∑ i : Fin n, residual i = (n : ℝ) • t)
    (hpoint :
      ∀ i : Fin n, ‖residual i‖ ≤ ε) :
    ‖t‖ ≤ ε := by

  have hn_real : 0 < (n : ℝ) := by
    exact_mod_cast hn

  have hnorm :
      (n : ℝ) * ‖t‖ =
        ‖∑ i : Fin n, residual i‖ := by
    rw [hsum, norm_smul, Real.norm_eq_abs]
    rw [abs_of_pos hn_real]

  have hsum_bound :
      ∑ i : Fin n, ‖residual i‖ ≤
        (n : ℝ) * ε := by
    calc
      ∑ i : Fin n, ‖residual i‖
          ≤ ∑ _i : Fin n, ε := by
              apply Finset.sum_le_sum
              intro i hi
              exact hpoint i
      _ = (n : ℝ) * ε := by
            simp

  have hproduct :
      (n : ℝ) * ‖t‖ ≤ (n : ℝ) * ε := by
    calc
      (n : ℝ) * ‖t‖
          = ‖∑ i : Fin n, residual i‖ := hnorm
      _ ≤ ∑ i : Fin n, ‖residual i‖ :=
            norm_sum_le _ _
      _ ≤ (n : ℝ) * ε := hsum_bound

  nlinarith [hproduct, hn_real]

/-- If the translated matching error is at most ε and the
    translation itself is at most ε, then the centered
    matching error is at most 2ε. -/
theorem centered_matching_error
    {E : Type*}
    [NormedAddCommGroup E]
    [NormedSpace ℝ E]
    (x y t : E)
    (ε : ℝ)
    (hmatch : ‖x + t - y‖ ≤ ε)
    (htranslation : ‖t‖ ≤ ε) :
    ‖x - y‖ ≤ 2 * ε := by

  have hdecomp : x - y = (x + t - y) - t := by
    abel

  rw [hdecomp]

  calc
    ‖(x + t - y) - t‖
        ≤ ‖x + t - y‖ + ‖t‖ :=
          norm_sub_le _ _
    _ ≤ ε + ε :=
          add_le_add hmatch htranslation
    _ = 2 * ε := by ring
```

---

## FILE: `AlignmentTheorem/CrossProduct.lean`

```lean
import Mathlib

/-!
# Cross-product inequalities

Bounds for the norm and perturbation of cross products in 3D.
-/

/-- The three-dimensional real Euclidean space. -/
abbrev Vec3 := EuclideanSpace ℝ (Fin 3)

/-- Cross product, represented as a EuclideanSpace vector. -/
def cross3 (x y : Vec3) : Vec3 :=
  WithLp.toLp 2 (crossProduct x.ofLp y.ofLp)

/-- The norm of a cross product is bounded by
    the product of the norms. -/
theorem crossProduct_norm_le (x y : Vec3) :
    ‖cross3 x y‖ ≤ ‖x‖ * ‖y‖ := by
  rw [cross3, InnerProductGeometry.norm_ofLp_crossProduct]
  simpa only [mul_one] using
    (mul_le_mul_of_nonneg_left
      (Real.sin_le_one (InnerProductGeometry.angle x y))
      (mul_nonneg (norm_nonneg x) (norm_nonneg y)))

/-- Algebraic decomposition of a cross-product perturbation. -/
theorem crossProduct_decomposition
    (x x' y y' : Vec3) :
    cross3 x' y' - cross3 x y =
      cross3 (x' - x) y' + cross3 x (y' - y) := by
  ext i
  fin_cases i <;>
    simp [cross3, crossProduct] <;> ring

/-- A perturbation bound for the cross product.

    Changing both inputs changes the cross product by
    at most the sum of the two individual contributions. -/
theorem crossProduct_perturbation
    (x x' y y' : Vec3) :
    ‖cross3 x' y' - cross3 x y‖ ≤
      ‖x' - x‖ * ‖y'‖ +
      ‖x‖ * ‖y' - y‖ := by
  rw [crossProduct_decomposition]
  calc
    ‖cross3 (x' - x) y' + cross3 x (y' - y)‖
        ≤ ‖cross3 (x' - x) y'‖ +
          ‖cross3 x (y' - y)‖ :=
            norm_add_le _ _
    _ ≤ ‖x' - x‖ * ‖y'‖ +
        ‖x‖ * ‖y' - y‖ :=
          add_le_add
            (crossProduct_norm_le (x' - x) y')
            (crossProduct_norm_le x (y' - y))
```

---

## FILE: `AlignmentTheorem/FinalTheorem.lean`

```lean
import Mathlib
```

---

## FILE: `AlignmentTheorem/FrameCoordinateBounds.lean`

```lean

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
```

---

## FILE: `AlignmentTheorem/FrameCoordinates.lean`

```lean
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
```

---

## FILE: `AlignmentTheorem/FrameGeometry.lean`

```lean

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
```

---

## FILE: `AlignmentTheorem/FrameMatrix.lean`

```lean
import Mathlib
import AlignmentTheorem.FrameGeometry

/-!
# Frame matrices

Represents the three frame vectors as columns of a matrix
and establishes the orthonormality of the resulting frame.
-/

/-- Select one of the three frame vectors by its column index. -/
noncomputable def frameVector
    (a1 a2 : Vec3) :
    Fin 3 → Vec3 :=
  fun j =>
    Fin.cases
      (frameE1 a1)
      (fun j =>
        Fin.cases
          (frameE2 a1 a2)
          (fun _ => frameE3 a1 a2)
          j)
      j

/-- Matrix whose columns are the three frame vectors. -/
noncomputable def frameMatrix
    (a1 a2 : Vec3) :
    Matrix (Fin 3) (Fin 3) ℝ :=
  fun i j => (frameVector a1 a2 j).ofLp i

/-- The three frame vectors are pairwise orthogonal and
    each has norm one. -/
theorem frameVector_inner
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (i j : Fin 3) :
    inner ℝ (frameVector a1 a2 i)
      (frameVector a1 a2 j) =
      if i = j then 1 else 0 := by
  fin_cases i
  · fin_cases j
    · change inner ℝ (frameE1 a1) (frameE1 a1) = 1
      rw [real_inner_self_eq_norm_sq, frameE1_norm a1 ha1]
      norm_num
    · change inner ℝ (frameE1 a1) (frameE2 a1 a2) = 0
      exact frameE1_frameE2_orthogonal a1 a2
    · change inner ℝ (frameE1 a1) (frameE3 a1 a2) = 0
      exact frameE1_frameE3_orthogonal a1 a2
  · fin_cases j
    · change inner ℝ (frameE2 a1 a2) (frameE1 a1) = 0
      rw [real_inner_comm]
      exact frameE1_frameE2_orthogonal a1 a2
    · change inner ℝ (frameE2 a1 a2) (frameE2 a1 a2) = 1
      rw [real_inner_self_eq_norm_sq, frameE2_norm a1 a2 ha1 ha]
      norm_num
    · change inner ℝ (frameE2 a1 a2) (frameE3 a1 a2) = 0
      exact frameE2_frameE3_orthogonal a1 a2
  · fin_cases j
    · change inner ℝ (frameE3 a1 a2) (frameE1 a1) = 0
      rw [real_inner_comm]
      exact frameE1_frameE3_orthogonal a1 a2
    · change inner ℝ (frameE3 a1 a2) (frameE2 a1 a2) = 0
      rw [real_inner_comm]
      exact frameE2_frameE3_orthogonal a1 a2
    · change inner ℝ (frameE3 a1 a2) (frameE3 a1 a2) = 1
      rw [real_inner_self_eq_norm_sq, frameE3_norm a1 a2 ha]
      norm_num

/-- The columns of the frame matrix are orthonormal. -/
theorem frameMatrix_orthonormal
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (i j : Fin 3) :
    ∑ k : Fin 3,
      frameMatrix a1 a2 k i *
      frameMatrix a1 a2 k j =
      if i = j then 1 else 0 := by
  have h :=
    frameVector_inner a1 a2 ha1 ha i j
  rw [PiLp.inner_apply] at h
  simpa [frameMatrix, frameVector, mul_comm] using h

/-- The frame matrix is orthogonal:
    its transpose multiplied by itself is the identity. -/
theorem frameMatrix_transpose_mul_self
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    Matrix.transpose (frameMatrix a1 a2) *
      frameMatrix a1 a2 = 1 := by
  ext i j
  simp only [Matrix.mul_apply, Matrix.transpose_apply]
  exact frameMatrix_orthonormal a1 a2 ha1 ha i j

/-- The transpose of the frame matrix is a left inverse. -/
theorem frameMatrix_transpose_left_inverse
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    Matrix.transpose (frameMatrix a1 a2) *
      frameMatrix a1 a2 = 1 :=
  frameMatrix_transpose_mul_self a1 a2 ha1 ha
```

---

## FILE: `AlignmentTheorem/FrameMatrixInverse.lean`

```lean

import Mathlib
import AlignmentTheorem.FrameMatrix

/-!
# Frame matrix inverse

Packages the orthonormal frame matrix identity:
the transpose multiplied by the frame matrix is the identity.
-/

/-- The transpose of the frame matrix is a left inverse. -/
theorem frameMatrix_left_inverse
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    Matrix.transpose (frameMatrix a1 a2) *
      frameMatrix a1 a2 = 1 := by
  exact frameMatrix_transpose_mul_self a1 a2 ha1 ha

/-- The transpose recovers the coordinates of each frame vector. -/
theorem frameMatrix_coordinate_recovery
    (a1 a2 : Vec3)
    (ha1 : a1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0)
    (i j : Fin 3) :
    ∑ k : Fin 3,
      frameMatrix a1 a2 k i *
      frameMatrix a1 a2 k j =
      if i = j then 1 else 0 := by
  exact frameMatrix_orthonormal a1 a2 ha1 ha i j
```

---

## FILE: `AlignmentTheorem/FrameNondegeneracy.lean`

```lean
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
```

---

## FILE: `AlignmentTheorem/FramePerturbation.lean`

```lean

import Mathlib
import AlignmentTheorem.CrossProduct
import AlignmentTheorem.Normalization

/-!
# Frame perturbation bounds

Stability bounds for the three vectors of a right-handed frame
constructed from two non-collinear anchors.
-/

/-- Normalize a nonzero vector in three-dimensional Euclidean space. -/
noncomputable def normalize3 (x : Vec3) : Vec3 :=
  (‖x‖⁻¹ : ℝ) • x

/-- First frame vector. -/
noncomputable def frameE1 (a1 : Vec3) : Vec3 :=
  normalize3 a1

/-- Third frame vector, normal to the anchor plane. -/
noncomputable def frameE3 (a1 a2 : Vec3) : Vec3 :=
  normalize3 (cross3 a1 a2)

/-- Second frame vector, completing the right-handed frame. -/
noncomputable def frameE2 (a1 a2 : Vec3) : Vec3 :=
  cross3 (frameE3 a1 a2) (frameE1 a1)

/-- A normalized nonzero vector has norm one. -/
theorem normalize3_norm (x : Vec3) (hx : x ≠ 0) :
    ‖normalize3 x‖ = 1 := by
  have hxnorm : 0 < ‖x‖ := norm_pos_iff.mpr hx
  unfold normalize3
  rw [norm_smul, Real.norm_eq_abs]
  rw [abs_of_pos (inv_pos.mpr hxnorm)]
  exact inv_mul_cancel₀ (ne_of_gt hxnorm)

/-- The first frame vector is stable under perturbation of its anchor. -/
theorem frameE1_perturbation
    (a1 b1 : Vec3)
    (ha1 : a1 ≠ 0)
    (hb1 : b1 ≠ 0) :
    ‖frameE1 b1 - frameE1 a1‖ ≤
      2 * ‖b1 - a1‖ / ‖a1‖ := by
  have h := normalization_is_lipschitz a1 b1 ha1 hb1
  simpa [frameE1, normalize3, norm_sub_rev] using h

/-- Perturbing the two anchors perturbs their cross product
    by a controlled amount. -/
theorem anchor_cross_perturbation
    (a1 a2 b1 b2 : Vec3) :
    ‖cross3 b1 b2 - cross3 a1 a2‖ ≤
      ‖b1 - a1‖ * ‖b2‖ +
      ‖a1‖ * ‖b2 - a2‖ := by
  exact crossProduct_perturbation a1 b1 a2 b2

/-- The third frame vector is stable under perturbation of
    the two anchors. -/
theorem frameE3_perturbation
    (a1 a2 b1 b2 : Vec3)
    (ha : cross3 a1 a2 ≠ 0)
    (hb : cross3 b1 b2 ≠ 0) :
    ‖frameE3 b1 b2 - frameE3 a1 a2‖ ≤
      2 * ‖cross3 b1 b2 - cross3 a1 a2‖ /
        ‖cross3 a1 a2‖ := by
  have h :=
    normalization_is_lipschitz
      (cross3 a1 a2) (cross3 b1 b2) ha hb
  simpa [frameE3, normalize3, norm_sub_rev] using h

/-- The second frame vector is stable by the sum of the
    perturbations of the first and third frame vectors. -/
theorem frameE2_perturbation
    (a1 a2 b1 b2 : Vec3)
    (hb1 : b1 ≠ 0)
    (ha : cross3 a1 a2 ≠ 0) :
    ‖frameE2 b1 b2 - frameE2 a1 a2‖ ≤
      ‖frameE3 b1 b2 - frameE3 a1 a2‖ +
      ‖frameE1 b1 - frameE1 a1‖ := by

  have hE1B : ‖frameE1 b1‖ = 1 := by
    simpa [frameE1] using normalize3_norm b1 hb1

  have hE3A : ‖frameE3 a1 a2‖ = 1 := by
    simpa [frameE3] using
      normalize3_norm (cross3 a1 a2) ha

  have h :=
    crossProduct_perturbation
      (frameE3 a1 a2)
      (frameE3 b1 b2)
      (frameE1 a1)
      (frameE1 b1)

  rw [hE1B, hE3A] at h
  simpa [frameE2, one_mul, mul_one] using h
```

---

## FILE: `AlignmentTheorem/FramePerturbationBounds.lean`

```lean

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
```

---

## FILE: `AlignmentTheorem/FrameRotation.lean`

```lean

import Mathlib
import AlignmentTheorem.FrameGeometry

/-!
# Frame equivariance under rotations

Proves that the frame constructed from two anchors transforms
consistently under an orientation-preserving orthogonal map.

The assumptions are:
- The linear map preserves vector norms.
- The linear map preserves cross products.
-/

/-- Normalization commutes with a norm-preserving linear map. -/
theorem normalize3_linear_map
    (R : Vec3 →ₗ[ℝ] Vec3)
    (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖)
    (x : Vec3) :
    normalize3 (R x) = R (normalize3 x) := by
  unfold normalize3
  rw [hRnorm x]
  simp only [map_smul]

/-- The first frame vector transforms equivariantly. -/
theorem frameE1_rotation
    (R : Vec3 →ₗ[ℝ] Vec3)
    (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖)
    (a1 : Vec3) :
    frameE1 (R a1) = R (frameE1 a1) := by
  simpa [frameE1] using
    normalize3_linear_map R hRnorm a1

/-- The third frame vector transforms equivariantly when
    the linear map preserves cross products. -/
theorem frameE3_rotation
    (R : Vec3 →ₗ[ℝ] Vec3)
    (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖)
    (hRcross :
      ∀ x y : Vec3,
        R (cross3 x y) = cross3 (R x) (R y))
    (a1 a2 : Vec3) :
    frameE3 (R a1) (R a2) =
      R (frameE3 a1 a2) := by
  calc
    frameE3 (R a1) (R a2) =
        normalize3 (cross3 (R a1) (R a2)) := rfl
    _ = normalize3 (R (cross3 a1 a2)) := by
          rw [← hRcross a1 a2]
    _ = R (normalize3 (cross3 a1 a2)) :=
          normalize3_linear_map R hRnorm _
    _ = R (frameE3 a1 a2) := rfl

/-- The second frame vector transforms equivariantly. -/
theorem frameE2_rotation
    (R : Vec3 →ₗ[ℝ] Vec3)
    (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖)
    (hRcross :
      ∀ x y : Vec3,
        R (cross3 x y) = cross3 (R x) (R y))
    (a1 a2 : Vec3) :
    frameE2 (R a1) (R a2) =
      R (frameE2 a1 a2) := by
  calc
    frameE2 (R a1) (R a2) =
        cross3
          (frameE3 (R a1) (R a2))
          (frameE1 (R a1)) := rfl
    _ = cross3
          (R (frameE3 a1 a2))
          (R (frameE1 a1)) := by
            rw [
              frameE3_rotation R hRnorm hRcross a1 a2,
              frameE1_rotation R hRnorm a1
            ]
    _ = R (cross3
          (frameE3 a1 a2)
          (frameE1 a1)) := by
            rw [← hRcross]
    _ = R (frameE2 a1 a2) := rfl

/-- All three frame vectors transform equivariantly. -/
theorem frame_rotation_equivariance
    (R : Vec3 →ₗ[ℝ] Vec3)
    (hRnorm : ∀ x : Vec3, ‖R x‖ = ‖x‖)
    (hRcross :
      ∀ x y : Vec3,
        R (cross3 x y) = cross3 (R x) (R y))
    (a1 a2 : Vec3) :
    frameE1 (R a1) = R (frameE1 a1) ∧
    frameE2 (R a1) (R a2) = R (frameE2 a1 a2) ∧
    frameE3 (R a1) (R a2) = R (frameE3 a1 a2) := by
  exact ⟨
    frameE1_rotation R hRnorm a1,
    frameE2_rotation R hRnorm hRcross a1 a2,
    frameE3_rotation R hRnorm hRcross a1 a2
  ⟩
```

---

## FILE: `AlignmentTheorem/Main.lean`

```lean
import AlignmentTheorem

def main : IO Unit :=
  IO.println s!"Hello, {hello}!"
```

---

## FILE: `AlignmentTheorem/Matching.lean`

```lean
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
```

---

## FILE: `AlignmentTheorem/Normalization.lean`

```lean

import Mathlib

/-!
# Normalization stability

Proves a Lipschitz bound for normalizing nonzero vectors
in a real normed vector space.
-/

/-- Normalizing two nonzero vectors changes their distance
    by at most twice their original distance divided by
    the norm of the first vector. -/
theorem normalization_is_lipschitz
    {E : Type*}
    [NormedAddCommGroup E]
    [NormedSpace ℝ E]
    (x y : E)
    (hx : x ≠ 0)
    (hy : y ≠ 0) :
    ‖(‖x‖⁻¹ : ℝ) • x - (‖y‖⁻¹ : ℝ) • y‖ ≤
      2 * ‖x - y‖ / ‖x‖ := by
  have ha : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have hb : 0 < ‖y‖ := norm_pos_iff.mpr hy
  let a := ‖x‖
  let b := ‖y‖
  have ha' : 0 < a := ha
  have hb' : 0 < b := hb
  -- Decompose the difference.
  have hdecomp :
      a⁻¹ • x - b⁻¹ • y =
        a⁻¹ • (x - y) + (a⁻¹ - b⁻¹) • y := by
    module
  -- Algebraic identity.
  have hcoef :
      (a⁻¹ - b⁻¹) * b = (b - a) / a := by
    field_simp
  -- Absolute-value identity.
  have hcoefabs :
      |a⁻¹ - b⁻¹| * b = |b - a| / a := by
    calc
      |a⁻¹ - b⁻¹| * b =
          |(a⁻¹ - b⁻¹) * b| := by
            rw [abs_mul, abs_of_pos hb']
      _ = |b - a| / a := by
            rw [hcoef, abs_div, abs_of_pos ha']
  -- Reverse triangle inequality.
  have hreverse : |b - a| ≤ ‖x - y‖ := by
    dsimp [a, b]
    calc
      |‖y‖ - ‖x‖| = |‖x‖ - ‖y‖| := abs_sub_comm _ _
      _ ≤ ‖x - y‖ := abs_norm_sub_norm_le x y
  -- Bound the second term.
  have hsecond :
      |a⁻¹ - b⁻¹| * b ≤ ‖x - y‖ / a := by
    rw [hcoefabs]
    exact div_le_div_of_nonneg_right
      hreverse (le_of_lt ha')
  -- Bound the first term.
  have hfirst :
      |a⁻¹| * ‖x - y‖ = ‖x - y‖ / a := by
    rw [abs_of_pos (inv_pos.mpr ha')]
    simp only [div_eq_mul_inv]
    ring
  -- Final triangle inequality.
  calc
    ‖a⁻¹ • x - b⁻¹ • y‖
        = ‖a⁻¹ • (x - y) +
            (a⁻¹ - b⁻¹) • y‖ := by
              rw [hdecomp]
    _ ≤ ‖a⁻¹ • (x - y)‖ +
        ‖(a⁻¹ - b⁻¹) • y‖ := norm_add_le _ _
    _ = |a⁻¹| * ‖x - y‖ +
        |a⁻¹ - b⁻¹| * b := by
          simp [norm_smul, Real.norm_eq_abs, a, b]
    _ = ‖x - y‖ / a +
        |a⁻¹ - b⁻¹| * b := by
          rw [hfirst]
    _ ≤ ‖x - y‖ / a +
        ‖x - y‖ / a := by
          exact add_le_add (le_refl _) hsecond
    _ = 2 * ‖x - y‖ / a := by
          ring
```

---

## FILE: `AlignmentTheorem/PointCloud.lean`

```lean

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
```

---

## FILE: `AlignmentTheorem/RotationBound.lean`

```lean

import Mathlib
import AlignmentTheorem.FramePerturbation

/-!
# Rotation action bounds

This module establishes a bound on the difference between
two linear transformations using their action on three frame
vectors.

The result is the algebraic foundation for bounding the
candidate rotation against the ground-truth rotation.
-/

/-- Bound the difference between two linear maps using their
    action on three frame vectors.

    The point x is expressed in the frame (e1,e2,e3).
    The maps R and S send these frame vectors to f_i and g_i.
    The error is bounded by the coordinate-weighted sum of
    the three frame-vector errors.
-/
theorem rotation_action_bound
    (R S : Vec3 →ₗ[ℝ] Vec3)
    (x e1 e2 e3 f1 f2 f3 g1 g2 g3 : Vec3)
    (c1 c2 c3 : ℝ)
    (hx : x = c1 • e1 + c2 • e2 + c3 • e3)
    (hR1 : R e1 = f1)
    (hR2 : R e2 = f2)
    (hR3 : R e3 = f3)
    (hS1 : S e1 = g1)
    (hS2 : S e2 = g2)
    (hS3 : S e3 = g3) :
    ‖R x - S x‖ ≤
      |c1| * ‖f1 - g1‖ +
      |c2| * ‖f2 - g2‖ +
      |c3| * ‖f3 - g3‖ := by
  -- Apply both linear maps to the coordinate representation of x.
  have hRx :
      R x = c1 • f1 + c2 • f2 + c3 • f3 := by
    rw [hx]
    simp only [map_add, map_smul, hR1, hR2, hR3]
  have hSx :
      S x = c1 • g1 + c2 • g2 + c3 • g3 := by
    rw [hx]
    simp only [map_add, map_smul, hS1, hS2, hS3]
  rw [hRx, hSx]
  -- Rearrange the difference into three individual errors.
  have hdecomp :
      (c1 • f1 + c2 • f2 + c3 • f3) -
      (c1 • g1 + c2 • g2 + c3 • g3) =
      c1 • (f1 - g1) +
      c2 • (f2 - g2) +
      c3 • (f3 - g3) := by
    module
  rw [hdecomp]
  -- Apply the triangle inequality twice.
  calc
    ‖c1 • (f1 - g1) +
        c2 • (f2 - g2) +
        c3 • (f3 - g3)‖
        ≤ ‖c1 • (f1 - g1) +
            c2 • (f2 - g2)‖ +
          ‖c3 • (f3 - g3)‖ := norm_add_le _ _
    _ ≤ ‖c1 • (f1 - g1)‖ +
        ‖c2 • (f2 - g2)‖ +
        ‖c3 • (f3 - g3)‖ := by
          exact add_le_add (norm_add_le _ _) (le_refl _)
    -- Convert norms of scalar multiples into absolute values.
    _ = |c1| * ‖f1 - g1‖ +
        |c2| * ‖f2 - g2‖ +
        |c3| * ‖f3 - g3‖ := by
          simp [norm_smul, Real.norm_eq_abs]
```

---

## FILE: `AlignmentTheorem.lean`

```lean
-- This module serves as the root of the `AlignmentTheorem` library.
-- Import modules here that should be built as part of the library.
import AlignmentTheorem.Basic
```

---

## FILE: `Main.lean`

```lean
import AlignmentTheorem

def main : IO Unit :=
  IO.println s!"Hello, {hello}!"
```

# 7. PROJECT SUMMARY

- Lean files: 23
- Total declarations: 91
- abbrev: 2
- def: 24
- theorem: 65
- Potential issue markers: 12