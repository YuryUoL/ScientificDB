# Formal Verification of 3D Point-Cloud Alignment

This directory contains a Lean 4 / Mathlib formalization of a conditional near-optimality theorem for frame-induced 3D point-cloud alignment.

## Main Result

The main results are in `AlignmentTheorem/FinalTheorem.lean`:

- A perturbation bound for the candidate rotation constructed from two corresponding anchor vectors.
- A pointwise alignment-error bound, including a sharper unsimplified estimate and a simplified bound.
- A bottleneck matching-error bound.
- Proofs that the candidate rotation is orthogonal and has determinant one.
- A final theorem combining the candidate rigid transformation with its error guarantee.

The formalization assumes a supplied correspondence permutation, a ground-truth rigid alignment, bounded point-cloud coordinates, and nondegenerate anchor vectors.

## Project Structure

- `AlignmentTheorem/` — Lean definitions, lemmas, and theorem proofs.
- `AlignmentTheorem/FinalTheorem.lean` — main formalized result.
- `Visualizations/` — proof-dependency and theorem diagrams.
- `lean_context_for_claude.md`, `lean_summary.txt` — supplementary project notes.

## Build and Verification

Requires Lean 4 and Mathlib, with dependencies specified by `lean-toolchain`, `lakefile.toml`, and `lake-manifest.json`.

Build the complete project:

```bash
lake build
