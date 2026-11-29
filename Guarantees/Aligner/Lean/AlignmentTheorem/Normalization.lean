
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
