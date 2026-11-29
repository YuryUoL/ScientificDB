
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
