/-
Copyright (c) 2026 Tomislav Marić. All rights reserved.
Released under GNU General Public License version 3 or later.
Authors: Tomislav Marić
-/
import Mathlib.Tactic

set_option linter.style.header false
set_option linter.style.longLine false

/-!
# Symbol of the interior update for a velocity along a mesh axis

Stability of the interior semi-Lagrangian update on a lattice of cubes for a velocity along a mesh axis.

The 26-point weighted least-squares quadratic fit (weights 1/|xi|^2) gives, for the departure point
xi_d = (-C, 0, 0) and the Fourier mode exp(i theta . xi) with x = cos theta_1, y = cos theta_2,
z = cos theta_3 and s = sin theta_1, the symbol

    G = 1 - i C S + (C^2/2) Q

with the polynomials `S` and `Q` below. They are derived from the fit, in exact rational
arithmetic, by docs/analysis-amplification-sl/sympy/axis_symbol_bound.py; that step is not part of this
file. The theorem states |G|^2 <= 1 for every Fourier mode and every Courant number 0 <= C <= 1.
-/

namespace SlTransportProofs

/-- Symbol of the first derivative along the axis, divided by the imaginary unit. -/
noncomputable def S (y z s : ℝ) : ℝ := s * (4*y*z + 3*y + 3*z + 3) / 13

/-- Symbol of the second derivative along the axis. -/
noncomputable def Q (x y z : ℝ) : ℝ :=
  (8*x*y*z + 13*x*y + 13*x*z + 20*x - 14*y*z - 7*y - 7*z - 26) / 27

/-- The bound at the Courant number one: a certificate with nonnegative Bernstein coefficients. -/
theorem bound_at_one (x y z s : ℝ) (hs : s^2 + x^2 = 1)
    (hx : |x| ≤ 1) (hy : |y| ≤ 1) (hz : |z| ≤ 1) :
    (S y z s)^2 + Q x y z + (Q x y z)^2 / 4 ≤ 0 := by
  obtain ⟨hx1, hx2⟩ := abs_le.mp hx
  obtain ⟨hy1, hy2⟩ := abs_le.mp hy
  obtain ⟨hz1, hz2⟩ := abs_le.mp hz
  have a1 : 0 ≤ 1 + x := by linarith
  have a2 : 0 ≤ 1 - x := by linarith
  have b1 : 0 ≤ 1 + y := by linarith
  have b2 : 0 ≤ 1 - y := by linarith
  have c1 : 0 ≤ 1 + z := by linarith
  have c2 : 0 ≤ 1 - z := by linarith
  have hs2 : s^2 = 1 - x^2 := by linarith
  have key : (0:ℝ) ≤ (95823/4)*((1-x)*(1-x)*(1+y)*(1+y)*(1-z)*(1+z))
    + (10647/2)*((1-x)*(1-x)*(1+y)*(1+y)*(1-z)*(1-z))
    + (95823/4)*((1-x)*(1-x)*(1-y)*(1+y)*(1+z)*(1+z))
    + 33462*((1-x)*(1-x)*(1-y)*(1+y)*(1-z)*(1+z))
    + (45123/4)*((1-x)*(1-x)*(1-y)*(1+y)*(1-z)*(1-z))
    + (10647/2)*((1-x)*(1-x)*(1-y)*(1-y)*(1+z)*(1+z))
    + (45123/4)*((1-x)*(1-x)*(1-y)*(1-y)*(1-z)*(1+z))
    + 5915*((1-x)*(1-x)*(1-y)*(1-y)*(1-z)*(1-z))
    + (169533/4)*((1+x)*(1-x)*(1+y)*(1+y)*(1-z)*(1+z))
    + (26649/4)*((1+x)*(1-x)*(1+y)*(1+y)*(1-z)*(1-z))
    + (169533/4)*((1+x)*(1-x)*(1-y)*(1+y)*(1+z)*(1+z))
    + 40527*((1+x)*(1-x)*(1-y)*(1+y)*(1-z)*(1+z))
    + (75987/4)*((1+x)*(1-x)*(1-y)*(1+y)*(1-z)*(1-z))
    + (26649/4)*((1+x)*(1-x)*(1-y)*(1-y)*(1+z)*(1+z))
    + (75987/4)*((1+x)*(1-x)*(1-y)*(1-y)*(1-z)*(1+z))
    + (22197/2)*((1+x)*(1-x)*(1-y)*(1-y)*(1-z)*(1-z))
    + (13689/2)*((1+x)*(1+x)*(1-y)*(1+y)*(1-z)*(1+z))
    + (13689/2)*((1+x)*(1+x)*(1-y)*(1+y)*(1-z)*(1-z))
    + (13689/2)*((1+x)*(1+x)*(1-y)*(1-y)*(1-z)*(1+z))
    + (10647/2)*((1+x)*(1+x)*(1-y)*(1-y)*(1-z)*(1-z)) := by
    positivity
  have e : (S y z s)^2 = (1 - x^2) * ((4*y*z + 3*y + 3*z + 3) / 13)^2 := by
    unfold S; rw [← hs2]; ring
  rw [e]; unfold Q
  nlinarith [key]

/-- |G|^2 <= 1 for 0 <= C <= 1 and every Fourier mode. -/
theorem axis_symbol_le_one (C θ₁ θ₂ θ₃ : ℝ) (h0 : 0 ≤ C) (h1 : C ≤ 1) :
    (1 + C^2 / 2 * Q (Real.cos θ₁) (Real.cos θ₂) (Real.cos θ₃))^2
      + (C * S (Real.cos θ₂) (Real.cos θ₃) (Real.sin θ₁))^2 ≤ 1 := by
  have b := bound_at_one (Real.cos θ₁) (Real.cos θ₂) (Real.cos θ₃) (Real.sin θ₁)
    (Real.sin_sq_add_cos_sq θ₁) (Real.abs_cos_le_one _) (Real.abs_cos_le_one _) (Real.abs_cos_le_one _)
  set q := Q (Real.cos θ₁) (Real.cos θ₂) (Real.cos θ₃)
  set p := S (Real.cos θ₂) (Real.cos θ₃) (Real.sin θ₁)
  have hC : C^2 ≤ 1 := by nlinarith
  have hC0 : 0 ≤ C^2 := sq_nonneg C
  have h : p^2 + q + C^2 * (q^2 / 4) ≤ 0 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hC) (sq_nonneg q)]
  nlinarith [mul_nonneg hC0 (neg_nonneg.mpr h)]

end SlTransportProofs
