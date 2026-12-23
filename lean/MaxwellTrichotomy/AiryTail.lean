import MaxwellTrichotomy.Basic
/-!
Algebra of the Airy tail (paper.md, sections on the Airy comparison and the tail).
Only polynomial facts and the final assembly are formalised. The analytic inputs (Sturm comparison,
Airy phase, smooth sum, decimal constants) enter as hypotheses and are proved in the paper, not here.
1. Four polynomial inequalities behind the sign of the Langer remainder and the shape of B.
2. Scaling: a loss b k^2 with b <= m K is at most m k^3 for every k >= K.
3. Assembly: actual <= smooth + excess, smooth <= weyl - saving, excess <= saving.
-/
namespace MaxwellTrichotomy
open Lean.Grind
variable {R : Type} [OF R]

theorem sq_nn (a : R) : 0 ≤ a * a := by
  rcases (show 0 ≤ a ∨ 0 ≤ -a by grind) with h | h
  · exact Lean.Grind.OrderedRing.mul_nonneg h h
  · have := Lean.Grind.OrderedRing.mul_nonneg h h
    grind

/-- Oscillatory side of the Langer remainder, u = tan^2 >= 0. -/
theorem langer_osc (u : R) (hu : 0 ≤ u) :
    (6 * u + 5) * (6 * u + 5) * (6 * u + 5)
      ≤ 5 * ((4 * u + 5) * (4 * u + 5)) * ((1 + u) * (1 + u)) := by
  have h2 := Lean.Grind.OrderedRing.mul_nonneg hu hu
  have h3 := Lean.Grind.OrderedRing.mul_nonneg h2 hu
  have h4 := Lean.Grind.OrderedRing.mul_nonneg h3 hu
  grind

/-- Evanescent side, for every v (used on 0 <= v < 5/6). -/
theorem langer_evan (v : R) :
    (5 - 6 * v) * (5 - 6 * v) * (5 - 6 * v)
      ≤ 5 * ((5 - 4 * v) * (5 - 4 * v)) * ((1 - v) * (1 - v)) := by
  have h1 := sq_nn (v * (v - 9 / 10))
  have h2 := sq_nn v
  grind

/-- Third derivative of the inverse Langer map: with r^2 = 9 (u-1)^2 + 16,
(13u^2-14u+25)^2 - (5-u)^2 r^2 >= 0. -/
theorem third_deriv_poly (u : R) :
    ((5 - u) * (5 - u)) * (9 * ((u - 1) * (u - 1)) + 16)
      ≤ (13 * (u * u) - 14 * u + 25) * (13 * (u * u) - 14 * u + 25) := by
  have h1 := sq_nn (u * (u - 4 / 5))
  have h2 := sq_nn u
  grind

/-- Quadratic used for the monotonicity of B / sin. -/
theorem b_mono_quad (u : R) : 0 < 3 * (u * u) - 8 * u + 8 := by
  have h1 := sq_nn (u - 4 / 3)
  grind

/-- A quadratic loss is absorbed by a cubic one beyond K. -/
theorem loss_scaling (b m K k : R) (hm : 0 ≤ m) (hb : b ≤ m * K) (hk : K ≤ k) :
    b * (k * k) ≤ m * (k * k * k) := by
  have h1 : m * K ≤ m * k := mul_le_mul_l hm hk
  have h2 : (k * k) * b ≤ (k * k) * (m * k) := mul_le_mul_l (sq_nn k) (by grind)
  grind

/-- Tail budget: cubic loss a k^3 and quadratic loss b k^2 against the saving c k^3. -/
theorem tail_budget (a b c K k : R) (hac : a ≤ c) (hK : b ≤ (c - a) * K) (hk : K ≤ k) :
    a * (k * k * k) + b * (k * k) ≤ c * (k * k * k) := by
  have h := loss_scaling b (c - a) K k (by grind) hK hk
  grind

/-- Final assembly of the tail theorem from its analytic parts. -/
theorem airy_tail_assembly (R1 smooth excess weyl saving : R)
    (h1 : R1 ≤ smooth + excess) (h2 : smooth ≤ weyl - saving) (h3 : excess ≤ saving) :
    R1 ≤ weyl := by
  grind

/-- Tail plus finite certificate give the bound for every k >= 0. -/
theorem all_k_of_tail_and_certificate (Riesz Weyl : R → R) (K : R)
    (tail : ∀ k, K ≤ k → Riesz k ≤ Weyl k)
    (cert : ∀ k, 0 ≤ k → k ≤ K → Riesz k ≤ Weyl k) :
    ∀ k, 0 ≤ k → Riesz k ≤ Weyl k := by
  intro k hk
  rcases (show K ≤ k ∨ k ≤ K by grind) with h | h
  · exact tail k h
  · exact cert k hk h

end MaxwellTrichotomy
