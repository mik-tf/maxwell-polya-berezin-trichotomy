import MaxwellTrichotomy.Basic
/-!
Pillar 2 algebra (WP19_MAXWELL_TRICHOTOMY_PROOF.md).
1. Sharp Maxwell Berezin constant: with s = sqrt(lambda), W = V s^3 / (6 pi^2) and
   L1 = 1 / (15 pi^2), (4/5) W s^2 = 2 L1 V s^5.
2. Unit ball: V = 4 pi / 3 gives 2W = 4 s^3 / (9 pi) and the bound 8 s^5 / (45 pi).
3. Hermite floor identity floor(a + 1/4) + floor(a + 3/4) = floor(2a + 1/2), reduced to integers:
   with n = floor(4a) both sides depend only on n (floor(y/q) = floor(floor(y)/q) for q in Nat).
-/
namespace MaxwellTrichotomy
open Lean.Grind
variable {R : Type} [OF R]

theorem berezin_constant (V s p2 : R) (hp : p2 ≠ 0) :
    (4 / 5) * (V * (s * s * s) / (6 * p2)) * (s * s)
      = 2 * (1 / (15 * p2)) * V * (s * s * s * s * s) := by
  grind

theorem ball_weyl (s p : R) (hp : p ≠ 0) :
    2 * ((4 * p / 3) * (s * s * s) / (6 * (p * p))) = 4 * (s * s * s) / (9 * p) := by
  grind

theorem ball_berezin (s p : R) (hp : p ≠ 0) :
    2 * (1 / (15 * (p * p))) * (4 * p / 3) * (s * s * s * s * s) = 8 * (s * s * s * s * s) / (45 * p) := by
  grind

/-- C_Max closed form: 35 / ((4 / (9 p)) k^3) = 315 p / (4 k^3). -/
theorem cmax_form (k p : R) (hp : p ≠ 0) (hk : k ≠ 0) :
    35 / ((4 / (9 * p)) * (k * k * k)) = 315 * p / (4 * (k * k * k)) := by
  grind

/-- Hermite identity at quarter resolution: for every integer n = floor(4a),
floor((n+1)/4) + floor((n+3)/4) = floor((n+1)/2) (Int division by a positive literal is floor). -/
theorem hermite_quarter (n : Int) : (n + 1) / 4 + (n + 3) / 4 = (n + 1) / 2 := by
  omega

end MaxwellTrichotomy
