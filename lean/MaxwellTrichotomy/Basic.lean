/-!
Zero-Mathlib prelude for the WP19 Maxwell trichotomy scaffold. Everything is generic over an
ordered field-like type R (instantiated by Rat; the real numbers are the intended model).
Analytic inputs (spectra, Weyl terms, cited theorems) enter downstream only as hypotheses.
-/
namespace MaxwellTrichotomy
open Lean.Grind

class OF (R : Type) extends Field R, LE R, LT R, Std.IsLinearOrder R, OrderedRing R,
  Std.LawfulOrderLT R

instance : OF Rat where

instance (R : Type) [OF R] : NatCast R := Lean.Grind.Semiring.natCast

variable {R : Type} [OF R]

theorem mul_le_mul_l {a b c : R} (h : 0 ≤ a) (h2 : b ≤ c) : a * b ≤ a * c := by
  have := Lean.Grind.OrderedRing.mul_nonneg h (show 0 ≤ c - b by grind)
  grind

theorem mul_pos' {a b : R} (ha : 0 < a) (hb : 0 < b) : 0 < a * b :=
  Lean.Grind.OrderedRing.mul_pos ha hb

end MaxwellTrichotomy
