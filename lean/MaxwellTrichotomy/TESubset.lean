import MaxwellTrichotomy.Basic
/-!
Pillar 3 and Theorem 2.3 count arithmetic (WP19_MAXWELL_TRICHOTOMY_PROOF.md).
Inputs as hypotheses: N_TE + floor(k/pi) = N_Dir on the ball (exact spectral identity),
N_Dir <= W (CITED: Polya for balls, FLPS 2023), N_TM,l <= N_TE,l + 1 for l(l+1) < k^2 (interlacing).
-/
namespace MaxwellTrichotomy
open Lean.Grind
variable {R : Type} [OF R]

/-- TE below Dirichlet below Weyl. -/
theorem te_le_weyl (NTE NDir f W : R) (hf : 0 ≤ f) (hsplit : NTE + f = NDir)
    (hpolya : NDir ≤ W) : NTE ≤ W := by
  grind

/-- Same deduction for Riesz means: R1_TE <= R1_Dir <= Berezin bound. -/
theorem te_riesz_le (RTE RDir B : R) (hsub : RTE ≤ RDir) (hber : RDir ≤ B) : RTE ≤ B := by
  grind

/-- Sum_{l=1}^{L} (2l+1), as a Nat recursion. -/
def oddSum : Nat → Nat
  | 0 => 0
  | L + 1 => oddSum L + (2 * (L + 1) + 1)

theorem oddSum_eq (L : Nat) : oddSum L + 1 = (L + 1) * (L + 1) := by
  induction L with
  | zero => rfl
  | succ L ih =>
    simp only [oddSum]
    have : (L + 1 + 1) * (L + 1 + 1) = (L + 1) * (L + 1) + 2 * (L + 1) + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]; omega
    omega

/-- Turning point bound: L(L+1) < k^2 with L, k >= 0 gives L^2 + 2L < k^2 + k. -/
theorem turning_bound (L k : R) (hL : 0 ≤ L) (hk : 0 ≤ k) (h : L * (L + 1) < k * k) :
    L * L + 2 * L < k * k + k := by
  have hLk : L < k := by
    rcases (show L < k ∨ L = k ∨ k < L by grind) with h1 | h1 | h1
    · exact h1
    · subst h1; grind
    · have a1 : k * k ≤ k * L := mul_le_mul_l hk (by grind)
      have a2 : L * k ≤ L * L := mul_le_mul_l hL (by grind)
      have : k * L = L * k := by grind
      grind
  grind

/-- Theorem 2.3 shape: N_Max <= 2 N_TE + S, N_TE <= W, S <= k^2 + k give N_Max <= 2W + k^2 + k. -/
theorem max_tail (NMax NTE S W k : R) (h1 : NMax ≤ 2 * NTE + S) (h2 : NTE ≤ W)
    (h3 : S ≤ k * k + k) : NMax ≤ 2 * W + (k * k + k) := by
  grind

end MaxwellTrichotomy
