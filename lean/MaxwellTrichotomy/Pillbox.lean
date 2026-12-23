import MaxwellTrichotomy.Basic
/-!
Pillar 1 algebra (Corollary 1.2 of WP19_MAXWELL_TRICHOTOMY_PROOF.md).
The analytic input is the pillbox embedding N_Max(D x (0,h)) >= N_Dir(D): a count, or a Riesz
mean R_gamma, bounded below by a constant m > 0 independent of h, while the volume is a * h.
Then no bound "quantity <= C * volume * Lambda" can hold for all h > 0.
-/
namespace MaxwellTrichotomy
open Lean.Grind
variable {R : Type} [OF R]

/-- For every C, L >= 0 and m, a > 0 some thickness h > 0 makes C * (a h) * L < m. -/
theorem pillbox_small (C a L m : R) (hC : 0 ≤ C) (ha : 0 < a) (hL : 0 ≤ L) (hm : 0 < m) :
    ∃ h : R, 0 < h ∧ C * (a * h) * L < m := by
  have hK : 0 ≤ C * L := Lean.Grind.OrderedRing.mul_nonneg hC hL
  have hK1 : 0 < C * L + 1 := by grind
  have hd : 0 < (C * L + 1) * a := mul_pos' hK1 ha
  have hd0 : (C * L + 1) * a ≠ 0 := by grind
  refine ⟨m / ((C * L + 1) * a), ?_, ?_⟩
  · have hi : 0 < ((C * L + 1) * a)⁻¹ := by
      rcases (show (0 : R) < ((C * L + 1) * a)⁻¹ ∨ (0 : R) = ((C * L + 1) * a)⁻¹ ∨ ((C * L + 1) * a)⁻¹ < (0 : R) by grind) with h | h | h
      · exact h
      · have := Field.mul_inv_cancel hd0; grind
      · have := Lean.Grind.OrderedRing.mul_neg_of_pos_of_neg hd h
        have := Field.mul_inv_cancel hd0; grind
    have := mul_pos' hm hi
    grind
  · have e : C * (a * (m / ((C * L + 1) * a))) * L = (C * L) * (m / (C * L + 1)) := by
      have : (C * L + 1) ≠ 0 := by grind
      have : a ≠ 0 := by grind
      grind
    rw [e]
    have hq : C * L * (m / (C * L + 1)) = m - m / (C * L + 1) := by
      have : (C * L + 1) ≠ 0 := by grind
      grind
    rw [hq]
    have hi : 0 < (C * L + 1)⁻¹ := by
      have h0 : (C * L + 1) ≠ 0 := by grind
      rcases (show (0 : R) < (C * L + 1)⁻¹ ∨ (0 : R) = (C * L + 1)⁻¹ ∨ (C * L + 1)⁻¹ < (0 : R) by grind) with h | h | h
      · exact h
      · have := Field.mul_inv_cancel h0; grind
      · have := Lean.Grind.OrderedRing.mul_neg_of_pos_of_neg hK1 h
        have := Field.mul_inv_cancel h0; grind
    have := mul_pos' hm hi
    grind

/-- No uniform volume bound: if Q h >= m > 0 for all h > 0 (pillbox embedding), then for every
C, L >= 0 there is h > 0 with C * (a h) * L < Q h. -/
theorem no_uniform_volume_bound (Q : R → R) (C a L m : R) (hC : 0 ≤ C) (ha : 0 < a)
    (hL : 0 ≤ L) (hm : 0 < m) (hQ : ∀ h, 0 < h → m ≤ Q h) :
    ∃ h : R, 0 < h ∧ C * (a * h) * L < Q h := by
  obtain ⟨h, hh, hlt⟩ := pillbox_small C a L m hC ha hL hm
  exact ⟨h, hh, by have := hQ h hh; grind⟩

end MaxwellTrichotomy
