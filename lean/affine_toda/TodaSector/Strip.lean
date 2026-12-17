module

public import TodaSector.Inverse

/-! Quantitative continuation from a left half-plane by Neumann steps.
A lower bound that persists along a horizontal ray suffices. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Filter Topology Complex MeasureTheory Set

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {A : E →ₗ.[ℂ] E} {z : ℂ} {α v a b c t : ℝ}

def Lower (A : E →ₗ.[ℂ] E) (z : ℂ) (d : ℝ) : Prop :=
  ∀ x : A.domain, d * ‖(x:E)‖ ≤ ‖(-z) • (x:E) - A x‖

def Strip (A : E →ₗ.[ℂ] E) (α v : ℝ) : Prop :=
  ∀ (z : ℂ) (d : ℝ), d ≤ α-z.re ∨ d ≤ |z.im|-v → Lower A z d

def Left (A : E →ₗ.[ℂ] E) : Prop :=
  ∃ b : ℝ, ∀ z : ℂ, z.re < b → -z ∈ A.resolventSet

variable (s : Strip A α v) (l : Left A)
include s l

theorem outside {d : ℝ} (hd : 0 < d) (hz : d ≤ α-z.re ∨ d ≤ |z.im|-v) :
    -z ∈ A.resolventSet := by
  obtain ⟨b,p⟩ := l
  have q (n : ℕ) : ∀ w : ℂ, w.re < b+n*(d/2) →
      (d ≤ α-w.re ∨ d ≤ |w.im|-v) → -w ∈ A.resolventSet := by
    induction n with
    | zero =>
      intro w hw _
      exact p w (by simpa using hw)
    | succ n ih =>
      intro w hw e
      let u := w - ↑(d/2)
      have r : -u ∈ A.resolventSet := by
        apply ih
        · simp only [u,sub_re,ofReal_re]
          push_cast at hw
          linarith
        · simp only [u,sub_re,ofReal_re,sub_im,ofReal_im,sub_zero]
          exact e.imp_left (fun h => by linarith)
      have m := (LinearPMap.isResolventAt_resolvent r).norm_le_inv hd
        (s u d (by
          simp only [u,sub_re,ofReal_re,sub_im,ofReal_im,sub_zero]
          exact e.imp_left (fun h => by linarith)))
      apply TauCeti.LinearPMap.mem_resolventSet_of_norm_mul_lt_one r
      rw [neg_sub_neg,show u-w = -↑(d/2) by unfold u; abel,
        norm_neg,Complex.norm_real,Real.norm_of_nonneg (by positivity)]
      exact (mul_le_mul_of_nonneg_left m (by positivity)).trans_lt
        ((mul_inv_lt_iff₀ hd).mpr (by linarith))
  obtain ⟨n,h⟩ := exists_nat_gt ((z.re-b)/(d/2))
  exact q n z (by linarith [(div_lt_iff₀ (by positivity : 0 < d/2)).mp h]) hz

theorem bound {d : ℝ} (hd : 0 < d) (hz : d ≤ α-z.re ∨ d ≤ |z.im|-v) :
    ‖R A z‖ ≤ d⁻¹ :=
  (LinearPMap.isResolventAt_resolvent (outside s l hd hz)).norm_le_inv hd (s z d hz)

theorem region (ha : a < α) (hc : v < c) (hz : z.re ≤ a ∨ c ≤ |z.im|) :
    -z ∈ A.resolventSet := by
  rcases hz with h|h
  · exact outside s l (sub_pos.mpr ha) (.inl (by linarith))
  · exact outside s l (sub_pos.mpr hc) (.inr (by linarith))

end Toda.Sector
