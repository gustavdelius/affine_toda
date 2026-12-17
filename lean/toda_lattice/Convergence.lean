import Series
import CellIntegral

open MeasureTheory Filter Topology
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {P L γ A B : ℝ} [Fact (0 < P)] {M : ℕ}

def area (P L : ℝ) [Fact (0 < P)] (N : ℕ) :=
  Measure.pi (fun _ : Fin N => cylinder P L)

abbrev Density (P : ℝ) := (N : ℕ) → (Fin N → Point P) → ℝ

def term (L : ℝ) (F : Density P) (n : ℕ) := ∫ x, F n x ∂area P L n

def Xi (L : ℝ) (F : Density P) := ∑' n, term L F n

/-- Apply dominated convergence in position space at each order, then
in particle number. F includes the species sum and its Taylor coefficient. -/
theorem cylinder_limit (hL : 0 < L) (hg : 0 ≤ γ) (hu : γ < 1)
    (v : Fin M → Point P) (hv : Function.Injective v)
    (F : ℕ → Density P) (G : Density P) (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hm : ∀ k n, AEStronglyMeasurable (F k n) (area P L n))
    (hd : ∀ k n, ∀ᵐ x ∂area P L n, ‖F k n x‖ ≤
      A * B ^ n / n.factorial * (integrand (min P L / 4) γ v x).toReal)
    (hl : ∀ n, ∀ᵐ x ∂area P L n, Tendsto (fun k => F k n x) atTop (𝓝 (G n x))) :
    (∀ k n, Integrable (F k n) (area P L n)) ∧
    (∀ n, Integrable (G n) (area P L n)) ∧
    (∀ n, Tendsto (fun k => term L (F k) n) atTop (𝓝 (term L G n))) ∧
    (∀ k, Summable (term L (F k))) ∧ Summable (term L G) ∧
    Tendsto (fun k => Xi L (F k)) atTop (𝓝 (Xi L G)) := by
  obtain ⟨C,hC,h⟩ := integral_bound P L hL hg hu
  obtain ⟨c,_,hc⟩ := h M v hv
  let b (n : ℕ) (x : Fin n → Point P) :=
    A * B ^ n / n.factorial * (integrand (min P L / 4) γ v x).toReal
  have hi (n : ℕ) : Integrable (b n) (area P L n) := (hc n).2.1.const_mul _
  have ht (n : ℕ) : Tendsto (fun k => term L (F k) n) atTop (𝓝 (term L G n)) :=
    tendsto_integral_of_dominated_convergence (b n) (fun k => hm k n) (hi n)
      (fun k => hd k n) (hl n)
  refine ⟨fun k n => (hi n).mono' (hm k n) (hd k n), ?_, ht, ?_⟩
  · intro n
    refine (hi n).mono' (aestronglyMeasurable_of_tendsto_ae atTop (fun k => hm k n) (hl n)) ?_
    filter_upwards [hl n, ae_all_iff.mpr (fun k => hd k n)] with x hx hx'
    exact le_of_tendsto hx.norm (Eventually.of_forall hx')
  · have hs := (summable_envelope M (mul_nonneg hB hC)
      (show 0 ≤ γ / 2 by positivity) (by linarith)).mul_left (A * c)
    refine series_limit (f := fun k => term L (F k)) hs ht ?_
    intro k n
    refine (norm_integral_le_of_norm_le (hi n) (hd k n)).trans ?_
    unfold b
    rw [integral_const_mul]
    refine (mul_le_mul_of_nonneg_left (hc n).2.2 (by positivity :
      0 ≤ A * B ^ n / n.factorial)).trans_eq ?_
    simp only [envelope, mul_pow]
    ring

theorem normalized_limit {F G : ℕ → ℝ} {f g : ℝ}
    (hf : Tendsto F atTop (𝓝 f)) (hg : Tendsto G atTop (𝓝 g))
    (h0 : ∀ k, 1 ≤ G k) :
    1 ≤ g ∧ Tendsto (fun k => F k / G k) atTop (𝓝 (f / g)) := by
  have h : 1 ≤ g := ge_of_tendsto hg (Eventually.of_forall h0)
  exact ⟨h, hf.div hg (by linarith)⟩

end Toda.NN
