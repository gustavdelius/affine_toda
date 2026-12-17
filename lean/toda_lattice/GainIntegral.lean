import NeighbourGain

open Real Finset MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN
variable {X : Type} {D γ : ℝ} {m N : ℕ} {d : X → X → ℝ}

def Enough (D : ℝ) (m : ℕ) (d : X → X → ℝ) (x : Fin N → X) (i : Fin N) (r : ℝ) :=
  0 < r ∧ (D ≤ r ∨ ∃ s : Finset (Fin N), i ∈ s ∧ m < s.card ∧
    ∀ j ∈ s, j ≠ i → d (x i) (x j) ≤ r)

variable [MetricSpace X] [MeasurableSpace X] [Nonempty X] {μ : Measure X} [IsFiniteMeasure μ]

theorem gain_integral (h : Planar μ d) (hD : 0 < D) (hm : 0 < m)
    (hg : 0 ≤ γ) (hu : γ < 2*m/(m+1)) :
    ∃ C : ℝ≥0∞, C ≠ ⊤ ∧ ∀ (N : ℕ) (r : (Fin N → X) → Fin N → ℝ),
    (∀ᵐ x ∂Measure.pi (fun _ : Fin N => μ), ∀ i, Enough D m d x i (r x i)) →
    (∫⁻ x, ENNReal.ofReal (exp (γ/2 * ∑ i, gain D (N+1) (r x i)))
      ∂Measure.pi (fun _ => μ)) ≤ C ^ N := by
  let t := γ/2 * ((m:ℝ)+1)/m
  have ht : 0 ≤ t := by unfold t; positivity
  have ht' : t < 1 := by
    rw [lt_div_iff₀ (by positivity)] at hu
    unfold t
    rw [div_lt_iff₀ (by positivity)]
    linarith
  obtain ⟨C,hC⟩ := uniform_step h ht ht' (by simp : (1:ℝ≥0∞) ≠ ⊤)
  refine ⟨ENNReal.ofReal C,ENNReal.ofReal_ne_top,?_⟩
  intro N r hr
  let v : Fin 0 → X := Fin.elim0
  let k := scaled d (N+1)
  have hs : Step μ (base 1 k v) k t C (Fintype.card (Fin N)) := by
    simpa only [k,Fintype.card_fin,Nat.add_zero] using hC v N
  conv_rhs => rw [← Fintype.card_fin N]
  apply average_integral hs
  filter_upwards [hr] with x hx
  let u := fun i => gain D (N+1) (r x i)
  have hn : 0 < N+1 := by omega
  have he (i) (hi : 0 < u i) : ∃ s : Finset (Fin N), i ∈ s ∧ m < s.card ∧
      ∀ j ∈ s, j ≠ i → ENNReal.ofReal (exp (u i)) ≤ k (x i) (x j) := by
    obtain ⟨hp,hd|⟨s,hs1,hs2,hs3⟩⟩ := hx i
    · exact False.elim (not_lt_of_ge hd (gain_active hD hn hp hi).1)
    exact ⟨s,hs1,hs2,fun j hj hji => gain_scaled hD hn hp hi _ _
      (dist_nonneg.trans (h.lower _ _)) (hs3 j hj hji)⟩
  obtain ⟨f,hf,hf'⟩ := neighbour_scores (b := base 1 k v) x u
    (fun i => gain_nonneg _ _ _) (fun _ => le_sup_left) he
  refine ⟨fun p => t * ∑ i, f p i, ENNReal.ofReal_le_ofReal (exp_le_exp.mpr ?_),
    fun p => ordered_product ht x p _ (hf p)⟩
  rw [average_mul]
  refine le_trans ?_ (mul_le_mul_of_nonneg_left hf' ht)
  change γ/2 * ∑ i, u i ≤ _
  rw [← mul_assoc,show t * ((m:ℝ)/(m+1)) = γ/2 by unfold t; field_simp]

end Toda.NN
