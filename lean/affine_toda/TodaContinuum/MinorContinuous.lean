module

public import TodaContinuum.MinorRatioLimit

/-! A nonzero Fredholm determinant gives a bounded continuous resolvent
kernel, with the given measure fixed. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory Toda.Fredholm
variable {α : Type*} {K : α → α → ℂ} {D : ℝ}

theorem joint_continuous {β : Type*} [TopologicalSpace β]
    {F : ℕ → β → ℂ} {g : β → ℂ} (h : Joint F g Set.univ) : Continuous g := by
  refine continuous_iff_continuousAt.mpr fun z => ?_
  rw [ContinuousAt,Metric.tendsto_nhds]
  intro ε p
  have H := h z (Set.mem_univ _)
  rw [nhdsWithin_univ] at H
  obtain ⟨l,hl,r,hr,t⟩ := eventually_prod_iff.mp (Metric.tendsto_nhds.mp H (ε / 2) (half_pos p))
  filter_upwards [hr] with y hy
  exact lt_of_le_of_lt (le_of_tendsto (((pointwise h (Set.mem_univ y)).dist tendsto_const_nhds))
    (hl.mono fun _ hm => (t hm hy).le)) (half_lt_self p)

variable [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
    {μ : Measure α} [IsFiniteMeasure μ]
    {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}

theorem regular (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : Continuous (Function.uncurry K)) (hd : 0 ≤ D) (b : ∀ i j, ‖K i j‖ ≤ D)
    (nz : det μ K ≠ 0) :
    Continuous (Function.uncurry (resolvent μ K)) ∧
    ∃ B : ℝ, 0 ≤ B ∧ ∀ a t, ‖resolvent μ K a t‖ ≤ B := by
  constructor
  · let L := fun p : α × α => border K p.1 p.2
    have C : ContinuousOn (fun p : (α × α) × α × α => L p.1 p.2.1 p.2.2)
        (Set.univ ×ˢ Set.univ) := by
      have A : Continuous (fun p : (α × α) × α × α => K p.2.1 p.2.2) :=
        c.comp continuous_snd
      have B : Continuous (fun p : (α × α) × α × α => K p.2.1 p.1.2) :=
        c.comp (continuous_snd.fst.prodMk continuous_fst.snd)
      have F : Continuous (fun p : (α × α) × α × α => K p.1.1 p.2.2) :=
        c.comp (continuous_fst.fst.prodMk continuous_snd.snd)
      exact (A.add (B.mul F)).continuousOn
    have j := joint_det (K := L) hl hx C (fun _ _ => ⟨D+D*D,by positivity,
      Eventually.of_forall fun p n i l => border_bound hd b p.1 p.2 _ _⟩)
    exact (continuous_const.add c).sub ((joint_continuous j).div_const _)
  · have d := (estimates hl hx c hd (fun n i j => b (x n i) (x n j))).2
    obtain ⟨G,hG⟩ := ratio_bound hl hd b d nz
    refine ⟨max G 0,le_max_right _ _,fun a t => ?_⟩
    have e := ratio_limit hl hx c hd b nz (tendsto_const_nhds (x := a))
      (tendsto_const_nhds (x := t))
    exact (le_of_tendsto e.norm (hG.mono fun _ g => g a t)).trans (le_max_left _ _)

end Toda.Minor
