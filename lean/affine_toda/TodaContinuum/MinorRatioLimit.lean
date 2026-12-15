module

public import TodaContinuum.MinorRatio
public import TodaContinuum.Converge

/-! Moving test points in the determinant quotient. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory Toda.Fredholm
variable {α : Type*} {K : α → α → ℂ} {D : ℝ}

def resolvent [MeasurableSpace α] (μ : Measure α) (K : α → α → ℂ) (a t : α) :=
  1 + K a t - det μ (border K a t) / det μ K

variable [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
    {μ : Measure α} [IsFiniteMeasure μ]
    {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}

theorem ratio_limit (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (c : Continuous (Function.uncurry K)) (hd : 0 ≤ D) (b : ∀ i j, ‖K i j‖ ≤ D)
    (nz : det μ K ≠ 0)
    {a t : α} {u v : ℕ → α} (ha : Tendsto u atTop (𝓝 a)) (ht : Tendsto v atTop (𝓝 t)) :
    Tendsto (fun n => ratio K (x n) (cell μ (label n)) (u n) (v n))
      atTop (𝓝 (resolvent μ K a t)) := by
  let L := fun p : α × α => border K p.1 p.2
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
  have e := j (a,t) (Set.mem_univ _)
  rw [nhdsWithin_univ] at e
  have s := e.comp (tendsto_id.prodMk (ha.prodMk_nhds ht))
  have r := (estimates hl hx c hd (fun n i j => b (x n i) (x n j))).2
  exact ((c.tendsto (a,t)).comp (ha.prodMk_nhds ht)).const_add (1:ℂ) |>.sub (s.div r nz)

end Toda.Minor
