module

public import TodaDet.SplitQuadrature
public import TodaDet.SplitConverge
public import TodaContinuum.MinorAction

/-! The determinant of the varying kernel and that of the finite
channel matrix have the same limit. -/
@[expose] public section
noncomputable section
namespace Toda.SplitDet
open Filter Topology MeasureTheory Toda.Fredholm

variable {α C : Type*} [Fintype C] [MeasurableSpace α] [TopologicalSpace α]
    {μ : Measure α} [IsFiniteMeasure μ]
    {K L : α → α → ℂ} {Y : α → C → ℂ} {Q : C → α → ℂ}
    {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → α} {l : ∀ n, α → Fin (N n)}

theorem kernel_limit (hl : ∀ n, Measurable (l n))
    (hx : ∀ t, Tendsto (fun n => x n (l n t)) atTop (𝓝 t))
    (kl : Minor.Good L) (cy : ∀ c, Continuous (fun t => Y t c)) (cq : ∀ c, Continuous (Q c))
    {B : ℝ} (p : 0 ≤ B) (by₀ : ∀ t c, ‖Y t c‖ ≤ B) (bq : ∀ c t, ‖Q c t‖ ≤ B)
    (e : ∀ s t, K s t = L s t + ∑ c, (Y s c + ∫ v, L s v * Y v c ∂μ) * Q c t) :
    Tendsto (fun n => (1 + Minor.weighted
      (sample (modified L Y Q (x n) (cell μ (l n))) (x n)) (cell μ (l n))).det)
      atTop (𝓝 (Fredholm.det μ K)) := by
  obtain ⟨D,d,bl⟩ := kl.bound
  have rd : 0 ≤ D + ∑ _ : C, (B + μ.real Set.univ * (D * B)) * B :=
    add_nonneg d (Finset.sum_nonneg fun _ _ =>
      mul_nonneg (add_nonneg p (mul_nonneg measureReal_nonneg (mul_nonneg d p))) p)
  refine varying (x := x) (G := fun n => modified L Y Q (x n) (cell μ (l n))) hl ?_ rd
    (fun n i j => modified_bound _ (hl n) d bl p by₀ bq _ _)
  intro s t
  rw [e]
  refine Tendsto.add ((kl.cont.tendsto (s,t)).comp ((hx s).prodMk_nhds (hx t))) ?_
  refine tendsto_finsetSum Finset.univ fun c _ => ?_
  have u := conv_limit (μ := μ) (x := x) (f := fun n => L (x n (l n s)))
    (g := fun v => Y v c) (q := L s) hl (fun n => bl _) (fun v => by₀ v c) d
    (fun v => (kl.cont.tendsto (s,v)).comp ((hx s).prodMk_nhds (hx v)))
    (fun v => ((cy c).tendsto v).comp (hx v))
  exact ((((cy c).tendsto s).comp (hx s)).add u).mul (((cq c).tendsto t).comp (hx t))

theorem channel_limit [DecidableEq C] (hl : ∀ n, Measurable (l n))
    (hx : ∀ t, Tendsto (fun n => x n (l n t)) atTop (𝓝 t))
    (cy : ∀ c, Continuous (fun t => Y t c)) (cq : ∀ c, Continuous (Q c))
    {B : ℝ} (p : 0 ≤ B) (by₀ : ∀ t c, ‖Y t c‖ ≤ B) (bq : ∀ c t, ‖Q c t‖ ≤ B) :
    Tendsto (fun n => (1 + channel Y Q (x n) (cell μ (l n))).det) atTop
      (𝓝 (1 + Matrix.of (fun b c => ∫ t, Q b t * Y t c ∂μ)).det) := by
  have m : Tendsto (fun n => channel Y Q (x n) (cell μ (l n))) atTop
      (𝓝 (Matrix.of (fun b c => ∫ t, Q b t * Y t c ∂μ))) := by
    refine tendsto_pi_nhds.mpr fun b => tendsto_pi_nhds.mpr fun c => ?_
    exact conv_limit (μ := μ) (x := x) (f := fun _ => Q b) (g := fun v => Y v c)
      (q := Q b) hl (fun _ => bq b) (fun v => by₀ v c) p
      (fun v => ((cq b).tendsto v).comp (hx v)) (fun v => ((cy c).tendsto v).comp (hx v))
  have d : Continuous (fun A : Matrix C C ℂ => (1 + A).det) :=
    (continuous_const.add continuous_id).matrix_det
  exact (d.tendsto _).comp m

end Toda.SplitDet
