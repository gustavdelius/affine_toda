module

public import TodaChannel.Evaluate

@[expose] public section
noncomputable section
namespace Toda.Channel
open Filter Topology Complex MeasureTheory Set Toda.Sector

variable {a c t M : ℝ} {w z b : ℂ}

variable {ι : Type} [Fintype ι] {m : ι → ℝ} {X : ι → ℂ → ℂ} {d : ℂ → ℂ}

/-- The physical sheet for all mass levels. -/
def physical (m : ι → ℝ) (z : ℂ) := ∀ i, (m i : ℂ)^2-z ∈ slitPlane

/-- Factorization is required only where no individual level vanishes or has a pole. -/
def Factorizes (m : ι → ℝ) (X : ι → ℂ → ℂ) (d : ℂ → ℂ) :=
  ∀ z, physical m z → (∀ i, X i (momentum (m i) z) ≠ 0) →
    d z = ∏ i, X i (momentum (m i) z)

theorem large_frame (m : ι → ℝ) (D : ∀ i, Divisor (X i)) (α v : ℝ) :
    ∃ a c, a < α ∧ v < c ∧ 0 < c ∧ ∀ i, enclosesLevel a c (m i) (D i) := by
  have l : ∀ᶠ r : ℝ in atTop, ∀ i, enclosesLevel (-r) r (m i) (D i) := by
    refine eventually_all.mpr fun i => ?_
    have g : ∀ᶠ r : ℝ in atTop, ∀ b : (D i).roots, Encloses (-r) r (energy (m i) b) := by
      refine eventually_all.mpr fun b => ?_
      filter_upwards [eventually_gt_atTop (-(energy (m i) b).re),
        eventually_gt_atTop |(energy (m i) b).im|] with r hr hi
      exact ⟨by linarith,hi⟩
    filter_upwards [g,eventually_gt_atTop (-(m i)^2)] with r hr h
    exact ⟨by linarith,fun b hb => hr ⟨b,hb⟩⟩
  obtain ⟨r,q,p,u,w⟩ := (l.and ((eventually_gt_atTop (-α)).and
    ((eventually_gt_atTop v).and (eventually_gt_atTop 0)))).exists
  exact ⟨-r,r,by linarith,u,w,q⟩

variable {D : ∀ i, Divisor (X i)} (fac : Factorizes m X d)
  (h : ∀ i, enclosesLevel a c (m i) (D i)) (hc : 0 < c)
include fac h hc

theorem mass_split (hz : z ∈ frame a c) :
    logDeriv d z = ∑ i, levelPhase (m i) (D i) z := by
  let f := fun i => X i ∘ momentum (m i)
  have r (i : ι) := on_frame (D i) (h i) hc hz
  have s : ∀ᶠ w in 𝓝 z, physical m w := by
    refine eventually_all.mpr fun i => ?_
    exact (show Continuous (fun w : ℂ => (m i:ℂ)^2-w) by fun_prop).continuousAt.eventually
      (isOpen_slitPlane.eventually_mem (frame_slit (h i).1 hc hz))
  have n : ∀ᶠ w in 𝓝 z, ∀ i, f i w ≠ 0 := by
    refine eventually_all.mpr fun i => ?_
    exact (r i).1.continuousAt.eventually_ne (r i).2.1
  have eq : d =ᶠ[𝓝 z] ∏ i, f i := by
    filter_upwards [s,n] with w hw hn
    rw [fac w hw hn,Finset.prod_apply]
    rfl
  rw [(logDeriv_congr_nhds eq).eq_of_nhds,
    logDeriv_prod (f := f) (fun i _ => (r i).2.1) (fun i _ => (r i).1)]
  exact Finset.sum_congr rfl fun i _ => (r i).2.2

theorem mass_formula (ht : 0 < t) :
    phaseIntegral (logDeriv d) a c t = ∑ i, evaluated (m i) t (D i) := by
  have q (i : ι) := phase_level (h i) hc ht
  rw [phase_change hc ht (fun _ hz => mass_split fac h hc hz),
    (phase_sum hc ht Finset.univ (F := fun i => levelPhase (m i) (D i))
      (fun i _ => (q i).1)).2]
  exact Finset.sum_congr rfl fun i _ => (q i).2

end Toda.Channel
