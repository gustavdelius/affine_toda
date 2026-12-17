module

public import TodaSpectral.Exhaustion
public import TodaSpectral.Decay

/-! Analytic and algebraic parts of the chain construction, after supplying
a space of left-admissible vectors and right decay tests. -/
@[expose] public section
noncomputable section
namespace Toda.Jordan

open Filter Topology Submodule
variable {D E F ι : Type*} [NormedAddCommGroup D] [NormedSpace ℂ D]
  [NormedAddCommGroup E] [NormedSpace ℂ E] [AddCommGroup F] [Module ℂ F] [Fintype ι]

/-- An algebraic test L (e.g. the quotient by the right-decaying subspace)
annihilates decaying functions and separates the leading growing modes. -/
theorem classification (T : Module.End ℂ E) (J : D →L[ℂ] E) (L : E →ₗ[ℂ] F)
    (kill : ∀ x, L (J x) = 0) (z : ℂ) (p : ι → ℕ)
    (u G : ι → ℂ → E) (X : ι → ℂ → ℂ) (r : ι → ℂ → D)
    (q : ι → FormalMultilinearSeries ℂ ℂ E)
    (hu : ∀ i, HasFPowerSeriesAt (u i) (q i) z)
    (hg : ∀ i, AnalyticAt ℂ (G i) z) (hx : ∀ i, AnalyticAt ℂ (X i) z)
    (ho : ∀ i, analyticOrderAt (X i) z = p i) (hr : ∀ i, AnalyticAt ℂ (r i) z)
    (he : ∀ i, ∀ᶠ a in 𝓝 z, u i a = J (r i a) + X i a • G i a)
    (growing : LinearIndependent ℂ (fun i => L (G i z)))
    (heads : LinearIndependent ℂ (fun i => u i z))
    (hk : LinearMap.ker T ≤ span ℂ (Set.range (fun i => u i z)))
    (h : Chains T (fun i => (q i).coeff)) :
    let w := fun i => (q i).coeff
    root T (LinearMap.ker L) = (block w p : Set E) ∧
      LinearIndependent ℂ (vectors w p) ∧ Module.finrank ℂ (block w p) = ∑ i, p i := by
  intro w
  have tr i := transfer J (hu i) (hg i) (hx i) (ho i) (hr i) (he i)
  have good : block w p ≤ LinearMap.ker L := by
    apply span_le.mpr
    rintro _ ⟨⟨i,j⟩,rfl⟩
    obtain ⟨v,hv⟩ := (tr i).1 _ j.isLt
    change L ((q i).coeff j.val) = 0
    rw [hv, kill]
  have bad : Disjoint (edge w p) (LinearMap.ker L) := by
    rw [disjoint_def]
    intro x hxe hxl
    unfold edge at hxe
    obtain ⟨a,rfl⟩ := (mem_span_range_iff_exists_fun ℂ).mp hxe
    let c := fun i => (tr i).2.choose
    have hc (i : ι) : c i ≠ 0 := (tr i).2.choose_spec.1
    let v := fun i => (tr i).2.choose_spec.2.choose
    have hv (i : ι) : (q i).coeff (p i) = J (v i) + c i • G i z :=
      (tr i).2.choose_spec.2.choose_spec
    have e : ∑ i, (a i*c i) • L (G i z) = 0 := by
      rw [LinearMap.mem_ker, map_sum] at hxl
      refine Eq.trans (Finset.sum_congr rfl ?_) hxl
      intro i _
      simp only [w, hv, map_smul, map_add, kill, zero_add, mul_smul]
    exact Finset.sum_eq_zero fun i _ => by
      rw [(mul_eq_zero.mp (Fintype.linearIndependent_iff.mp growing _ e i)).resolve_right (hc i),
        zero_smul]
  have id0 : (fun i => u i z) = (fun i => w i 0) := funext fun i => ((hu i).coeff_zero 1).symm
  rw [id0] at hk heads
  exact ⟨exhaustion h _ hk good bad, truncated h heads p, dimension h heads p⟩

end Toda.Jordan
