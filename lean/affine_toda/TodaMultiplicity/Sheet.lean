module

public import TodaMultiplicity.Physical

@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology Complex MeasureTheory Set InnerProductSpace
open scoped _root_.Classical

open Toda.Sector (R)
open Toda.Generation (Realizes)
open Toda.Fred
variable {E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F] [CompleteSpace F]
  {A B : E →ₗ.[ℂ] E} {L : E →L[ℂ] F} {J : F →L[ℂ] E} {G : E → E → Prop} {w z : ℂ}

open Toda.Sector (Numerical Floor)
open Toda.Channel

/-- A self-adjoint vacuum with lower bound m² is regular throughout the
slit plane for that mass. We use the numerical range, so equality at a
threshold is neither assumed nor needed. -/
theorem vacuum {P : E →ₗ.[ℂ] E} {m : ℝ}
    (p : IsSelfAdjoint P) (lb : Floor P (m^2))
    (s : (m : ℂ)^2 - z ∈ slitPlane) : z ∈ P.resolventSet := by
  have n : Numerical (-P) (m^2) 0 := by
    intro x hx
    change inner ℂ (x:E) (-(-P x)) ∈ Sector.halfStrip (m^2) 0
    rw [neg_neg]
    have t := lb x
    rw [hx,one_pow,mul_one] at t
    exact ⟨t,abs_nonpos_iff.mpr (p.isFormalAdjoint.im_inner_self_apply x)⟩
  rw [← ofReal_pow,mem_slitPlane_iff,sub_re,sub_im,ofReal_im,ofReal_re] at s
  obtain ⟨d,hd,g⟩ : ∃ d : ℝ, 0 < d ∧ Sector.Lower (-P) z d := by
    rcases s with t|t
    · exact ⟨_,t,Sector.numerical_strip n z _ (.inl le_rfl)⟩
    · have i : z.im ≠ 0 := by simpa using t
      exact ⟨_,sub_pos.mpr (abs_pos.mpr i),Sector.numerical_strip n z _ (.inr le_rfl)⟩
  have b (x : P.domain) : d * ‖(x:E)‖ ≤ ‖z • (x:E) - P x‖ := by
    have v : d * ‖(x:E)‖ ≤ ‖(-z) • (x:E) - -P x‖ := g x
    rw [← norm_neg (z • (x:E) - P x),neg_sub]
    rw [neg_smul,neg_sub_neg] at v
    exact v
  exact LinearPMap.mem_resolventSet_of_surjective_of_norm_le
    (p.smul_sub_surjective_of_norm_le hd b) hd b

variable [SecondCountableTopology E] [SecondCountableTopology F]
  {P : E →ₗ.[ℂ] E} {ι : Type} [Fintype ι] {m : ι → ℝ}

/-- Physical-sheet count for the explicit operator P + JL with rational
channels. A single mass whose square is a lower bound for P suffices. -/
theorem physical_count (p : IsSelfAdjoint P) (i₀ : ι) (lb : Floor P ((m i₀)^2))
    (h : Ideals (-P) L J w) (C : ι → Channels)
    (fac : Factorizes m (transmission ∘ C) (delta (-P) L J)) (s : physical m z) :
    (∀ᶠ x in 𝓝[≠] z, x ∈ (perturbed P L J).resolventSet) ∧
    FiniteDimensional ℂ (roots (perturbed P L J) z) ∧
    (algebraic (perturbed P L J) z : WithTop ℤ) =
      ∑ i, meromorphicOrderAt (transmission (C i)) (momentum (m i) z) := by
  have b := LinearPMap.mem_resolventSet_neg_iff.mpr (vacuum p lb (s i₀))
  have a := isolated (free_graph P) (perturbed_graph P L J) h C fac s b
  exact ⟨a.mono fun _ u => LinearPMap.mem_resolventSet_neg_iff.mp u,
    channel_count (free_graph P) (perturbed_graph P L J) h b C fac s⟩

end Toda.Mult
