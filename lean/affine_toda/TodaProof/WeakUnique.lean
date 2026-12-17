module

public import TodaProof.WeakRoots

/-! The weak Schrödinger graph determines its output uniquely, independently
of the representatives chosen for all three Sobolev components. -/
@[expose] public section
noncomputable section
namespace Toda.WeakDomain
open MeasureTheory Toda.Domain

theorem derivative_unique {f g u v : ℝ → ℂ}
    (lg : LocallyIntegrable g volume) (lv : LocallyIntegrable v volume)
    (ef : f =ᵐ[volume] u) (a : Weak f g) (b : Weak u v) : g =ᵐ[volume] v := by
  apply ae_eq_of_integral_contDiff_smul_eq lg lv
  intro φ dφ sφ
  let ψ := fun x => (φ x : ℂ)
  have hs : HasCompactSupport ψ :=
    sφ.comp_left (g := Complex.ofReal) Complex.ofReal_zero
  have hd : ContDiff ℝ 1 ψ := Complex.ofRealCLM.contDiff.comp (dφ.of_le (by simp))
  have e : -(∫ x, g x * ψ x) = -(∫ x, v x * ψ x) := by
    rw [← a ψ hs hd, ← b ψ hs hd]
    apply integral_congr_ae
    filter_upwards [ef] with x hx
    rw [hx]
  simpa only [ψ, Complex.real_smul, mul_comm] using neg_injective e

theorem graph_unique {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ}
    {u r s : State ι} (a : Graph V z u r) (b : Graph V z u s) : r = s := by
  obtain ⟨f,g,h,d,hf,e⟩ := a
  obtain ⟨F,G,H,D,hF,E⟩ := b
  have eq (i : ι) : f i =ᵐ[volume] F i := (hf i).symm.trans (hF i)
  funext i
  have eg := derivative_unique ((d i).first.locallyIntegrable (by norm_num))
    ((D i).first.locallyIntegrable (by norm_num)) (eq i) (d i).weak_first (D i).weak_first
  have eh := derivative_unique ((d i).second.locallyIntegrable (by norm_num))
    ((D i).second.locallyIntegrable (by norm_num)) eg (d i).weak_second (D i).weak_second
  apply Lp.ext
  filter_upwards [e i, E i, eh, ae_all_iff.mpr eq] with x h₁ h₂ hv hx
  rw [h₁, h₂] at hv
  simp only [applyV, hx] at hv
  exact sub_right_injective hv

end Toda.WeakDomain
