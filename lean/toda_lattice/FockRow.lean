import FockVectors
import CoherentRow

open Real MeasureTheory Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ} {R I : Type} [Fintype R] [DecidableEq R]

abbrev States (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] := Slice (rowLaw W R)

abbrev K (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :=
  transferStep W R (freeHalf _)

theorem coherent_ext {c : ℝ} (hc : 0 < c)
    {A B : States W R →L[ℂ] ℂ} (h : ∀ u, A (coherent c u) = B (coherent c u)) :
    A = B := by
  have ht : (A-B).ker.topologicalClosure = ⊤ := by
    rw [Submodule.topologicalClosure_eq_top_iff,Submodule.eq_bot_iff]
    intro x hx
    apply total hc
    intro u
    exact inner_eq_zero_symm.mp (hx (coherent c u) (by
      change A (coherent c u) - B (coherent c u) = 0
      rw [h,sub_self]))
  have hk := (A-B).ker.topologicalClosure_minimal le_rfl (A-B).isClosed_ker
  rw [ht,top_le_iff] at hk
  apply ContinuousLinearMap.ext
  intro x
  apply sub_eq_zero.mp
  exact (LinearMap.mem_ker).mp (show x ∈ (A-B).ker by rw [hk]; trivial)

structure Model (e : (Index W R → ℕ) ↪ I) where
  c : ℝ
  hc : 0 < c
  ρ : ℝ
  pos : 0 < ρ
  embed : States W R →ₗᵢ[ℂ] Space I
  on_vector : ∀ u, embed (coherent c u) = vector e u
  act : ∀ u, K W R (coherent c u) = (ρ:ℂ) • coherent c (times r u)

theorem model_exists (e : (Index W R → ℕ) ↪ I) : Nonempty (Model e) := by
  obtain ⟨c,hc,hg⟩ := gram W R
  obtain ⟨ρ,hρ,he⟩ := evolution W R
  obtain ⟨f,hf⟩ := gram_isometry (a := coherent c (W := W) (R := R)) (b := vector e)
    (fun _ => total hc) (fun u v => (hg u v).trans (vector_inner e u v).symm)
  exact ⟨⟨c,hc,ρ,hρ,f,hf,he c⟩⟩

namespace Model
variable {e : (Index W R → ℕ) ↪ I} (m : Model e)

def component (i : I) : States W R →L[ℂ] ℂ :=
  (lp.evalCLM ℂ (fun _ : I => ℂ) 2 i).comp m.embed.toContinuousLinearMap

theorem on_component (i : I) (u : Field (Index W R)) :
    m.component i (coherent m.c u) = coeff e u i := by
  change m.embed (coherent m.c u) i = _
  rw [m.on_vector]; rfl

theorem outside {i : I} (hi : i ∉ Set.range e) (x : States W R) : m.embed x i = 0 := by
  have h : m.component i = 0 := by
    apply coherent_ext m.hc
    intro u
    rw [on_component,coeff_off e u hi]; rfl
  exact DFunLike.congr_fun h x

theorem diagonal (x : States W R) (n : Index W R → ℕ) :
    m.embed (K W R x) (e n) = ((m.ρ * value r n:ℝ):ℂ) * m.embed x (e n) := by
  have h : (m.component (e n)).comp (K W R) =
      ((m.ρ * value r n:ℝ):ℂ) • m.component (e n) := by
    apply coherent_ext m.hc
    intro u
    rw [ContinuousLinearMap.comp_apply,m.act,map_smul,smul_apply,
      on_component,on_component,Complex.ofReal_mul,smul_eq_mul,smul_eq_mul,mul_assoc]
    exact congrArg ((m.ρ:ℂ) * ·) (vector_times e r u n)
  exact DFunLike.congr_fun h x

theorem parity (x : States W R) (n : Index W R → ℕ) :
    m.embed (flip W R x) (e n) = (value (fun _ => -1) n:ℂ) * m.embed x (e n) := by
  have h : (m.component (e n)).comp (flip W R) =
      (value (fun _ => -1) n:ℂ) • m.component (e n) := by
    apply coherent_ext m.hc
    intro u
    have ht : -u = times (fun _ => -1) u := by ext; simp [times]
    rw [ContinuousLinearMap.comp_apply,reflect,ht,smul_apply,
      on_component,on_component,smul_eq_mul]
    exact vector_times e _ _ _
  exact DFunLike.congr_fun h x

end Model
end Toda.Cylinder.Sine
