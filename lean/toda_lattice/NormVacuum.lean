import SpectralLimit
import KreinGenerator
open Filter Topology Toda.Cylinder
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {U : ℝ → H →L[ℂ] H} {R J : Type} [Fintype R] [DecidableEq R] [Fintype J]

theorem NormLimit.hamiltonian_vacuum [Nontrivial H] (h : Evolution U) (a : NormLimit R J U) :
    ∃ (E₀ : ℝ) (v : H), ‖v‖ = 1 ∧
      Tendsto (fun i => (a.b 0 i).energy 1) atTop (𝓝 E₀) ∧
      (v,(E₀:ℂ) • v) ∈ (hamiltonian U).graph ∧
      ∀ (E : ℂ) (w : H), w ≠ 0 → (w,E • w) ∈ (hamiltonian U).graph → E₀ ≤ E.re := by
  have hz : dt 0 = 1 := by simp [dt]
  have hh := a.leading h 0
  rw [hz] at hh
  obtain ⟨r,hr,hl⟩ := hh
  have hc := a.compact 0
  rw [hz] at hc
  obtain ⟨v,hv,he⟩ := common_vacuum h hc hr (fun n => by
    obtain ⟨s,hs,_⟩ := a.leading h n
    exact ⟨s,hs⟩)
  refine ⟨-Real.log r,v,hv,by simpa using hl,(energy_iff _ _ _).mpr ?_,?_⟩
  · simpa using vacuum_derivative he
  · intro E w hw hw'
    rw [energy_iff,← neg_smul] at hw'
    exact energy_bound hr hw (energy_orbit h hw')

theorem NormLimit.reflects {S : H →L[ℂ] H} (h : Evolution U) (a : NormLimit R J U)
    (hs : ∀ x y, inner ℂ x (S y) = inner ℂ (S x) y) (hi : Function.Involutive S)
    (hp : ∀ n i, (a.b n i).compatible S) : Reflects U S := by
  have hb (n : ℕ) := krein_form S _ hi
    (Cutoff.limit_adjoint (a.b n) S hs hi (hp n) (a.limit n))
  have hm (n k : ℕ) (x y : H) : inner ℂ ((U (dt n)^k) x) (S y) =
      inner ℂ x (S ((U (dt n)^k) y)) := by
    induction k generalizing y with
    | zero => simp
    | succ k ih =>
      calc
        _ = inner ℂ (U (dt n) ((U (dt n)^k) x)) (S y) := by rw [pow_succ']; rfl
        _ = inner ℂ x (S ((U (dt n)^k) (U (dt n) y))) := (hb n _ _).trans (ih _)
        _ = _ := by rw [pow_succ]; rfl
  intro t ht x y
  let k := fun n : ℕ => ⌊t*((n:ℝ)+1)⌋₊
  let s := fun n => (k n:ℝ) * dt n
  have hl (v : H) := h.joint s (fun _ => v) t v
    (fun n => mul_nonneg (Nat.cast_nonneg _) (dt_pos n).le) (mesh_approx t ht) tendsto_const_nhds
  refine tendsto_nhds_unique_of_eventuallyEq ((hl x).inner tendsto_const_nhds)
    (tendsto_const_nhds.inner (S.continuous.continuousAt.tendsto.comp (hl y)))
    (Eventually.of_forall fun n => ?_)
  change inner ℂ (U (s n) x) (S y) = inner ℂ x (S (U (s n) y))
  unfold s
  rw [iterate_time h,hm]

end Toda.Transfer
