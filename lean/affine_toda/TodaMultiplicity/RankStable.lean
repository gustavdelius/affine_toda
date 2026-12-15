module

public import TodaMultiplicity.RankPower
public import TodaResolvent.RieszBlock

/-! The finite-dimensional contour compression detects every kernel
in the increasing sequence of generalized eigenspaces. -/
@[expose] public section
noncomputable section
namespace Toda.Mult
open Filter Topology
open Toda.Generation (Realizes)

variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
  {H : E → E → Prop} {A : E →ₗ.[ℂ] E} {z : ℂ} {R : ℂ → E →L[ℂ] E}

omit [CompleteSpace E] in
theorem part_kernel (q : Realizes H A) {r : ℝ}
    (a : ∀ x : Riesz.space R z r, H x.val ((Riesz.part R z r x).val + z • x.val))
    (x : Riesz.space R z r) (n : ℕ) :
    x.val ∈ kerPower (shift A z) n ↔ (Riesz.part R z r ^ n) x = 0 := by
  induction n generalizing x with
  | zero =>
    rw [kerPower,Submodule.mem_bot,pow_zero,one_apply_eq_self]
    exact ⟨fun e => Subtype.ext e,fun e => by rw [e]; rfl⟩
  | succ n ih =>
    obtain ⟨d,e⟩ := (shift_graph q _ _).mp (a x)
    rw [kerPower_succ,pow_succ]
    change _ ↔ (Riesz.part R z r ^ n) (Riesz.part R z r x) = 0
    rw [← ih,← e]
    exact ⟨fun p => p.choose_spec,fun k => ⟨d,k⟩⟩

theorem stabilization (q : Realizes H A)
    (h : Riesz.Resolves (fun u v => H u (v + z • u)) R z) (m : MeromorphicAt R z) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), ∀ n : ℕ,
      kerPower (shift A z) n = rootSpace A z ↔ Riesz.part R z r ^ n = 0 := by
  filter_upwards [Riesz.restricted h m,Riesz.spectral h m] with r ha hs
  have e (x : E) : x ∈ Riesz.space R z r ↔ x ∈ rootSpace A z := by
    change x ∈ Set.range (Riesz.projection R z r) ↔ _
    rw [hs.2.1,mem_rootSpace q]
    rfl
  intro n
  constructor
  · intro p
    exact LinearMap.ext fun x => (part_kernel q ha.2 x n).mp (p.symm ▸ (e _).mp x.property)
  · intro p
    refine le_antisymm (le_iSup (kerPower (shift A z)) n) ?_
    intro x hx
    apply (part_kernel q ha.2 ⟨x,(e x).mpr hx⟩ n).mpr
    rw [p]
    rfl

end Toda.Mult
