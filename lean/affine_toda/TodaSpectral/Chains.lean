module

public import TodaSpectral.Jordan
public import Mathlib.LinearAlgebra.FiniteDimensional.Basic

@[expose] public section
noncomputable section
namespace Toda.Jordan

open Submodule
variable {ι V : Type*} [AddCommGroup V] [Module ℂ V]
variable {T : Module.End ℂ V} {w : ι → ℕ → V}

/-- Local coefficients continue beyond the last globally admissible vector. -/
structure Chains (T : Module.End ℂ V) (w : ι → ℕ → V) : Prop where
  head : ∀ i, T (w i 0) = 0
  step : ∀ i j, T (w i (j+1)) = w i j

theorem at_height (h : Chains T w) (i : ι) (n : ℕ) : (T^n) (w i n) = w i 0 := by
  induction n with
  | zero => simp
  | succ n ih => rw [pow_succ, mul_apply_eq_comp, h.step, ih]

theorem above_height (h : Chains T w) (i : ι) {j n : ℕ} (hj : j < n) :
    (T^n) (w i j) = 0 := by
  obtain ⟨d,rfl⟩ := Nat.exists_eq_add_of_le (show j+1 ≤ n from hj)
  rw [Nat.add_comm, pow_add, mul_apply_eq_comp, pow_succ', mul_apply_eq_comp,
    at_height h, h.head, map_zero]

/-- Strip off the highest occupied level of a finite relation. -/
theorem independent (h : Chains T w)
    (heads : LinearIndependent ℂ (fun i => w i 0)) :
    LinearIndependent ℂ (fun a : ι × ℕ => w a.1 a.2) := by
  classical
  apply linearIndependent_iff'.mpr
  intro s g e a ha
  by_contra hn
  let r := s.filter fun b => g b ≠ 0
  obtain ⟨b,hb,hm⟩ := r.exists_max_image Prod.snd ⟨a, Finset.mem_filter.mpr ⟨ha, hn⟩⟩
  let u := r.filter fun x => x.2 = b.2
  have hu : b ∈ u := Finset.mem_filter.mpr ⟨hb,rfl⟩
  have eq := congrArg (T^b.2) e
  rw [map_sum, map_zero] at eq
  simp only [map_smul] at eq
  have cut : ∑ x ∈ u, g x • w x.1 0 = 0 := by
    refine Eq.trans ?_ eq
    refine Eq.trans ?_ (Finset.sum_subset (show u ⊆ s from
      (Finset.filter_subset _ _).trans (Finset.filter_subset _ _)) ?_)
    · apply Finset.sum_congr rfl
      intro x hx
      have ex := (Finset.mem_filter.mp hx).2
      rw [ex, at_height h]
    · intro x hx hxu
      by_cases nz : g x = 0
      · rw [nz,zero_smul]
      have xr : x ∈ r := Finset.mem_filter.mpr ⟨hx, nz⟩
      have lt : x.2 < b.2 := lt_of_le_of_ne (hm x xr)
        (fun he => hxu (Finset.mem_filter.mpr ⟨xr,he⟩))
      rw [above_height h _ lt, smul_zero]
  have inj : Function.Injective (fun x : u => x.val.1) := by
    intro x y he
    exact Subtype.ext (Prod.ext he
      ((Finset.mem_filter.mp x.property).2.trans (Finset.mem_filter.mp y.property).2.symm))
  have li := heads.comp _ inj
  rw [← Finset.sum_attach] at cut
  exact (Finset.mem_filter.mp hb).2
    (Fintype.linearIndependent_iff.mp li (fun x => g x.val) cut ⟨b,hu⟩)

def vectors (w : ι → ℕ → V) (p : ι → ℕ) (a : Σ i, Fin (p i)) := w a.1 a.2

def block (w : ι → ℕ → V) (p : ι → ℕ) :=
  span ℂ (Set.range (vectors w p))

theorem truncated (h : Chains T w)
    (heads : LinearIndependent ℂ (fun i => w i 0)) (p : ι → ℕ) :
    LinearIndependent ℂ (vectors w p) := by
  let f : (Σ i, Fin (p i)) → ι × ℕ := fun a => (a.1,a.2.val)
  have inj : Function.Injective f := by
    rintro ⟨i,j⟩ ⟨k,l⟩ e
    have v : i = k := congrArg Prod.fst e
    subst k
    have t : j = l := Fin.ext (congrArg Prod.snd e)
    rw [t]
  exact (independent h heads).comp f inj

theorem dimension [Fintype ι] (h : Chains T w)
    (heads : LinearIndependent ℂ (fun i => w i 0)) (p : ι → ℕ) :
    Module.finrank ℂ (block w p) = ∑ i, p i := by
  have li := truncated h heads p
  rw [block, finrank_span_eq_card li, Fintype.card_sigma]
  simp

end Toda.Jordan
