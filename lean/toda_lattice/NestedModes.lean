import PadModes
open Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {D E : Type} [Fintype D] [Fintype E]

def fill (e : D ↪ E) (u : Field D) : Field E := WithLp.toLp 2 (pad e u.ofLp)

theorem monomial_pad (e : D ↪ E) (u : Field D) (n : D → ℕ) :
    monomial (fill e u) (pad e n) = monomial u n := by
  rw [monomial,pad_prod e n (fun j k => (fill e u j)^k / Real.sqrt (Nat.factorial k))
    (by simp)]
  simp only [fill,pad_on,monomial]

theorem monomial_zero (e : D ↪ E) (u : Field D) (n : E → ℕ)
    (hn : n ∉ Set.range (pad e)) : monomial (fill e u) n = 0 := by
  classical
  have h : ∃ j, j ∉ Set.range e ∧ n j ≠ 0 := by
    by_contra! h
    apply hn
    refine ⟨n ∘ e,?_⟩
    funext j
    by_cases hj : j ∈ Set.range e
    · obtain ⟨i,rfl⟩ := hj
      rw [pad_on]; rfl
    · rw [pad_off _ _ hj,h j hj]
  obtain ⟨j,hj,hz⟩ := h
  apply prod_eq_zero (mem_univ j)
  change (pad e u.ofLp j)^n j / _ = _
  rw [pad_off e _ hj,zero_pow hz,zero_div]

variable {W V : ℕ} {R : Type} [Fintype R]

theorem vector_widen (h : W ≤ V) (u : Field (Index W R)) :
    vector (tag V R) (fill (widen h R) u) = vector (tag W R) u := by
  apply lp.ext
  funext i
  change coeff _ _ i = coeff _ _ i
  by_cases hi : i ∈ Set.range (tag W R)
  · obtain ⟨n,rfl⟩ := hi
    rw [coeff_on,← tag_widen h n,coeff_on,monomial_pad]
  rw [coeff_off _ _ hi]
  by_cases hj : i ∈ Set.range (tag V R)
  · obtain ⟨n,rfl⟩ := hj
    have hn : n ∉ Set.range (pad (widen h R)) := by
      rintro ⟨k,rfl⟩
      exact hi ⟨k,(tag_widen h k).symm⟩
    rw [coeff_on,monomial_zero _ _ n hn,Complex.ofReal_zero]
  · exact coeff_off _ _ hj

variable [DecidableEq R]

def model (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] : Model (tag W R) :=
  Classical.choice (model_exists _)

abbrev ambient (R : Type) := Space (Labels R)

def level (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :=
  LinearMap.range (model W R).embed.toLinearMap

theorem level_closed (W : ℕ) (R : Type) [Fintype R] [DecidableEq R] :
    IsClosed (level W R : Set (ambient R)) :=
  (model W R).embed.isometry.isClosedEmbedding.isClosed_range

theorem level_mono (h : W ≤ V) : level W R ≤ level V R := by
  let b := model W R
  let S := (level V R).comap b.embed.toLinearMap
  have hc : IsClosed (S : Set (States W R)) := (level_closed V R).preimage b.embed.continuous
  have ht : S.topologicalClosure = ⊤ := by
    rw [Submodule.topologicalClosure_eq_top_iff,Submodule.eq_bot_iff]
    intro x hx
    apply total b.hc
    intro u
    apply inner_eq_zero_symm.mp
    apply hx
    change b.embed (coherent b.c u) ∈ level V R
    rw [b.on_vector,← vector_widen h]
    exact ⟨_,(model V R).on_vector _⟩
  have hs := S.topologicalClosure_minimal le_rfl hc
  rw [ht,top_le_iff] at hs
  rintro _ ⟨x,rfl⟩
  exact (show x ∈ S by rw [hs]; trivial)

end Toda.Cylinder.Sine
