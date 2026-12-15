import NuclearTrace
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {I E F : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
  [NormedAddCommGroup F] [InnerProductSpace ℂ F]

def pairs (a : I → E) (b : I → F) : Submodule ℂ (E × F) :=
  Submodule.span ℂ (Set.range fun i => (a i,b i))

theorem pairs_inner {a : I → E} {b : I → F}
    (h : ∀ i j, inner ℂ (a i) (a j) = inner ℂ (b i) (b j))
    {x y : E × F} (hx : x ∈ pairs a b) (hy : y ∈ pairs a b) :
    inner ℂ x.1 y.1 = inner ℂ x.2 y.2 := by
  unfold pairs at hx hy
  refine Submodule.span_induction₂ (p := fun x y _ _ => inner ℂ x.1 y.1 = inner ℂ x.2 y.2)
    ?_ ?_ ?_ ?_ ?_ ?_ ?_ hx hy
  · rintro _ _ ⟨i,rfl⟩ ⟨j,rfl⟩
    exact h i j
  · intros; simp
  · intros; simp
  · intro x y z _ _ _ hx hy
    simp only [Prod.fst_add,Prod.snd_add,inner_add_left,hx,hy]
  · intro x y z _ _ _ hx hy
    simp only [Prod.fst_add,Prod.snd_add,inner_add_right,hx,hy]
  · intro r x y _ _ hx
    simp only [Prod.smul_fst,Prod.smul_snd,inner_smul_left,hx]
  · intro r x y _ _ hx
    simp only [Prod.smul_fst,Prod.smul_snd,inner_smul_right,hx]

theorem pairs_norm {a : I → E} {b : I → F}
    (h : ∀ i j, inner ℂ (a i) (a j) = inner ℂ (b i) (b j))
    (x : (pairs a b).topologicalClosure) : ‖x.val.1‖ = ‖x.val.2‖ := by
  have hc : IsClosed {u : E × F | ‖u.1‖ = ‖u.2‖} := isClosed_eq
    continuous_fst.norm continuous_snd.norm
  refine closure_minimal (s := (pairs a b : Set (E × F))) ?_ hc x.property
  intro u hu
  change ‖u.1‖ = ‖u.2‖
  have he := pairs_inner h hu hu
  rw [← Real.sqrt_sq (norm_nonneg u.1),← Real.sqrt_sq (norm_nonneg u.2)]
  rw [InnerProductSpace.norm_sq_eq_re_inner (𝕜 := ℂ),he,
    InnerProductSpace.norm_sq_eq_re_inner (𝕜 := ℂ)]

/-- Equal Gram matrices give an isometry on the whole source as soon
as the source family is total. The target family need not be total. -/
theorem gram_isometry [CompleteSpace E] [CompleteSpace F] {a : I → E} {b : I → F}
    (ha : ∀ z, (∀ i, inner ℂ z (a i) = 0) → z = 0)
    (h : ∀ i j, inner ℂ (a i) (a j) = inner ℂ (b i) (b j)) :
    ∃ e : E →ₗᵢ[ℂ] F, ∀ i, e (a i) = b i := by
  let G := (pairs a b).topologicalClosure
  have hG : CompleteSpace G := (pairs a b).isClosed_topologicalClosure.completeSpace_coe
  let l : G →ₗᵢ[ℂ] E :=
    ⟨(LinearMap.fst ℂ E F).comp G.subtype,fun x => by
      change ‖x.val.1‖ = ‖x.val‖
      rw [Prod.norm_def,pairs_norm h x,max_self]⟩
  let r : G →ₗᵢ[ℂ] F :=
    ⟨(LinearMap.snd ℂ E F).comp G.subtype,fun x => by
      change ‖x.val.2‖ = ‖x.val‖
      rw [Prod.norm_def,pairs_norm h x,max_self]⟩
  let u : I → G := fun i => ⟨(a i,b i),(pairs a b).le_topologicalClosure
    (Submodule.subset_span ⟨i,rfl⟩)⟩
  have hc : IsClosed (LinearMap.range l.toLinearMap : Set E) :=
    l.isometry.isClosedEmbedding.isClosed_range
  have ht : (LinearMap.range l.toLinearMap).topologicalClosure = ⊤ := by
    rw [Submodule.topologicalClosure_eq_top_iff,Submodule.eq_bot_iff]
    intro z hz
    exact ha z (fun i => (inner_eq_zero_symm.mp (hz (a i) ⟨u i,rfl⟩)))
  have hl : Function.Surjective l := by
    have he := (LinearMap.range l.toLinearMap).topologicalClosure_minimal le_rfl hc
    rw [ht,top_le_iff] at he
    exact LinearMap.range_eq_top.mp he
  let e := LinearIsometryEquiv.ofSurjective l hl
  refine ⟨r.comp e.symm.toLinearIsometry,fun i => ?_⟩
  change r (e.symm (e (u i))) = _
  rw [e.symm_apply_apply]
  rfl

end Toda.Cylinder.Sine
