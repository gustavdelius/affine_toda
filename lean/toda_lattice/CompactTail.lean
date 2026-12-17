import Collective
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {B : ℕ → H →L[ℂ] H} {T S : H →L[ℂ] H}

theorem collective_approx [CompleteSpace H] (hb : ∀ i, IsCompactOperator (B i))
    (ha : ∀ ε : ℝ, 0 < ε → ∃ K : Set H, IsCompact K ∧
      ∀ᶠ i in atTop, ∀ x, ‖x‖ = 1 → ∃ y ∈ K, dist (B i x) y < ε) :
    Collective B := by
  let D := {y : H | ∃ i x, ‖x‖ = 1 ∧ B i x = y}
  have ht : TotallyBounded D := by
    apply Metric.totallyBounded_iff.mpr
    intro ε hε
    obtain ⟨K,hK,he⟩ := ha (ε/2) (half_pos hε)
    obtain ⟨N,hN⟩ := eventually_atTop.1 he
    choose L hL hl using fun i => (hb i).image_closedBall_subset_compact (f := (B i).toLinearMap) 1
    have hk := hK.union (isCompact_iUnion (f := fun i : Fin N => L i.val) fun i => hL _)
    obtain ⟨s,hs,hu⟩ := Metric.totallyBounded_iff.mp hk.totallyBounded (ε/2) (half_pos hε)
    refine ⟨s,hs,?_⟩
    rintro _ ⟨i,x,hx,rfl⟩
    have hh : ∃ y ∈ K ∪ (⋃ j : Fin N, L j.val), dist (B i x) y < ε/2 := by
      rcases le_or_gt N i with hi|hi
      · obtain ⟨y,hy,hd⟩ := hN i hi x hx
        exact ⟨y,Or.inl hy,hd⟩
      · have hxi : B i x ∈ L i := hl i ⟨x,by simp [Metric.mem_closedBall,hx],rfl⟩
        exact ⟨_,Or.inr (Set.mem_iUnion.mpr ⟨⟨i,hi⟩,hxi⟩),by simpa using half_pos hε⟩
    obtain ⟨y,hy,hd⟩ := hh
    obtain ⟨z,hz,hyz⟩ := Set.mem_iUnion₂.mp (hu hy)
    exact Set.mem_iUnion₂.mpr ⟨z,hz,Metric.mem_ball.mpr ((dist_triangle _ y _).trans_lt
      ((add_lt_add hd (Metric.mem_ball.mp hyz)).trans_eq (add_halves _)))⟩
  exact ⟨closure D,isCompact_iff_totallyBounded_isComplete.mpr ⟨ht.closure,isClosed_closure.isComplete⟩,
    fun i x hx => subset_closure (show B i x ∈ D from ⟨i,x,hx,rfl⟩)⟩

theorem Collective.strong (hc : Collective B)
    (hw : ∀ x y, Tendsto (fun i => inner ℂ y (B i x)) atTop (𝓝 (inner ℂ y (T x))))
    (x : H) : Tendsto (fun i => B i x) atTop (𝓝 (T x)) := by
  obtain ⟨K,hK,hb⟩ := hc
  by_cases hx : x = 0
  · simp [hx]
  let u := (‖x‖:ℂ)⁻¹ • x
  have hu : ‖u‖ = 1 := by simp [u,norm_smul,hx]
  have he : (‖x‖:ℂ) • u = x := smul_inv_smul₀ (Complex.ofReal_ne_zero.mpr (norm_ne_zero_iff.mpr hx)) _
  have ht : Tendsto (fun i => B i u) atTop (𝓝 (T u)) := by
    refine tendsto_of_subseq_tendsto fun f hf => ?_
    obtain ⟨y,_,g,hg,hy⟩ := hK.tendsto_subseq (x := fun j => B (f j) u) (fun _ => hb _ u hu)
    have he' : y = T u := by
      apply ext_inner_left ℂ
      intro z
      exact tendsto_nhds_unique ((tendsto_const_nhds (x := z)).inner hy)
        ((hw u z).comp (hf.comp hg.tendsto_atTop))
    exact ⟨g,he' ▸ hy⟩
  simpa only [← map_smul,he] using ht.const_smul (‖x‖:ℂ)

theorem Collective.norm_limit (hc : Collective B) (hi : Function.Involutive S)
    (hs : ∀ i x y, inner ℂ (B i x) (S y) = inner ℂ x (S (B i y)))
    (hw : ∀ x y, Tendsto (fun i => inner ℂ y (B i x)) atTop (𝓝 (inner ℂ y (T x)))) :
    Tendsto B atTop (𝓝 T) := by
  have ht := hc.strong hw
  apply collective_norm hc ht hi hs
  intro x y
  exact tendsto_nhds_unique_of_eventuallyEq ((ht x).inner tendsto_const_nhds)
    (tendsto_const_nhds.inner (S.continuous.continuousAt.tendsto.comp (ht y)))
    (Eventually.of_forall fun i => hs i x y)

end Toda.Transfer
