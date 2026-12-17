import GridEvolution
import DualGraph
open Filter Topology
open scoped Pointwise
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {B : ℕ → H →L[ℂ] H} {S T : H →L[ℂ] H}

/-- The time-one blocks send the unit sphere into a common compact set. -/
def Collective (B : ℕ → H →L[ℂ] H) :=
  ∃ K : Set H, IsCompact K ∧ ∀ i x, ‖x‖ = 1 → B i x ∈ K

theorem collective_norm (hc : Collective B)
    (ht : ∀ x, Tendsto (fun i => B i x) atTop (𝓝 (T x)))
    (hi : Function.Involutive S)
    (hb : ∀ i x y, inner ℂ (B i x) (S y) = inner ℂ x (S (B i y)))
    (hs : ∀ x y, inner ℂ (T x) (S y) = inner ℂ x (S (T y))) :
    Tendsto B atTop (𝓝 T) := by
  obtain ⟨K,hK,hbK⟩ := hc
  have hd (i : ℕ) (x : H) (hx : ‖x‖ = 1) : (B i - T) x ∈ K - K :=
    ⟨_,hbK i x hx,_,
      (hK.isClosed.mem_of_tendsto (ht x) (Eventually.of_forall fun j => hbK j x hx)),rfl⟩
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  by_contra hn
  obtain ⟨f,hf,he⟩ := exists_seq_forall_of_frequently (show ∃ᶠ i in atTop,
    ¬dist (B i) T < ε from (not_eventually.mp hn))
  have hbad (j : ℕ) : ∃ x : H, ‖x‖ = 1 ∧ ε/2 < ‖(B (f j) - T) x‖ := by
    by_contra! hm
    have hh := ContinuousLinearMap.opNorm_le_of_unit_norm (f := B (f j) - T) (half_pos hε).le hm
    exact he j (by rw [dist_eq_norm]; exact hh.trans_lt (half_lt_self hε))
  choose x hx hh using hbad
  have hk : IsCompact (K - K) := by
    rw [show K - K = (fun z : H × H => z.1 - z.2) '' (K ×ˢ K) by
      ext a
      constructor
      · rintro ⟨u,hu,v,hv,rfl⟩
        exact ⟨(u,v),⟨hu,hv⟩,rfl⟩
      · rintro ⟨⟨u,v⟩,⟨hu,hv⟩,rfl⟩
        exact ⟨u,hu,v,hv,rfl⟩]
    exact (hK.prod hK).image (continuous_fst.sub continuous_snd)
  obtain ⟨y,_,g,hg,hy⟩ := hk.tendsto_subseq (x := fun j => (B (f j) - T) (x j))
    (fun j => hd _ _ (hx j))
  have hpos : ε/2 ≤ ‖y‖ := ge_of_tendsto hy.norm (Eventually.of_forall fun j => (hh (g j)).le)
  have hl := (S.continuous.continuousAt.tendsto.comp ((ht (S y)).comp
    (hf.comp hg.tendsto_atTop))).sub (tendsto_const_nhds (x := S (T (S y))))
  rw [sub_self] at hl
  have hz : Tendsto (fun n => inner ℂ ((B (f (g n)) - T) (x (g n))) y) atTop (𝓝 0) := by
    apply squeeze_zero_norm _ (tendsto_zero_iff_norm_tendsto_zero.mp hl)
    intro n
    conv_lhs => rw [sub_apply,inner_sub_left,← hi y,hb,hs,← inner_sub_right]
    simpa only [Function.comp_apply,hx,one_mul] using
      (norm_inner_le_norm (𝕜 := ℂ) (x (g n)) (S (B (f (g n)) (S y)) - S (T (S y))))
  have hz' : inner ℂ y y = 0 := tendsto_nhds_unique (hy.inner tendsto_const_nhds) hz
  exact (norm_pos_iff.mp ((half_pos hε).trans_le hpos)) (inner_self_eq_zero.mp hz')

end Toda.Transfer
