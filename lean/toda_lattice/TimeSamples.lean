import WeakVacuum
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer

variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {A : ℕ → H →L[ℂ] H} {q : ℕ → ℕ}

theorem Collective.orbit (h : Collective A) (x : H) :
    ∃ K : Set H, IsCompact K ∧ ∀ i, A i x ∈ K := by
  by_cases hx : x = 0
  · exact ⟨{0},isCompact_singleton,by simp [hx]⟩
  obtain ⟨K,hK,hb⟩ := h
  let u := (‖x‖:ℂ)⁻¹ • x
  have hu : ‖u‖ = 1 := by simp [u,norm_smul,hx]
  refine ⟨(fun y => (‖x‖:ℂ) • y) '' K,hK.image (by fun_prop),fun i =>
    ⟨A i u,hb i _ hu,?_⟩⟩
  dsimp only
  rw [← map_smul,show (‖x‖:ℂ) • u = x from smul_inv_smul₀
    (Complex.ofReal_ne_zero.mpr (norm_ne_zero_iff.mpr hx)) x]

def sample (q : ℕ → ℕ) (t : ℝ) (i : ℕ) := ticks q t i + 1

theorem sample_time (hq : Tendsto q atTop atTop) {t : ℝ} (ht : 0 < t) :
    Tendsto (fun i => (sample q t i:ℝ) * dt (q i)) atTop (𝓝 t) := by
  have h := ((mesh_approx t ht.le).comp hq).add
    ((show Tendsto dt atTop (𝓝 0) from tendsto_one_div_add_atTop_nhds_zero_nat).comp hq)
  simpa only [sample,ticks,Nat.cast_succ,add_mul,one_mul,Function.comp_def,add_zero] using! h

abbrev PositiveRat := {t : ℚ // 0 < t}

theorem below (t : ℝ) (ht : 0 < t) :
    ∃ p : ℕ → PositiveRat, (∀ i, ((p i).val : ℝ) < t) ∧
      Tendsto (fun i => ((p i).val:ℝ)) atTop (𝓝 t) := by
  have h (i : ℕ) : ∃ p : PositiveRat, t-dt i < (p.val:ℝ) ∧ (p.val:ℝ) < t := by
    obtain ⟨u,h1,h2⟩ := exists_rat_btwn (show max 0 (t-dt i) < t from
      max_lt ht (sub_lt_self _ (dt_pos i)))
    obtain ⟨h3,h4⟩ := max_lt_iff.mp h1
    exact ⟨⟨u,by exact_mod_cast h3⟩,h4,h2⟩
  choose p hp hu using h
  have hl : Tendsto dt atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  refine ⟨p,hu,tendsto_of_tendsto_of_tendsto_of_le_of_le ?_ tendsto_const_nhds
    (fun i => (hp i).le) (fun i => (hu i).le)⟩
  simpa using hl.const_sub t

theorem sample_subsequence {D : Type} [Countable D] (v : D → H)
    (hc : ∀ t : ℝ, 0 < t → Collective (fun i => A i ^ sample q t i)) :
    ∃ g : ℕ → ℕ, StrictMono g ∧ ∀ (t : PositiveRat) (d : D), ∃ z : H,
      Tendsto (fun i => (A (g i) ^ sample q t.val (g i)) (v d)) atTop (𝓝 z) := by
  let x := fun (i : ℕ) (j : PositiveRat × D) => (A i ^ sample q j.1.val i) (v j.2)
  have h (j : PositiveRat × D) : ∃ K : Set H, IsCompact K ∧ ∀ i, x i j ∈ K :=
    (hc _ (by exact_mod_cast j.1.property : 0 < (j.1.val:ℝ))).orbit _
  choose K hK he using h
  obtain ⟨y,_,g,hg,hy⟩ := (isCompact_univ_pi hK).tendsto_subseq (x := x)
    (fun i j _ => he j i)
  exact ⟨g,hg,fun t d => ⟨y (t,d),tendsto_pi_nhds.mp hy (t,d)⟩⟩

end Toda.Transfer
