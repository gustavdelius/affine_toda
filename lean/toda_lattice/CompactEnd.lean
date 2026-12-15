import CompactTail
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {E : ℕ → Type} [∀ i, NormedAddCommGroup (E i)] [∀ i, InnerProductSpace ℂ (E i)]

def liftSteps (e : ∀ i, E i →L[ℂ] H) (p : ∀ i, H →L[ℂ] E i)
    (A : ∀ i, E i →L[ℂ] E i) (n : ℕ → ℕ) (i : ℕ) :=
  (e i).comp (((A i) ^ (n i)).comp (p i))

/-- Only the output of the free evolution is embedded here. -/
def FreeCompact (e : ∀ i, E i →L[ℂ] H) (F : ∀ i, E i →L[ℂ] E i) (a : ℕ → ℝ) :=
  ∀ s M : ℝ, 0 < s → 0 < M → ∃ K : Set H, IsCompact K ∧
    ∀ᶠ i in atTop, ∀ x : E i, ‖x‖ ≤ M → e i ((F i ^ ⌊s / a i⌋₊) x) ∈ K

theorem compact_end {e : ∀ i, E i →L[ℂ] H} {p : ∀ i, H →L[ℂ] E i}
    (he : ∀ i, ‖e i‖ ≤ 1) (hp : ∀ i, ‖p i‖ ≤ 1)
    {A F : ∀ i, E i →L[ℂ] E i} {a : ℕ → ℝ} (ha : ∀ i, 0 < a i)
    (hc : ∀ i, IsCompactOperator (A i)) (hf : FreeCompact e F a)
    {C : ℝ} (hC : 0 ≤ C) (hb : ∀ i k : ℕ, ‖A i ^ k‖ ≤ Real.exp (C * (k * a i)))
    (hd : ∀ ε : ℝ, 0 < ε → ∃ δ : ℝ, 0 < δ ∧ ∀ i k : ℕ, k * a i ≤ δ →
      ‖A i ^ k - F i ^ k‖ < ε)
    {n : ℕ → ℕ} (hn : ∀ i, 0 < n i) {t : ℝ} (ht : 0 < t)
    (hl : Tendsto (fun i => (n i:ℝ) * a i) atTop (𝓝 t)) :
    Collective (liftSteps e p A n) := by
  have hk (i) : IsCompactOperator (A i ^ n i) := by
    obtain ⟨j,hj⟩ := Nat.exists_eq_succ_of_ne_zero (hn i).ne'
    rw [hj,pow_succ']
    exact (hc i).comp_clm _
  apply collective_approx (fun i => ((hk i).comp_clm (p i)).clm_comp (e i))
  intro ε hε
  let M := Real.exp (C*(t+1))
  have hM : 0 < M := Real.exp_pos _
  obtain ⟨δ,hδ,hd'⟩ := hd (ε/M) (div_pos hε hM)
  let s := min δ (t/2)
  have hs : 0 < s := lt_min hδ (half_pos ht)
  obtain ⟨K,hK,hF⟩ := hf s M hs hM
  refine ⟨K,hK,?_⟩
  filter_upwards [hF,hl.eventually (lt_mem_nhds (half_lt_self ht)),
    hl.eventually (gt_mem_nhds (lt_add_one t))] with i hi hlo hhi
  intro x hx
  let j := ⌊s / a i⌋₊
  have hj : (j:ℝ) * a i ≤ s := (le_div_iff₀ (ha i)).mp (Nat.floor_le (div_nonneg hs.le (ha i).le))
  have hjn : j ≤ n i := by
    have h : (j:ℝ) * a i ≤ (n i:ℝ) * a i :=
      hj.trans ((min_le_right _ _).trans (le_of_lt hlo))
    exact_mod_cast le_of_mul_le_mul_right h (ha i)
  let y := (A i ^ (n i-j)) (p i x)
  have hy : ‖y‖ ≤ M := by
    have hpx : ‖p i x‖ ≤ 1 := ((p i).le_opNorm x).trans (by rw [hx,mul_one]; exact hp i)
    have hu : (↑(n i-j:ℕ):ℝ) * a i ≤ t+1 := le_trans
      (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr (Nat.sub_le _ _)) (ha i).le) (le_of_lt hhi)
    exact ((A i ^ (n i-j)).le_opNorm _).trans
      ((mul_le_of_le_one_right (norm_nonneg _) hpx).trans ((hb _ _).trans
        (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left hu hC))))
  refine ⟨_,hi y hy,?_⟩
  have hxe : liftSteps e p A n i x = e i ((A i ^ j) y) := by
    change e i ((A i ^ n i) (p i x)) = _
    unfold y
    rw [← mul_apply_eq_comp,← pow_add,Nat.add_sub_of_le hjn]
  rw [hxe,dist_eq_norm,← map_sub,← sub_apply]
  apply lt_of_le_of_lt ((e i).le_opNorm _)
  apply lt_of_le_of_lt (mul_le_of_le_one_left (norm_nonneg _) (he i))
  refine ((A i ^ j - F i ^ j).le_opNorm _).trans_lt ?_
  exact (mul_le_mul_of_nonneg_left hy (norm_nonneg _)).trans_lt
    ((lt_div_iff₀ hM).mp (hd' i j (hj.trans (min_le_left _ _))))

end Toda.Transfer
