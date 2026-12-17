import FiniteGap

open Real Finset Toda.NN
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {J R : Type} [Fintype J] [Fintype R] {M : ℕ} {κ t E : ℝ} {g : GasData J R M}

theorem select_count (M : ℕ) (hk : 0 ≤ κ) (ht : 2*κ < t) (hu : t < 2) (_he : 0 ≤ E) :
    ∃ m : ℕ, 1 ≤ m ∧ 2*κ ≤ t * ((m:ℝ)/(m+1)) ∧ t + M*(E/m) < 2 := by
  obtain ⟨m,hm⟩ := exists_nat_gt (max (2*κ/(t-2*κ)) (M*E/(2-t)))
  obtain ⟨hm1,hm2⟩ := max_lt_iff.mp hm
  have h1 := (div_lt_iff₀ (sub_pos.mpr ht)).mp hm1
  have h2 := (div_lt_iff₀ (sub_pos.mpr hu)).mp hm2
  have h3 : 0 < (m:ℝ) := lt_of_le_of_lt (div_nonneg (by positivity) (sub_pos.mpr ht).le) hm1
  refine ⟨m,by exact_mod_cast h3,?_,?_⟩
  · rw [← mul_div_assoc,le_div_iff₀ (by positivity)]
    linarith
  rw [← mul_div_assoc, ← lt_sub_iff_add_lt',div_lt_iff₀ h3]
  exact h2.trans_eq (mul_comm _ _)

theorem parameters (h : Below g κ) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ p : ℝ, 1 ≤ p → p ≤ 1+δ → Nonempty (Parameters g (p*κ) p) := by
  obtain ⟨Q,hQ,hq,hf⟩ := common_bound g
  obtain ⟨t,ht,hu,hgap⟩ := finite_gap h
  let E := Q^2/(4*π)
  have hE : 0 ≤ E := by unfold E; positivity
  obtain ⟨m,hm,hb,he⟩ := select_count M h.nonneg ht hu hE
  let e := E/m
  have hk := h.nonneg
  have ht' : 0 < t := by linarith
  have he' : 0 ≤ e := by unfold e; positivity
  let a := t + M*e
  have ha : 0 < a := by unfold a; positivity
  have hlo : 1 < 2/a := (one_lt_div ha).mpr he
  refine ⟨(2/a-1)/2,by linarith,?_⟩
  intro p hp hp'
  have hp0 : 0 ≤ p := by linarith
  have hl : p*a < 2 := (lt_div_iff₀ ha).mp (by linarith)
  have hbulk (j : J) : dimension p (g.charge j) ≤ 2*(p*κ) := by
    rw [dimension,mul_div_assoc]
    linarith [mul_le_mul_of_nonneg_left (h.bulk j) hp0]
  refine ⟨⟨m,Q,p*t,p*e,hm,hp0,by positivity,by positivity,by positivity,?_,?_,hbulk⟩⟩
  · unfold a at hl
    linarith
  intro n j
  refine ⟨?_,?_,?_,?_⟩
  · rintro (i|i)
    · exact hq (j i)
    exact hf i
  · intro i
    exact (hbulk (j i)).trans (by linarith [mul_le_mul_of_nonneg_left hb hp0])
  · intro i
    have hh := mul_le_mul_of_nonneg_left
      (div_le_div_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg _) (hf i) 2)
        (by positivity : 0 ≤ 4*π)) hp0
    change dimension p (g.external i) ≤ p*(E/(m:ℝ))*m
    rw [dimension,mul_div_assoc,mul_assoc,div_mul_cancel₀ _ (by positivity)]
    exact hh
  intro S _ hS U hU hn
  have hh := hgap U (g.charges j) hn (allowed_labels g j U
    ((card_le_card (toRight_monotone hU)).trans hS))
  have hx := mul_le_mul_of_nonneg_left hh hp0
  unfold deficit at hx
  refine le_trans (le_of_eq ?_) (hx.trans_eq (mul_assoc p t _).symm)
  ring

end Toda.Cluster

open Real Filter Topology Finset MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {J R : Type} [Fintype J] [Fintype R] {M : ℕ} {κ P L : ℝ} [Fact (0 < P)]
    {g : GasData J R M} {v : Fin M → Point P}

theorem two_moments (h : Below g κ) (hL : 0 < L) (hv : Function.Injective v)
    (b : ℕ → Mesh P L) (hcov : ∀ k i, v i ∈ (b k).cell ((b k).locate (v i))) :
    ClusterEstimates b g v κ := by
  obtain ⟨δ,hd,hp⟩ := parameters h
  obtain ⟨p1⟩ := hp 1 le_rfl (by linarith)
  obtain ⟨p2⟩ := hp (δ+1) (by linarith) (by linarith)
  obtain ⟨A,C,_,hc,h1⟩ := cluster_bound p1 hL hv
  obtain ⟨A',C',_,_,h2⟩ := cluster_bound p2 hL hv
  exact ⟨A,C,A',C',δ,hc,hd,fun k => h1 (b k) (hcov k),fun k => h2 (b k) (hcov k)⟩

theorem continuum_window (h : Below g κ) (hL : 0 < L) (hv : Function.Injective v)
    (hi : ∀ i, interiorPoint L (v i)) (b : ℕ → Mesh P L) (G : Point P → Point P → ℝ)
    (hc : Covers b) (ho : OffDiagonal b G) :
    let Z := Xi L (continuum (vacuum g) Fin.elim0 G)
    let Y := Xi L (continuum g v G)
    (∀ n, Integrable (continuum g v G n) (area P L n)) ∧
    (∀ n, Tendsto (fun k => (b k).latticeTerm g v n) atTop
      (𝓝 (term L (continuum g v G) n))) ∧
    Summable (term L (continuum g v G)) ∧
    Tendsto (fun k => latticeXi (b k) g v) atTop (𝓝 Y) ∧
    1 ≤ Z ∧ 0 ≤ Y ∧ Tendsto
      (fun k => latticeXi (b k) g v / latticeXi (b k) (vacuum g) Fin.elim0)
        atTop (𝓝 (Y / Z)) := by
  intro Z Y
  have hh : ∀ᶠ k in atTop, ∀ i, v i ∈ (b k).cell ((b k).locate (v i)) :=
    eventually_all.mpr (fun i => hc _ (hi i))
  obtain ⟨k,hk⟩ := eventually_atTop.1 hh
  let m := fun n => b (n+k)
  have hc' : Covers m := fun x hx => (tendsto_add_atTop_nat k).eventually (hc x hx)
  have ho' : OffDiagonal m G := fun x y hx hy hn =>
    (tendsto_add_atTop_iff_nat k).mpr (ho x y hx hy hn)
  have hm := two_moments h hL hv m (fun n => hk (n+k) (by omega))
  have h0 := two_moments (v := (Fin.elim0 : Fin 0 → Point P)) (below_vacuum h) hL
    (fun i => Fin.elim0 i) m (fun _ i => Fin.elim0 i)
  obtain ⟨hz,hr⟩ := window_ratio m g v G hL hv hi hc' ho' h.nonneg h.small hm h0
  obtain ⟨_,_,_,_,_,hb,hs,h1,h2⟩ := hm
  have ht := window m g v G hL hv hi hc' ho' h.nonneg h.small hb hs h1 h2
  exact ⟨ht.1, fun n => (tendsto_add_atTop_iff_nat k).mp (ht.2.1 n),ht.2.2.2.1,
    (tendsto_add_atTop_iff_nat k).mp ht.2.2.2.2,hz,
    tsum_nonneg (continuum_term_nonneg g v G),(tendsto_add_atTop_iff_nat k).mp hr⟩

/-- Finite cylinder, strict collapse window. All estimates and moments are
proved from the charge conditions. The kernel is the Fourier Green function. -/
theorem finite_volume_window (h : Below g κ)
    {a : ℕ → ℝ} {T W : ℕ → ℕ} (ha : ∀ k, 0 < a k)
    (ht : ∀ k, ((T k:ℝ)+1)*a k = P) (hw : ∀ k, ((W k:ℝ)+2)*a k = L)
    (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (hv : Function.Injective v) (hi : ∀ i, interiorPoint L (v i)) :
    let G := continuumGreen (P := P) L
    let b := fun k => square (ha k) (ht k) (hw k)
    let Z := Xi L (continuum (vacuum g) Fin.elim0 G)
    let Y := Xi L (continuum g v G)
    (∀ n, Integrable (continuum g v G n) (area P L n)) ∧
    (∀ n, Tendsto (fun k => (b k).latticeTerm g v n) atTop
      (𝓝 (term L (continuum g v G) n))) ∧
    Summable (term L (continuum g v G)) ∧
    Tendsto (fun k => latticeXi (b k) g v) atTop (𝓝 Y) ∧
    1 ≤ Z ∧ 0 ≤ Y ∧ Tendsto
      (fun k => latticeXi (b k) g v / latticeXi (b k) (vacuum g) Fin.elim0)
        atTop (𝓝 (Y / Z)) :=
  continuum_window h hL hv hi _ _ (covers ha ht hw hz)
    (square_off_diagonal ha ht hw hz (green_limit ha ht hw hz))

end Toda.Cluster
