import ClusterMoment

open Filter Topology MeasureTheory
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] {M : ℕ}
  {κ A B s A' B' : ℝ} (m : ℕ → Mesh P L) (g : GasData J R M)
  (v : Fin M → Point P) (G : Point P → Point P → ℝ)

/-- Only two exponents in the cluster bound are needed. The second one
does not have to give a summable bound in particle number. -/
theorem window (hL : 0 < L) (hv : Function.Injective v) (hi : ∀ i, interiorPoint L (v i))
    (hc : Covers m) (h2 : OffDiagonal m G)
    (hk : 0 ≤ κ) (hu : κ < 1) (hB : 0 ≤ B) (hs : 0 < s)
    (h1 : ClusterBound m g v κ A B 1) (hp : ClusterBound m g v κ A' B' (s+1)) :
    (∀ n, Integrable (continuum g v G n) (area P L n)) ∧
    (∀ n, Tendsto (fun k => (m k).latticeTerm g v n) atTop
      (𝓝 (term L (continuum g v G) n))) ∧
    (∀ k, Summable ((m k).latticeTerm g v)) ∧
    Summable (term L (continuum g v G)) ∧
    Tendsto (fun k => latticeXi (m k) g v) atTop (𝓝 (Xi L (continuum g v G))) := by
  have H (n : ℕ) := vitali (cluster_ui hs hp n) (step_limit m g v G hL hv hi hc h2 n)
  have ht (n : ℕ) : Tendsto (fun k => (m k).latticeTerm g v n) atTop
      (𝓝 (term L (continuum g v G) n)) := by
    apply (H n).2.congr'
    exact Eventually.of_forall fun k => (m k).integrate_step g v n
  refine ⟨fun n => (H n).1, ht, series_limit ((summable_envelope 0 hB hk hu).mul_left A) ht ?_⟩
  intro k n
  rw [Real.norm_eq_abs, abs_of_nonneg ((m k).lattice_nonneg g v n)]
  simpa only [Mesh.moment_one, one_mul] using h1 k n

def ClusterEstimates (κ : ℝ) : Prop :=
  ∃ A B A' B' s, 0 ≤ B ∧ 0 < s ∧ ClusterBound m g v κ A B 1 ∧
    ClusterBound m g v κ A' B' (s+1)

theorem window_ratio (hL : 0 < L) (hv : Function.Injective v)
    (hi : ∀ i, interiorPoint L (v i)) (hc : Covers m) (h2 : OffDiagonal m G)
    (hk : 0 ≤ κ) (hu : κ < 1)
    (h : ClusterEstimates m g v κ) (h0 : ClusterEstimates m (vacuum g) Fin.elim0 κ) :
    let Z := Xi L (continuum (vacuum g) Fin.elim0 G)
    let Y := Xi L (continuum g v G)
    1 ≤ Z ∧ Tendsto
      (fun k => latticeXi (m k) g v / latticeXi (m k) (vacuum g) Fin.elim0)
        atTop (𝓝 (Y / Z)) := by
  obtain ⟨_,_,_,_,_,hb,hs,h1,hp⟩ := h
  obtain ⟨_,_,_,_,_,hb',hs',h1',hp'⟩ := h0
  have hn := window m g v G hL hv hi hc h2 hk hu hb hs h1 hp
  have hd := window m (vacuum g) Fin.elim0 G hL (fun i => Fin.elim0 i)
    (fun i => Fin.elim0 i) hc h2 hk hu hb' hs' h1' hp'
  apply normalized_limit hn.2.2.2.2 hd.2.2.2.2
  intro k
  rw [← (m k).lattice_zero (vacuum g) (Fin.elim0 : Fin 0 → Point P)]
  exact (hd.2.2.1 k).le_tsum 0 (fun j _ => (m k).lattice_nonneg _ _ j)

end Toda.NN
