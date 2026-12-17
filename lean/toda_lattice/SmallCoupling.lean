import Grid

open Filter Topology Toda.Cylinder
set_option autoImplicit false
noncomputable section
namespace Toda.NN.Grid
variable {P L : ℝ} [Fact (0 < P)]
variable {a : ℕ → ℝ} {T W : ℕ → ℕ}

/-- Estimate (G2) for converging interior sites. -/
def GreenLimit (T W : ℕ → ℕ) (a : ℕ → ℝ) (L : ℝ) (G : Point P → Point P → ℝ) : Prop :=
  ∀ x y, interiorPoint L x → interiorPoint L y → x ≠ y →
    ∀ u v : (k : ℕ) → Site (T k) (W k),
      Tendsto (fun k => center P (a k) (u k)) atTop (𝓝 x) →
      Tendsto (fun k => center P (a k) (v k)) atTop (𝓝 y) →
      Tendsto (fun k => green (T k) (W k) (u k) (v k)) atTop (𝓝 (G x y))

theorem lookup_limit (ha : ∀ k, 0 < a k)
    (ht : ∀ k, ((T k:ℝ)+1)*a k = P) (hw : ∀ k, ((W k:ℝ)+2)*a k = L)
    (hz : Tendsto a atTop (𝓝 0)) (x : Point P) (hx : interiorPoint L x) :
    Tendsto (fun k => center P (a k) (lookup P (a k) (T k) (W k) x)) atTop (𝓝 x) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  filter_upwards [covers ha ht hw hz x hx, hz.eventually (gt_mem_nhds hε)] with k hk h
  rw [dist_comm]
  exact lt_of_le_of_lt ((flat L).lower _ _) ((radius (ha k) _ x hk).trans_lt h)

theorem square_off_diagonal (ha : ∀ k, 0 < a k)
    (ht : ∀ k, ((T k:ℝ)+1)*a k = P) (hw : ∀ k, ((W k:ℝ)+2)*a k = L)
    (hz : Tendsto a atTop (𝓝 0)) {G : Point P → Point P → ℝ} (hG : GreenLimit T W a L G) :
    OffDiagonal (fun k => square (ha k) (ht k) (hw k)) G := by
  intro x y hx hy hxy
  exact hG x y hx hy hxy _ _ (lookup_limit ha ht hw hz x hx) (lookup_limit ha ht hw hz y hy)

/-- The finite-volume small-charge result for the actual square lattice.
The only analytic inputs are (G1) and (G2). -/
theorem square_limit {J R : Type} [Fintype J] [Fintype R] {M : ℕ} {γ D K : ℝ}
    (g : GasData J R M) (v : Fin M → Point P) (G : Point P → Point P → ℝ)
    (ha : ∀ k, 0 < a k)
    (ht : ∀ k, ((T k:ℝ)+1)*a k = P) (hw : ∀ k, ((W k:ℝ)+2)*a k = L)
    (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (hD : min P L / 4 ≤ D) (hK : 0 ≤ K)
    (hg : 0 ≤ γ) (hu : γ < 1) (hq : Small g γ)
    (hv : Function.Injective v) (hi : ∀ i, interiorPoint L (v i))
    (h1 : ∀ k, LogBound (T k) (W k) (a k) D K) (h2 : GreenLimit T W a L G) :
    let m := fun k => square (ha k) (ht k) (hw k)
    let Z := Xi L (continuum (vacuum g) Fin.elim0 G)
    let Y := Xi L (continuum g v G)
    (∀ n, MeasureTheory.Integrable (continuum g v G n) (area P L n)) ∧
    (∀ n, Tendsto (fun k => (m k).latticeTerm g v n) atTop
      (𝓝 (term L (continuum g v G) n))) ∧
    Summable (term L (continuum g v G)) ∧
    Tendsto (fun k => latticeXi (m k) g v) atTop (𝓝 Y) ∧
    1 ≤ Z ∧ 0 ≤ Y ∧ Tendsto
      (fun k => latticeXi (m k) g v / latticeXi (m k) (vacuum g) Fin.elim0)
        atTop (𝓝 (Y / Z)) := by
  intro m Z Y
  have hc := covers ha ht hw hz
  have ho := square_off_diagonal ha ht hw hz h2
  have h := below_two_pi m g v G hL hD hK hg hu hq hv hi hc h1 ho
  exact ⟨h.1, h.2.1, h.2.2.1, h.2.2.2, vertex_limit m g v G hL hD hK hg hu hq hv hi hc h1 ho⟩

end Toda.NN.Grid
