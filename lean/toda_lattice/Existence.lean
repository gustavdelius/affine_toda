import Threshold
open Real Filter Topology Finset MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {J R : Type} [Fintype R] {M : ℕ} {β : ℝ}

variable [Fintype J] {P L : ℝ} [Fact (0 < P)]

/-- Convergence with a strictly positive summable series of finite integrals. -/
structure SeriesLimit (b : ℕ → Mesh P L) (g : GasData J R M) (v : Fin M → Point P) : Prop where
  integrable : ∀ l, Integrable (continuum g v (continuumGreen L) l) (area P L l)
  positive : ∀ l, 0 < term L (continuum g v (continuumGreen L)) l
  coefficients : ∀ l, Tendsto (fun k => (b k).latticeTerm g v l) atTop
    (𝓝 (term L (continuum g v (continuumGreen L)) l))
  summable : Summable (term L (continuum g v (continuumGreen L)))
  limit : Tendsto (fun k => latticeXi (b k) g v) atTop (𝓝 (Xi L (continuum g v (continuumGreen L))))

theorem seriesLimit [Nonempty J] {g : GasData J R M} {κ : ℝ} {v : Fin M → Point P}
    (h : Below g κ) (hg : ∀ j, 0 < g.activity j)
    {a : ℕ → ℝ} {T W : ℕ → ℕ} (ha : ∀ k, 0 < a k)
    (ht : ∀ k, ((T k:ℝ)+1)*a k = P) (hw : ∀ k, ((W k:ℝ)+2)*a k = L)
    (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (hv : Function.Injective v) (hi : ∀ i, interiorPoint L (v i)) :
    SeriesLimit (fun k => square (ha k) (ht k) (hw k)) g v := by
  obtain ⟨he,hl,hs,htend,_⟩ := finite_volume_window h ha ht hw hz hL hv hi
  exact ⟨he,fun l => term_pos hL g hg v _ l (he l),hl,hs,htend⟩

/-- The two parts of the finite-volume existence theorem, and the limit of
the Wick-ordered Gaussian correlation, using the multiset threshold. -/
theorem finite_volume_existence [DecidableEq R] {a : ℕ → ℝ} {T W : ℕ → ℕ}
    (ha : ∀ k, 0 < a k) (ht : ∀ k, ((T k:ℝ)+1)*a k = P)
    (hw : ∀ k, ((W k:ℝ)+2)*a k = L) (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (α : J → Field R) (w : Fin M → Field R) (z : ℝ) (n : J → ℝ)
    (hZ : 0 < z) (hn : ∀ j, 0 < n j) (hα : ∀ j, ‖α j‖^2 ≤ 2)
    (edge : ∃ i j, ⟪α i, α j⟫ ≤ -1)
    (hb : 0 < β^2) (hu : β^2 < uv α) (he : admissible α w β)
    (v : Fin M → Point P) (hv : Function.Injective v) (hi : ∀ i, interiorPoint L (v i)) :
    let g := toda α w β z n hZ.le (fun j => (hn j).le)
    let G := continuumGreen (P := P) L
    let b := fun k => square (ha k) (ht k) (hw k)
    let Z := Xi L (continuum (vacuum g) Fin.elim0 G)
    let Y := Xi L (continuum g v G)
    SeriesLimit b (vacuum g) Fin.elim0 ∧ SeriesLimit b g v ∧ 1 ≤ Z ∧ 0 < Y ∧
      Tendsto (fun k => wickRatio (b k) g v) atTop (𝓝 ((Y / Z : ℝ) : ℂ)) := by
  intro g G b Z Y
  obtain ⟨i,j,hedge⟩ := edge
  have : Nonempty J := ⟨i⟩
  have hc : NoCollapse α w β := noCollapse_of_uv hu he
  have hu' := hu.trans_le (uv_upper hedge)
  have h := toda_below α w z n hZ.le (fun j => (hn j).le) hα hb hu' hc
  have hg : ∀ j, 0 < g.activity j := fun j => mul_pos hZ (hn j)
  obtain ⟨_,_,_,hr⟩ := toda_window ha ht hw hz hL α w z n hZ hn hα hb hu' hc v hv hi
  exact ⟨seriesLimit (below_vacuum h) hg ha ht hw hz hL (fun i => Fin.elim0 i)
    (fun i => Fin.elim0 i),seriesLimit h hg ha ht hw hz hL hv hi,hr⟩

end Toda.Cluster
