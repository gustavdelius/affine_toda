import Continuum

open Filter Topology MeasureTheory Toda.Cylinder
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {P L D K γ : ℝ} [Fact (0 < P)] {M : ℕ} {J R : Type} [Fintype J] [Fintype R]

def vacuum (g : GasData J R M) : GasData J R 0 :=
  ⟨g.activity, g.nonneg, g.charge, Fin.elim0⟩

def latticeXi (m : Mesh P L) (g : GasData J R M) (v : Fin M → Point P) :=
  ∑' n, m.latticeTerm g v n

theorem continuum_term_nonneg (g : GasData J R M) (v : Fin M → Point P)
    (G : Point P → Point P → ℝ) (n : ℕ) :
    0 ≤ term L (continuum g v G) n :=
  integral_nonneg fun _ => g.density_nn _

theorem vertex_limit (m : ℕ → Mesh P L) (g : GasData J R M) (v : Fin M → Point P)
    (G : Point P → Point P → ℝ)
    (hL : 0 < L) (hD : min P L / 4 ≤ D) (hK : 0 ≤ K)
    (hg : 0 ≤ γ) (hu : γ < 1) (hq : Small g γ)
    (hv : Function.Injective v) (hi : ∀ i, interiorPoint L (v i))
    (hc : Covers m) (h1 : ∀ k, LogBound (m k).T (m k).W (m k).a D K)
    (h2 : OffDiagonal m G) :
    let Z := Xi L (continuum (vacuum g) Fin.elim0 G)
    let Y := Xi L (continuum g v G)
    1 ≤ Z ∧ 0 ≤ Y ∧ Tendsto
      (fun k => latticeXi (m k) g v / latticeXi (m k) (vacuum g) Fin.elim0)
        atTop (𝓝 (Y / Z)) := by
  intro Z Y
  have hn := below_two_pi m g v G hL hD hK hg hu hq hv hi hc h1 h2
  have hd := below_two_pi m (vacuum g) Fin.elim0 G hL hD hK hg hu
    ⟨hq.1, fun i => Fin.elim0 i⟩ (fun i => Fin.elim0 i) (fun i => Fin.elim0 i) hc h1 h2
  have hzero : term L (continuum (vacuum g) Fin.elim0 G) 0 = 1 := by
    apply tendsto_nhds_unique (hd.2.1 0)
    simp only [Mesh.lattice_zero]
    exact tendsto_const_nhds
  have hz : 1 ≤ Z := hzero.ge.trans (hd.2.2.1.le_tsum 0
    fun i _ => continuum_term_nonneg _ _ _ i)
  exact ⟨hz, tsum_nonneg (continuum_term_nonneg _ _ _),
    hn.2.2.2.div hd.2.2.2 (show Z ≠ 0 by linarith)⟩

end Toda.NN
