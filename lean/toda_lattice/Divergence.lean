import ShellCount
import ShellXi
import CollapseWord
open Real Finset Filter Topology Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster.Shell
variable {T W n k q N : ℕ} {P L a : ℝ}

variable [Fact (0 < P)] {R J : Type} [Fintype R] [Fintype J]

theorem unbounded_shells (m : ℕ → Mesh P L) (ha : Tendsto (fun i => (m i).a) atTop (𝓝 0))
    (hL : 0 < L) (g : GasData J R 0) (hg : ∀ i, 0 < g.activity i)
    (hn : 1 ≤ n) (j : Fin (n+1) → J) (hd : 2*(n:ℝ) ≤ deficit (g.charge ∘ j)/(4*π)) :
    Tendsto (fun i => latticeXi (m i) g Fin.elim0) atTop atTop := by
  have hP := Fact.out (p := 0 < P)
  let b := min (min (P/4) (L/10)) (1/2)
  have hb : 0 < b := by unfold b; positivity
  have h₁ : 4*b ≤ P := by linarith [show b ≤ P/4 from (min_le_left _ _).trans (min_le_left _ _)]
  have h₂ : 10*b ≤ L := by linarith [show b ≤ L/10 from (min_le_left _ _).trans (min_le_right _ _)]
  have h₃ : 2*b ≤ 1 := by linarith [show b ≤ 1/2 from min_le_right _ _]
  let C := prefactor g j P L b
  have hc : 0 < C := prefactor_pos g hg _ _ _ _
  refine tendsto_atTop.2 fun M => ?_
  obtain ⟨N,hN⟩ := exists_nat_gt (M/(b^2*C))
  have ht := ha.const_mul (((n:ℝ)+1)*(2*(2:ℝ)^N))
  rw [mul_zero] at ht
  filter_upwards [ht.eventually (gt_mem_nhds hb)] with i hi
  let d := m i
  obtain ⟨q,hq,hq',hT,hW,hfit⟩ := fit_mesh (n := n) (N := N) d.pos d.time d.space
    hb h₁ h₂ (le_of_lt hi)
  have he : M ≤ N*((q*d.a)^2*C) :=
    ((div_lt_iff₀ (by positivity)).mp hN).le.trans (mul_le_mul_of_nonneg_left
      (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hb.le hq _) hc.le) (by positivity))
  refine le_trans he (le_trans ?_ (term_le_xi d g (n+1)))
  exact count_shells d.pos hn hT hW hfit C (fun u => g.density (d.pairs Fin.elim0 u))
    (fun u => g.density_nn _) (fun l p => mesh_charge d g j hd hb (by linarith)
      hq (hq'.trans h₃) hT hW (by positivity) (hfit l) p)

/-- At equality each of arbitrarily many disjoint dyadic shells contributes
a common positive lower bound. The same estimate works above threshold. -/
theorem uv_divergence (m : ℕ → Mesh P L) (ha : Tendsto (fun i => (m i).a) atTop (𝓝 0))
    (hL : 0 < L) (α : J → Field R) (β z : ℝ) (w : J → ℝ)
    (hz : 0 < z) (hw : ∀ i, 0 < w i) (hn : ∀ i, ‖α i‖^2 ≤ 2)
    {u v : J} (he : ⟪α u, α v⟫ ≤ -1) (hβ : uv α ≤ β^2) :
    let g := toda α (Fin.elim0 : Fin 0 → Field R) β z w hz.le (fun i => (hw i).le)
    Tendsto (fun i => latticeXi (m i) g Fin.elim0) atTop atTop := by
  intro g
  obtain ⟨n,j,hp,hd⟩ := collapse_word hn he hβ
  exact unbounded_shells m ha hL g (fun i => mul_pos hz (hw i)) hp j hd

end Toda.Cluster.Shell
