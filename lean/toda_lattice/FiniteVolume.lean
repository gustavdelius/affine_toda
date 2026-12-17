import GreenLimit

open Real Filter Topology Finset MeasureTheory Toda.Cylinder Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.NN.Grid

variable {J R : Type} [Fintype J] [Fintype R] {M : ℕ}

/-- A common strict exponent, also when there are no insertions. -/
theorem small_exponent (g : GasData J R M)
    (hq : ∀ j, ‖g.charge j‖ ^ 2 < 4*π) (he : ∀ i, ‖g.external i‖ ^ 2 < 4*π) :
    ∃ γ : ℝ, 0 ≤ γ ∧ γ < 1 ∧ Small g γ := by
  classical
  let f : J ⊕ Fin M → ℝ := fun j => ‖Sum.elim g.charge g.external j‖^2 / (4*π)
  let s := insert (0:ℝ) (univ.image f)
  have hs : s.Nonempty := insert_nonempty _ _
  have h (j) : f j ≤ s.max' hs := le_max' _ _ (mem_insert_of_mem (mem_image_of_mem _ (mem_univ j)))
  refine ⟨s.max' hs, le_max' _ _ (mem_insert_self _ _), ?_,
    fun j => h (.inl j), fun i => h (.inr i)⟩
  have hh (u) (hu : u ∈ s) : u < 1 := by
    rcases mem_insert.mp hu with rfl | hu
    · exact zero_lt_one
    obtain ⟨j,_,rfl⟩ := mem_image.mp hu
    apply (div_lt_one (by positivity : 0 < 4*π)).mpr
    cases j with
    | inl j => exact hq j
    | inr i => exact he i
  exact hh _ (max'_mem _ _)

def toda (α : J → Field R) (w : Fin M → Field R) (β z : ℝ) (n : J → ℝ)
    (hz : 0 ≤ z) (hn : ∀ j, 0 ≤ n j) : GasData J R M where
  activity j := z * n j
  nonneg j := mul_nonneg hz (hn j)
  charge j := β • α j
  external i := β • w i

/-- Pointwise Wick ordering at finite volume. The cylinder has fixed
period P and length L. The number of lattice intervals in the two
directions is T k + 1 and W k + 2 respectively. -/
theorem finite_volume {P L : ℝ} [Fact (0 < P)]
    {a : ℕ → ℝ} {T W : ℕ → ℕ}
    (ha : ∀ k, 0 < a k)
    (ht : ∀ k, ((T k:ℝ)+1)*a k = P) (hw : ∀ k, ((W k:ℝ)+2)*a k = L)
    (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (α : J → Field R) (w : Fin M → Field R)
    (β z : ℝ) (n : J → ℝ) (hZ : 0 ≤ z) (hn : ∀ j, 0 ≤ n j)
    (hα : ∀ j, ‖α j‖ ^ 2 ≤ 2) (hb : β^2 < 2*π)
    (he : ∀ i, β^2 * ‖w i‖ ^ 2 < 4*π)
    (v : Fin M → Point P) (hv : Function.Injective v) (hi : ∀ i, interiorPoint L (v i)) :
    let g := toda α w β z n hZ hn
    let G := continuumGreen (P := P) L
    let m := fun k => square (ha k) (ht k) (hw k)
    let Z := Xi L (continuum (vacuum g) Fin.elim0 G)
    let Y := Xi L (continuum g v G)
    (∀ l, Integrable (continuum g v G l) (area P L l)) ∧
    (∀ l, Tendsto (fun k => (m k).latticeTerm g v l) atTop
      (𝓝 (term L (continuum g v G) l))) ∧
    Summable (term L (continuum g v G)) ∧
    Tendsto (fun k => latticeXi (m k) g v) atTop (𝓝 Y) ∧
    1 ≤ Z ∧ 0 ≤ Y ∧ Tendsto
      (fun k => latticeXi (m k) g v / latticeXi (m k) (vacuum g) Fin.elim0)
        atTop (𝓝 (Y / Z)) := by
  intro g G m Z Y
  have hp : 0 < P := Fact.out
  have hq (j) : ‖g.charge j‖ ^ 2 < 4*π := by
    simp only [g,toda,norm_smul,Real.norm_eq_abs,mul_pow,sq_abs]
    linarith [mul_le_mul_of_nonneg_left (hα j) (sq_nonneg β)]
  have hw' (i) : ‖g.external i‖ ^ 2 < 4*π := by
    simpa only [g,toda,norm_smul,Real.norm_eq_abs,mul_pow,sq_abs] using he i
  obtain ⟨γ,hγ,hu,hsmall⟩ := small_exponent g hq hw'
  exact square_limit g v G ha ht hw hz hL (by linarith [min_le_left P L] :
    min P L / 4 ≤ 2*P+L) (by positivity : 0 ≤ L/P + 4 + 1/(2*π))
    hγ hu hsmall hv hi (fun k => log_bound (ha k) (ht k) (hw k)) (green_limit ha ht hw hz)

end Toda.NN.Grid
