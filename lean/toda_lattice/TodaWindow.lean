import WideWindow

open Real Filter Topology Finset MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {J R : Type} [Fintype J] [Fintype R] {M : ℕ} {β : ℝ}

def NoCollapse (α : J → Field R) (w : Fin M → Field R) (β : ℝ) : Prop :=
  ∀ {I : Type} (s : Finset I) (x : I → Field R), 2 ≤ s.card →
    ((∀ i ∈ s, x i ∈ Set.range α) ∨
      ∃ j ∈ s, x j ∈ Set.range w ∧ ∀ i ∈ s, i ≠ j → x i ∈ Set.range α) →
    β^2/(4*π) * ((∑ i ∈ s, ‖x i‖^2) - ‖∑ i ∈ s, x i‖^2) < 2*((s.card:ℝ)-1)

omit [Fintype J] in
theorem toda_below (α : J → Field R) (w : Fin M → Field R) (z : ℝ) (n : J → ℝ)
    (hZ : 0 ≤ z) (hn : ∀ j, 0 ≤ n j) (hα : ∀ j, ‖α j‖^2 ≤ 2)
    (hb : 0 < β^2) (hu : β^2 < 4*π) (hc : NoCollapse α w β) :
    Below (toda α w β z n hZ hn) (β^2/(4*π)) := by
  refine ⟨by positivity,(div_lt_one (by positivity)).mpr hu,?_,?_⟩
  · intro j
    simp only [toda,norm_smul,Real.norm_eq_abs,mul_pow,sq_abs]
    rw [← mul_div_assoc]
    exact div_le_div_of_nonneg_right (by nlinarith [hα j]) (by positivity)
  intro I s q hs ha
  have hb' : β ≠ 0 := by rintro rfl; norm_num at hb
  let x := fun i => β⁻¹ • q i
  have h1 (i : I) (hi : q i ∈ Set.range (fun j => β • α j)) : x i ∈ Set.range α := by
    obtain ⟨j,hj⟩ := hi
    exact ⟨j,by rw [show x i = β⁻¹ • q i from rfl,← hj,inv_smul_smul₀ hb']⟩
  have he := hc s x hs (by
    rcases ha with ha|⟨j,hj,⟨k,hk⟩,he⟩
    · exact Or.inl (fun i hi => h1 i (ha i hi))
    right
    exact ⟨j,hj,⟨k,by change β • w k = q j at hk; unfold x; rw [← hk,inv_smul_smul₀ hb']⟩,
      fun i hi hne => h1 i (he i hi hne)⟩)
  have hq : q = fun i => β • x i := funext (fun i => (smul_inv_smul₀ hb' (q i)).symm)
  rw [deficit,hq,← smul_sum]
  simp only [norm_smul, Real.norm_eq_abs,mul_pow,sq_abs,← mul_sum]
  refine lt_of_eq_of_lt ?_ he
  ring

variable {P L : ℝ} [Fact (0 < P)] [DecidableEq R]

def wickRatio (m : Mesh P L) (g : GasData J R M) (v : Fin M → Point P) : ℂ :=
  ((m.fixedFactor g v : ℂ) *
    (∫ x, (∏ j, vertex (g.external j) (slice x (m.locate (v j)))) *
      weight (m.activities g) (atSites _ g.charge) x
      ∂free (covariance R (green m.T m.W)))) /
      partition (covariance R (green m.T m.W)) (m.activities g) (atSites _ g.charge)

/-- Finite-volume convergence for the actual Wick-ordered Gaussian integral,
under the strict multiset inequalities, including the one-insertion test. -/
theorem toda_window [Nonempty J] {a : ℕ → ℝ} {T W : ℕ → ℕ}
    (ha : ∀ k, 0 < a k) (ht : ∀ k, ((T k:ℝ)+1)*a k = P)
    (hw : ∀ k, ((W k:ℝ)+2)*a k = L) (hz : Tendsto a atTop (𝓝 0)) (hL : 0 < L)
    (α : J → Field R) (w : Fin M → Field R) (z : ℝ) (n : J → ℝ)
    (hZ : 0 < z) (hn : ∀ j, 0 < n j) (hα : ∀ j, ‖α j‖^2 ≤ 2)
    (hb : 0 < β^2) (hu : β^2 < 4*π) (hc : NoCollapse α w β)
    (v : Fin M → Point P) (hv : Function.Injective v) (hi : ∀ i, interiorPoint L (v i)) :
    let g := toda α w β z n hZ.le (fun j => (hn j).le)
    let G := continuumGreen (P := P) L
    let b := fun k => square (ha k) (ht k) (hw k)
    let Z := Xi L (continuum (vacuum g) Fin.elim0 G)
    let Y := Xi L (continuum g v G)
    (∀ l, 0 < term L (continuum g v G) l) ∧
    Summable (term L (continuum g v G)) ∧
    Tendsto (fun k => latticeXi (b k) g v) atTop (𝓝 Y) ∧
    1 ≤ Z ∧ 0 < Y ∧ Tendsto (fun k => wickRatio (b k) g v) atTop (𝓝 ((Y / Z : ℝ) : ℂ)) := by
  intro g G b Z Y
  have hs := toda_below α w z n hZ.le (fun j => (hn j).le) hα hb hu hc
  obtain ⟨he,_,hsum,htend,hz',_,hr⟩ := finite_volume_window hs ha ht hw hz hL hv hi
  have hp (l) := term_pos hL g (fun j => mul_pos hZ (hn j)) v G l (he l)
  refine ⟨hp,hsum,htend,hz',(hp 0).trans_le (hsum.le_tsum 0 (fun j _ => (hp j).le)),?_⟩
  exact (Complex.continuous_ofReal.continuousAt.tendsto.comp hr).congr'
    (Eventually.of_forall (fun k => ((b k).vertex_ratio g v).symm))

end Toda.Cluster
