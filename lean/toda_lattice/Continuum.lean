import MeshBound

open Filter Topology Finset MeasureTheory Toda.Cylinder
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {P L D K γ : ℝ} [Fact (0 < P)] {M N : ℕ} {J R : Type} [Fintype J] [Fintype R]

def interiorPoint (L : ℝ) (x : Point P) := x.2 ∈ Set.Ioo 0 L

theorem ae_interior (P L : ℝ) [Fact (0 < P)] (N : ℕ) :
    ∀ᵐ x ∂area P L N, ∀ i, interiorPoint L (x i) := by
  have h : ∀ᵐ y ∂cylinder P L, interiorPoint L y :=
    Measure.quasiMeasurePreserving_snd.ae (ae_restrict_mem measurableSet_Ioo)
  exact ae_all_iff.mpr (fun i => (Measure.tendsto_eval_ae_ae
    (μ := fun _ : Fin N => cylinder P L) (i := i)).eventually h)

def continuum (g : GasData J R M) (v : Fin M → Point P) (G : Point P → Point P → ℝ) :
    Density P := fun _ x => g.density (fun i j => G (Sum.elim x v i) (Sum.elim x v j))

/-- (G2) along the chosen quadrature. No convergence at the diagonal is used. -/
def OffDiagonal (m : ℕ → Mesh P L) (G : Point P → Point P → ℝ) : Prop :=
  ∀ x y, interiorPoint L x → interiorPoint L y → x ≠ y →
    Tendsto (fun k => green (m k).T (m k).W ((m k).locate x) ((m k).locate y))
      atTop (𝓝 (G x y))

def Covers (m : ℕ → Mesh P L) : Prop :=
  ∀ x, interiorPoint L x → ∀ᶠ k in atTop, x ∈ (m k).cell ((m k).locate x)

variable (m : ℕ → Mesh P L) (g : GasData J R M) (v : Fin M → Point P)
  (G : Point P → Point P → ℝ)

theorem step_limit (hL : 0 < L) (hv : Function.Injective v)
    (hi : ∀ i, interiorPoint L (v i)) (hc : Covers m) (h2 : OffDiagonal m G) (n : ℕ) :
    ∀ᵐ x ∂area P L n, Tendsto (fun k => (m k).step g v n x)
      atTop (𝓝 (continuum g v G n x)) := by
  filter_upwards [ae_distinct hL v hv n, ae_interior P L n] with x hx hin
  have hy (i) : interiorPoint L (Sum.elim x v i) := by
    cases i with
    | inl i => exact hin i
    | inr i => exact hi i
  have he : ∀ᶠ k in atTop, ∀ i, x i ∈ (m k).cell ((m k).locate (x i)) :=
    eventually_all.mpr fun i => hc _ (hin i)
  have ht := g.density_limit (fun k => (m k).pairs v ((m k).locate ∘ x))
    (fun i j => G (Sum.elim x v i) (Sum.elim x v j)) (by
      intro i j hij
      have h := h2 _ _ (hy i) (hy j) (hx.ne hij)
      cases i <;> cases j <;> exact h)
  apply ht.congr'
  filter_upwards [he] with k hk
  rw [Mesh.step_eq, Set.indicator_of_mem (show x ∈ (m k).box ((m k).locate ∘ x) from Set.mem_univ_pi.mpr hk)]

/-- Finite-volume limit conditional on the two Green function estimates
and a refining family of cylinder meshes. The series on the left is a
finite-site sum at each order, with repetitions and cell areas included. -/
theorem below_two_pi (hL : 0 < L) (hD : min P L / 4 ≤ D) (hK : 0 ≤ K)
    (hg : 0 ≤ γ) (hu : γ < 1) (hq : Small g γ)
    (hv : Function.Injective v) (hi : ∀ i, interiorPoint L (v i))
    (hc : Covers m) (h1 : ∀ k, LogBound (m k).T (m k).W (m k).a D K)
    (h2 : OffDiagonal m G) :
    (∀ n, Integrable (continuum g v G n) (area P L n)) ∧
    (∀ n, Tendsto (fun k => (m k).latticeTerm g v n) atTop
      (𝓝 (term L (continuum g v G) n))) ∧
    Summable (term L (continuum g v G)) ∧
    Tendsto (fun k => ∑' n, (m k).latticeTerm g v n) atTop
      (𝓝 (Xi L (continuum g v G))) := by
  have he : ∀ᶠ k in atTop, ∀ i, v i ∈ (m k).cell ((m k).locate (v i)) :=
    eventually_all.mpr fun i => hc _ (hi i)
  obtain ⟨k₀,hk₀⟩ := eventually_atTop.1 he
  let F := fun k => (m (max k k₀)).step g v
  have hp : 0 < P := Fact.out
  have hpref : 0 ≤ prefactor D K γ := by
    have hd := lt_of_lt_of_le (by positivity : 0 < min P L / 4) hD
    unfold prefactor
    positivity
  have hrate : 0 ≤ rate g D K γ := mul_nonneg (sum_nonneg (fun _ _ => g.nonneg _)) hpref
  have ht (n) : ∀ᵐ x ∂area P L n, Tendsto (fun k => F k n x) atTop
      (𝓝 (continuum g v G n x)) := by
    filter_upwards [step_limit m g v G hL hv hi hc h2 n] with x hx
    exact hx.comp (tendsto_atTop_mono (fun k => le_max_left k k₀) tendsto_id)
  have H := cylinder_limit hL hg hu v hv F (continuum g v G)
    (pow_nonneg hpref M) hrate
    (fun k n => ((m (max k k₀)).step_integrable g v n).aestronglyMeasurable)
    (fun k n => (ae_distinct hL v hv n).mono fun x hx =>
      (m (max k k₀)).step_bound g v hL hD hK (h1 _) hq
        (hk₀ _ (le_max_right _ _)) x hx) ht
  refine ⟨H.2.1, fun n => (H.2.2.1 n).congr' ?_, H.2.2.2.2.1, H.2.2.2.2.2.congr' ?_⟩
  · filter_upwards [eventually_ge_atTop k₀] with k hk
    simp only [F, max_eq_left hk, Mesh.integrate_step]
  · filter_upwards [eventually_ge_atTop k₀] with k hk
    simp only [Xi, F, max_eq_left hk, Mesh.integrate_step]

end Toda.NN
