module

public import TodaContinuum.GreenGrid
public import Mathlib.Topology.UniformSpace.Dini
public import Mathlib.Analysis.SpecificLimits.Basic

/-! A continuous triangular kernel on a compact interval is uniformly
small after exponential conjugation. This also allows atoms on the diagonal. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}

theorem damp {K : ℝ → ℝ → ℂ} {u : ℝ → ℝ}
    (c : Continuous (Function.uncurry K)) (d : Continuous u)
    (tri : ∀ t s, u t ≤ u s → K t s = 0)
    (A : ℝ) {δ : ℝ} (hδ : 0 < δ) :
    ∃ g : ℝ → ℂ, Continuous g ∧ (∀ t, g t ≠ 0) ∧
      ∀ t ∈ Set.Icc (-A) A, ∀ s ∈ Set.Icc (-A) A, ‖K t s * g s / g t‖ ≤ δ := by
  let D := Set.Icc (-A) A
  let r := fun p : ℝ × ℝ => Real.exp (u p.2) / Real.exp (u p.1)
  let F := fun n : ℕ => fun p : ℝ × ℝ => ‖K p.1 p.2‖ * (r p)^n
  have cf (n) : Continuous (F n) := by
    have cr : Continuous r := (d.comp continuous_snd).rexp.div
      (d.comp continuous_fst).rexp (fun p => (Real.exp_pos _).ne')
    exact c.norm.mul (cr.pow n)
  have p (x) : 0 ≤ r x := by unfold r; positivity
  have l (x : ℝ × ℝ) (e : u x.2 < u x.1) : r x < 1 :=
    (div_lt_one (Real.exp_pos _)).mpr (Real.exp_lt_exp.mpr e)
  have dec (x : ℝ × ℝ) : Antitone (F · x) := by
    intro i j ij
    by_cases h : u x.2 < u x.1
    · exact mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one (p x) (l x h).le ij) (norm_nonneg _)
    simp [F,tri _ _ (not_lt.mp h)]
  have lim (x : ℝ × ℝ) : Tendsto (F · x) atTop (𝓝 0) := by
    by_cases h : u x.2 < u x.1
    · simpa only [mul_zero] using!
        (tendsto_pow_atTop_nhds_zero_of_lt_one (p x) (l x h)).const_mul ‖K x.1 x.2‖
    simp [F,tri _ _ (not_lt.mp h)]
  have co : IsCompact (D ×ˢ D) := isCompact_Icc.prod isCompact_Icc
  have t := Antitone.tendstoUniformlyOn_of_forall_tendsto (F := F) (f := fun _ => (0:ℝ)) co
    (fun n => (cf n).continuousOn) (fun x _ => dec x) continuousOn_const (fun x _ => lim x)
  obtain ⟨n,hn⟩ := (Metric.tendstoUniformlyOn_iff.mp t δ hδ).exists
  refine ⟨fun x => (Real.exp (u x) : ℂ)^n,by fun_prop,
    fun x => pow_ne_zero n (Complex.ofReal_ne_zero.mpr (Real.exp_pos _).ne'),?_⟩
  intro x hx y hy
  have b := hn (x,y) ⟨hx,hy⟩
  simp only [Real.dist_eq,zero_sub,abs_neg] at b
  refine le_trans ?_ ((le_abs_self _).trans b.le)
  simp only [norm_div,norm_mul,norm_pow,Complex.norm_real,Real.norm_of_nonneg (Real.exp_pos _).le,
    F,r,div_pow,mul_div_assoc]
  exact le_rfl

end Toda.Green
