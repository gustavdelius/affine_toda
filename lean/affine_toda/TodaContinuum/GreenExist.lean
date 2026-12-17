module

public import TodaContinuum.GreenDini
public import TodaContinuum.GreenSmall
public import TodaContinuum.GreenVolterra

/-! Existence of both continuous Volterra factors. Compact support and
continuity suffice. There is no smallness requirement on the interaction. -/
@[expose] public section
noncomputable section
namespace Toda.Green
open Filter Topology MeasureTheory Toda.Pais
variable {μ : Measure ℝ} [IsFiniteMeasure μ] {N : ℕ → ℕ} {A : ℝ}
  {x : ∀ n, Fin (N n) → ℝ} {label : ∀ n, ℝ → Fin (N n)}
variable {C : Type*} [Fintype C] {κ : C → ℂ} {P Q Y Z : C → ℝ → ℂ}

open Set

theorem solve_tri {K : ℝ → ℝ → ℂ} {a : ℝ → ℂ} {u : ℝ → ℝ}
    (ha : -A ≤ A) (s : ∀ᵐ t ∂μ, t ∈ Icc (-A) A)
    (ck : Continuous (Function.uncurry K)) (ca : Continuous a) (cu : Continuous u)
    (tri : ∀ t y, u t ≤ u y → K t y = 0) :
    ∃ v : ℝ → ℂ, Continuous v ∧ ∀ t ∈ Icc (-A) A,
      v t + (∫ y, K t y * v y ∂μ) = a t := by
  let δ := (μ.real univ + 1)⁻¹
  have p : 0 < δ := inv_pos.mpr (add_pos_of_nonneg_of_pos measureReal_nonneg zero_lt_one)
  have q : δ * μ.real univ < 1 := by
    rw [show δ = (μ.real univ + 1)⁻¹ from rfl,inv_mul_lt_iff₀
      (add_pos_of_nonneg_of_pos measureReal_nonneg zero_lt_one),mul_one]
    exact lt_add_one _
  obtain ⟨g,cg,ng,hg⟩ := damp ck cu tri A p
  let L := fun t y => K t y * g y / g t
  have cl : Continuous (Function.uncurry L) :=
    (ck.mul (cg.comp continuous_snd)).div (cg.comp continuous_fst) fun _ => ng _
  obtain ⟨w,cw,hw⟩ := small_solve ha s cl (ca.div cg ng) p.le q hg
  refine ⟨fun y => g y * w y,cg.mul cw,?_⟩
  intro t ht
  have e := congrArg (fun r : ℂ => g t * r) (hw t ht)
  change g t * (_ + _) = g t * (a t / g t) at e
  rw [mul_add,← integral_const_mul,mul_div_cancel₀ _ (ng t)] at e
  refine Eq.trans ?_ e
  congr 1
  apply integral_congr_ae
  filter_upwards with y
  unfold L
  rw [← mul_assoc (g t),mul_div_cancel₀ _ (ng t),mul_assoc]

theorem triangle (κ : C → ℂ) (P Q : C → ℝ → ℂ) {t y : ℝ} (h : t ≤ y) :
    lowerK κ P Q t y = 0 := by
  rw [lowerK,sub_eq_zero]
  apply Finset.sum_congr rfl
  intro i _
  rw [split_green _ _ _ h, inc,out]
  ring

theorem columns (κ : C → ℂ) (ha : -A ≤ A) (s : ∀ᵐ t ∂μ, t ∈ Icc (-A) A)
    (p : ∀ c, Continuous (P c)) (q : ∀ c, Continuous (Q c)) :
    ∃ Y Z, Volterra κ P Q μ A Y Z := by
  have c := lower_cont κ P Q p q
  have left (b : C) := solve_tri ha s c
    (a := fun t => inc κ P b t t) (by unfold inc; fun_prop)
    (u := id) continuous_id (fun _ _ h => triangle _ _ _ h)
  have right (b : C) := solve_tri ha s (K := fun t y => lowerK κ P Q y t)
    (c.comp continuous_swap) (a := fun t => out κ Q b t t) (by unfold out; fun_prop)
    (u := Neg.neg) continuous_neg (fun _ _ h => triangle _ _ _ (neg_le_neg_iff.mp h))
  choose Y cY hY using left
  choose Z cZ hZ using right
  refine ⟨Y,Z,p,q,cY,cZ,hY,?_⟩
  intro b t ht
  simp_rw [mul_comm (Z b _)]
  exact hZ b t ht

end Toda.Green
