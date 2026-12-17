module

public import TodaHeat.PhaseControl
public import Mathlib.Analysis.SpecialFunctions.JapaneseBracket
public import Mathlib.Tactic.NoncommRing

/-! On a vertical line, two remaining resolvent factors make the
partial traces of the difference of third powers integrable. -/
@[expose] public section
noncomputable section
namespace Toda.Heat
open Filter Topology MeasureTheory
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  {P : PartialTrace E} {D R S A B : E →L[ℂ] E} {M : ℝ}

theorem cubic_expand (e : R - S = A * D * B) :
    R^3 - S^3 = R*R*A * D * B + R*A * D * (B*S) + A * D * (B*S*S) := by
  calc
    _ = R*R*(R-S) + R*(R-S)*S + (R-S)*S*S := by noncomm_ring
    _ = _ := by rw [e]; simp only [mul_assoc]

theorem product_norm {U V : E →L[ℂ] E} {x y : ℝ} (p : ‖U‖ ≤ x) (q : ‖V‖ ≤ y) :
    ‖U*V‖ ≤ x*y :=
  (norm_mul_le _ _).trans (mul_le_mul p q (norm_nonneg _) ((norm_nonneg _).trans p))

theorem shifted_norm (p : 0 ≤ M) {y : ℝ} {z : ℂ} (hz : ‖z‖ ≤ M*(1+|y|))
    (hr : ‖R‖ ≤ M/(1+|y|)) : ‖1 + z • R‖ ≤ 1 + M^2 := by
  have i : ‖(1 : E →L[ℂ] E)‖ ≤ 1 := ContinuousLinearMap.norm_id_le
  refine (norm_add_le _ _).trans (add_le_add i ?_)
  rw [norm_smul]
  refine (mul_le_mul hz hr (norm_nonneg _) (by positivity)).trans ?_
  rw [mul_assoc,mul_div_cancel₀ _ (by positivity),sq]

theorem cubic_bound {C X Z : ℝ} (c : 0 ≤ C) (n : ℕ)
    (b : ∀ U V : E →L[ℂ] E, ‖P.tr n (U * D * V)‖ ≤ C * ‖U‖ * ‖V‖)
    (e : R - S = A * D * B) (r : ‖R‖ ≤ X) (s : ‖S‖ ≤ X) (a : ‖A‖ ≤ Z) (d : ‖B‖ ≤ Z) :
    ‖P.tr n ((2:ℂ) • (R^3-S^3))‖ ≤ ‖(2:ℂ)‖ * (3*C*X^2*Z^2) := by
  have t {U V : E →L[ℂ] E} {x y : ℝ} (u : ‖U‖ ≤ x) (v : ‖V‖ ≤ y) :
      ‖P.tr n (U * D * V)‖ ≤ C*x*y :=
    (b U V).trans (mul_le_mul (mul_le_mul_of_nonneg_left u c) v (norm_nonneg _)
      (mul_nonneg c ((norm_nonneg _).trans u)))
  rw [cubic_expand e,map_smul,map_add,map_add,norm_smul]
  apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
  have p := t (product_norm (product_norm r r) a) d
  have q := t (product_norm r a) (product_norm d s)
  have l := t a (product_norm (product_norm d s) s)
  refine (norm_add_le _ _).trans (le_trans
    (add_le_add ((norm_add_le _ _).trans (add_le_add p q)) l) ?_)
  exact le_of_eq (by ring)

theorem Controlled.cubic (d : Controlled P D) {R S : ℝ → E →L[ℂ] E} {z : ℝ → ℂ}
    (p : 0 ≤ M) (e : ∀ y, R y - S y = (1 + z y • R y) * D * (1 + z y • S y))
    (hz : ∀ y, ‖z y‖ ≤ M*(1+|y|)) (hr : ∀ y, ‖R y‖ ≤ M/(1+|y|))
    (hs : ∀ y, ‖S y‖ ≤ M/(1+|y|)) :
    ∃ G : ℝ → ℂ, (∀ y, Tendsto (fun n => P.tr n ((2:ℂ) • (R y ^ 3 - S y ^ 3))) atTop (𝓝 (G y))) ∧
      ∃ B : ℝ → ℝ, Integrable B ∧ ∀ n y, ‖P.tr n ((2:ℂ) • (R y ^ 3 - S y ^ 3))‖ ≤ B y := by
  obtain ⟨C,c,b⟩ := d
  have v (y : ℝ) : ∃ l, Tendsto (fun n => P.tr n ((2:ℂ) • (R y ^ 3 - S y ^ 3))) atTop (𝓝 l) := by
    let A := 1 + z y • R y
    let B := 1 + z y • S y
    obtain ⟨_,i⟩ := (b (R y * R y * A) B).1
    obtain ⟨_,j⟩ := (b (R y * A) (B * S y)).1
    obtain ⟨_,k⟩ := (b A (B * S y * S y)).1
    simp only [cubic_expand (e y),map_smul,map_add]
    exact ⟨_,((i.add j).add k).const_smul (2:ℂ)⟩
  choose G g using v
  let L := ‖(2:ℂ)‖ * (3*C*M^2*(1+M^2)^2)
  have i : Integrable (fun y : ℝ => (1 + ‖y‖) ^ (-(2:ℝ))) :=
    integrable_one_add_norm (by norm_num)
  refine ⟨G,g,_,i.const_mul L,fun n y => ?_⟩
  refine (cubic_bound (P := P) (D := D) c n (fun U V => (b U V).2 n) (e y) (hr y) (hs y)
    (shifted_norm p (hz y) (hr y)) (shifted_norm p (hz y) (hs y))).trans (le_of_eq ?_)
  rw [Real.norm_eq_abs,Real.rpow_neg (by positivity),Real.rpow_two]
  unfold L
  rw [div_pow,div_eq_mul_inv]
  ring

end Toda.Heat
