import OrderAverage

open Real Finset Equiv MeasureTheory
open scoped ENNReal
set_option autoImplicit false
noncomputable section
namespace Toda.NN
variable {I : Type} [LinearOrder I] [Fintype I] {s : Finset I} {i : I}

theorem predecessor_gain {m : ℕ} (hi : i ∈ s) (hm : m < s.card)
    {u : ℝ} (hu : 0 ≤ u) (f : Perm I → ℝ) (h0 : ∀ p, 0 ≤ f p)
    (hf : ∀ p j, j ∈ s → p j < p i → u ≤ f p) :
    (m:ℝ) / (m+1) * u ≤ average f := by
  have hs : 0 < (s.card:ℝ) := by exact_mod_cast card_pos.mpr (show s.Nonempty from ⟨i,hi⟩)
  have hh := first_probability hi
  have he (p : Perm I) : u - firstMark s i p * u ≤ f p := by
    unfold firstMark
    split
    · simpa using h0 p
    · rename_i hn
      push Not at hn
      obtain ⟨j,hj,h⟩ := hn
      simpa using hf p j hj h
  refine le_trans ?_ (average_mono he)
  have ha : average (fun p => u - firstMark s i p * u) =
      u - average (firstMark s i) * u := by
    conv_rhs => lhs; rw [← average_const (A := Perm I) u]
    unfold average
    rw [sum_sub_distrib, ← sum_mul, sub_div, div_mul_eq_mul_div]
  rw [ha,show u - average (firstMark s i) * u = (1-average (firstMark s i))*u by ring]
  apply mul_le_mul_of_nonneg_right _ hu
  have hle : (m:ℝ)+1 ≤ s.card := by exact_mod_cast hm
  have hnn : 0 ≤ average (firstMark s i) :=
    nonneg_of_mul_nonneg_right (by rw [hh]; norm_num) hs
  rw [div_le_iff₀ (by positivity)]
  linarith [mul_le_mul_of_nonneg_right hle hnn]

variable {X : Type} {b : X → ℝ≥0∞} {k : X → X → ℝ≥0∞}

def orderedLink (b : X → ℝ≥0∞) (k : X → X → ℝ≥0∞) (x : I → X) (p : Perm I) (i : I) :=
  b (x i) ⊔ (univ.filter (fun j => p j < p i)).sup (fun j => k (x i) (x j))

variable [MeasurableSpace X] [Nonempty X] {μ : Measure X} [IsFiniteMeasure μ] {γ C : ℝ}

theorem order_integral (h : Step μ b k γ C (Fintype.card I)) (p : Perm I) :
    (∫⁻ x : I → X, ∏ i, orderedLink b k x p i ^ γ ∂Measure.pi (fun _ => μ)) ≤
      ENNReal.ofReal C ^ Fintype.card I := by
  let _ := LinearOrder.lift' p p.injective
  obtain ⟨a⟩ := ‹Nonempty X›
  have he := chain_bound h (univ : Finset I) (fun _ => a) (by simp)
  rw [lmarginal_univ,card_univ] at he
  exact he

end Toda.NN
