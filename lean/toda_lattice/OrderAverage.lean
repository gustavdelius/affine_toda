import Nearest

open Real Finset Equiv
set_option autoImplicit false
noncomputable section
namespace Toda.NN

variable {I : Type} [LinearOrder I] [Fintype I] {s : Finset I} {i j : I}

def average {A : Type} [Fintype A] (f : A → ℝ) := (∑ p, f p) / Fintype.card A

section
variable {A B : Type} [Fintype A] [Nonempty A]

theorem average_const (c : ℝ) : average (fun _ : A => c) = c := by
  unfold average
  rw [sum_const,card_univ,nsmul_eq_mul,mul_div_cancel_left₀ _ (by positivity)]

omit [Nonempty A] in
theorem average_mono {f g : A → ℝ} (h : ∀ p, f p ≤ g p) : average f ≤ average g :=
  div_le_div_of_nonneg_right (sum_le_sum fun i _ => h i) (by positivity)

omit [Nonempty A] in
theorem average_sum (t : Finset B) (f : A → B → ℝ) :
    average (fun p => ∑ i ∈ t, f p i) = ∑ i ∈ t, average (fun p => f p i) := by
  unfold average
  rw [sum_comm, sum_div]

theorem average_exp (f : A → ℝ) : exp (average f) ≤ average (fun p => exp (f p)) := by
  let u := average f
  have he (p : A) : exp u * ((f p - u) + 1) ≤ exp (f p) := by
    refine (mul_le_mul_of_nonneg_left (add_one_le_exp _) (exp_pos u).le).trans_eq ?_
    rw [← exp_add,add_sub_cancel]
  refine le_trans ?_ (average_mono he)
  change exp u ≤ _
  unfold average
  rw [← mul_sum,sum_add_distrib,sum_sub_distrib,sum_const,sum_const,
    card_univ,nsmul_eq_mul,nsmul_eq_mul,mul_one]
  have hh : ∑ p, f p = (Fintype.card A:ℝ) * u :=
    (mul_div_cancel₀ _ (by positivity : (Fintype.card A:ℝ) ≠ 0)).symm
  rw [hh,sub_self,zero_add,mul_div_cancel_right₀ _ (by positivity)]

end

def firstMark (s : Finset I) (i : I) (p : Perm I) : ℝ :=
  if ∀ j ∈ s, p i ≤ p j then 1 else 0

theorem first_sum (h : s.Nonempty) (p : Perm I) : ∑ i ∈ s, firstMark s i p = 1 := by
  obtain ⟨i,hi,he⟩ := exists_min_image s p h
  rw [sum_eq_single_of_mem i hi]
  · exact ite_eq_left he
  intro j hj hn
  exact ite_eq_right (fun hh => hn (p.injective (le_antisymm (hh i hi) (he j hj))))

theorem first_equal (hi : i ∈ s) (hj : j ∈ s) :
    average (firstMark s i) = average (firstMark s j) := by
  unfold average
  rw [← Equiv.sum_comp (Equiv.mulRight (swap i j : Perm I)) (firstMark s i)]
  apply congrArg (fun x : ℝ => x / (Fintype.card (Perm I) : ℝ))
  apply sum_congr rfl
  intro p _
  have hm (k : I) (hk : k ∈ s) : swap i j k ∈ s := by
    rw [swap_apply_def]; split_ifs <;> assumption
  change firstMark s i (p * swap i j) = _
  simp only [firstMark, Perm.mul_apply, swap_apply_left]
  have he : (∀ k ∈ s, p j ≤ p (swap i j k)) ↔ ∀ k ∈ s, p j ≤ p k := by
    refine ⟨fun h k hk => ?_,fun h k hk => h _ (hm k hk)⟩
    simpa using h _ (hm k hk)
  simp only [he]

theorem first_probability (hi : i ∈ s) :
    (s.card:ℝ) * average (firstMark s i) = 1 := by
  have he := average_sum s (fun p j => firstMark s j p)
  simp_rw [first_sum (show s.Nonempty from ⟨i,hi⟩), average_const] at he
  rw [← nsmul_eq_mul, ← sum_const, he]
  exact sum_congr rfl (fun j hj => first_equal hi hj)

end Toda.NN
