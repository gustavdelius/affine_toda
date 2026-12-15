import Gas
open Real Filter Topology Finset
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {D : Type} [Fintype D]

/-- Simultaneous finite cutoffs are cofinal, including when the field has
no components. -/
theorem boxes [DecidableEq D] : Tendsto (fun s : Finset ℕ => Fintype.piFinset (fun _ : D => s))
    atTop atTop := by
  classical
  refine Monotone.tendsto_atTop_finset ?_ fun f => ⟨univ.image f,?_⟩
  · intro s t h f hf
    exact Fintype.mem_piFinset.mpr fun i => h (Fintype.mem_piFinset.mp hf i)
  · exact Fintype.mem_piFinset.mpr fun i => mem_image_of_mem f (mem_univ i)

theorem occupation_sum {g : D → ℕ → ℝ} {a : D → ℝ}
    (h : ∀ j, HasSum (g j) (a j)) :
    HasSum (fun n : D → ℕ => ∏ j, g j (n j)) (∏ j, a j) := by
  classical
  let f := fun n : D → ℕ => ∏ j, g j (n j)
  have ha : Summable (fun n => ‖f n‖) := by
    apply summable_of_sum_le (c := ∏ j, ∑' k, ‖g j k‖) (fun n => norm_nonneg _)
    intro s
    obtain ⟨t,ht⟩ := ((boxes (D := D)).eventually (eventually_ge_atTop s)).exists
    refine (sum_le_sum_of_subset_of_nonneg ht (fun n _ _ => norm_nonneg (f n))).trans ?_
    simp only [f,norm_prod]
    rw [sum_prod_piFinset t (fun j k => ‖g j k‖)]
    exact prod_le_prod₀ (fun _ _ => by positivity) fun j _ =>
      (h j).summable.norm.sum_le_tsum _ (fun _ _ => norm_nonneg _)
  have hb : Tendsto (fun s : Finset ℕ => ∑ n ∈ Fintype.piFinset (fun _ : D => s), f n)
      atTop (𝓝 (∏ j, a j)) := by
    simp_rw [f,sum_prod_piFinset (g := g)]
    exact tendsto_finsetProd _ fun i _ => h i
  have hf := ha.of_norm.hasSum
  exact (tendsto_nhds_unique (hf.comp (boxes (D := D))) hb) ▸ hf

def monomial (u : Field D) (n : D → ℕ) :=
  ∏ j, (u j)^(n j) / √(Nat.factorial (n j))

theorem monomial_sum (u v : Field D) :
    HasSum (fun n => monomial u n * monomial v n) (exp (inner ℝ u v)) := by
  have h (j : D) : HasSum (fun n : ℕ =>
      ((u j)^n / √(Nat.factorial n)) * ((v j)^n / √(Nat.factorial n))) (exp (v j * u j)) := by
    rw [Real.exp_eq_exp_ℝ]
    refine (NormedSpace.expSeries_div_hasSum_exp (v j * u j)).congr_fun fun n => ?_
    rw [div_mul_div_comm,Real.mul_self_sqrt (by positivity),mul_pow,mul_comm ((u j)^n)]
  simp only [monomial,← Finset.prod_mul_distrib,EuclideanSpace.inner_eq_star_dotProduct,
    dotProduct,Pi.star_apply,star_trivial,exp_sum]
  exact occupation_sum (D := D) (g := fun j n =>
    ((u j)^n / √(Nat.factorial n)) * ((v j)^n / √(Nat.factorial n)))
    (a := fun j => exp (v j * u j)) h

end Toda.Cylinder.Sine
