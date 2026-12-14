import OrderedMoment

open Real Finset Equiv MeasureTheory Toda.Cylinder Toda.NN
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster

variable {P L : ℝ} [Fact (0 < P)] {N M : ℕ} {J R : Type} [Fintype R]
    {D B s p : ℝ} {g : GasData J R M} {v : Fin M → Point P}

theorem separated_cap (hL : 0 < L) (hv : Function.Injective v) :
    ∃ D : ℝ, 0 < D ∧ D ≤ 2*P+L ∧ ∀ i j, i ≠ j → 3*D ≤ distance (v i) (v j) := by
  let s := insert (2*P+L) ((univ : Finset (Fin M)).offDiag.image
    (fun t => distance (v t.1) (v t.2)/3))
  have hs : s.Nonempty := insert_nonempty _ _
  refine ⟨s.min' hs,?_,min'_le _ _ (mem_insert_self _ _),?_⟩
  · have hp : 0 < P := Fact.out
    rcases mem_insert.mp (min'_mem s hs) with he | he
    · rw [he]; positivity
    obtain ⟨⟨i,j⟩,hij,he⟩ := mem_image.mp he
    rw [← he]
    exact div_pos (distance_pos (hv.ne (mem_offDiag.mp hij).2.2)) (by norm_num)
  intro i j hij
  rw [mul_comm,← le_div_iff₀ (by norm_num : (0:ℝ) < 3)]
  exact min'_le _ _ (mem_insert_of_mem (mem_image.mpr
    ⟨(i,j),mem_offDiag.mpr ⟨mem_univ _,mem_univ _,hij⟩,rfl⟩))

theorem choose_length (m : ℕ) (hD : 0 < D) :
    ∃ B : ℝ, 0 < B ∧ inflation m * B ≤ D ∧ 3 * inflation m * B ≤ 1 := by
  have hf := one_pos.trans_le (inflation_ge m)
  refine ⟨min (D/inflation m) (1/(3*inflation m)),by positivity,?_,?_⟩
  · rw [mul_comm,← le_div_iff₀ hf]; exact min_le_left _ _
  rw [mul_comm,← le_div_iff₀ (by positivity : 0 < 3*inflation m)]
  exact min_le_right _ _

theorem normalizer_eq (H s : ℝ) (M N : ℕ) :
    normalizer H s M N = exp (((M:ℝ)+1)*H) * exp H ^ N * (N.factorial:ℝ)^s := by
  have hp : 0 < (N.factorial:ℝ) := by exact_mod_cast N.factorial_pos
  rw [normalizer,rpow_def_of_pos hp,← exp_nat_mul,← exp_add,← exp_add]
  congr 1
  push_cast
  ring

theorem uniform_assignment (c : Parameters g s p) (hL : 0 < L) (hv : Function.Injective v) :
    ∃ A C : ℝ, 0 ≤ A ∧ 0 ≤ C ∧ ∀ (b : Mesh P L), (∀ i, v i ∈ b.cell (b.locate (v i))) →
    ∀ (N : ℕ) (j : Fin N → J), (b.a^2)^N * (∑ u, g.weightAt j (b.pairs v u)^p) ≤
      A * C^N * (N.factorial:ℝ)^s := by
  obtain ⟨D,hD,hd,hsep⟩ := separated_cap hL hv
  obtain ⟨B,hB,hc,hb⟩ := choose_length c.m hD
  let H := rate P L B s p c.Q c.t c.e c.m M
  have hγ : 0 ≤ (c.t + M*c.e)/2 :=
    div_nonneg (add_nonneg c.positive (mul_nonneg (by positivity) c.fixed)) (by norm_num)
  obtain ⟨C,hC,hi⟩ := integrate_orders L v hγ (by linarith [c.slack])
  refine ⟨exp (((M:ℝ)+1)*H),C*exp H,by positivity,by positivity,?_⟩
  intro b hcov N j
  have hn : 0 < normalizer H s M N := exp_pos _
  have hh := weightCell_integral b v g j p (normalizer H s M N)
  have he := hi N _ hh.1 (weightCell_nonneg _ _ _ _ _ _ hn)
    (weightCell_bound b c hD hd hB hc hb hcov hsep j)
  rw [hh.2,div_le_iff₀ hn,normalizer_eq] at he
  refine he.trans_eq ?_
  rw [mul_pow]
  ac_rfl

variable [Fintype J]

theorem cluster_bound (c : Parameters g s p) (hL : 0 < L) (hv : Function.Injective v) :
    ∃ A C : ℝ, 0 ≤ A ∧ 0 ≤ C ∧ ∀ (b : Mesh P L), (∀ i, v i ∈ b.cell (b.locate (v i))) →
      ∀ N, b.clusterMoment g v p N ≤ A * envelope 0 C s N := by
  obtain ⟨A,C,ha,hc,hh⟩ := uniform_assignment c hL hv
  have hz : 0 ≤ ∑ j, g.activity j := sum_nonneg (fun _ _ => g.nonneg _)
  refine ⟨A,(∑ j, g.activity j)*C,ha,mul_nonneg hz hc,?_⟩
  intro b hcov N
  have he : ∑ j : Fin N → J, g.coeff j = (∑ j, g.activity j)^N / N.factorial := by
    simp only [GasData.coeff,← sum_div]
    apply congrArg (fun x : ℝ => x / (N.factorial : ℝ))
    simpa using (Fintype.prod_sum (fun (_ : Fin N) (j : J) => g.activity j)).symm
  rw [Mesh.clusterMoment]
  simp only [GasData.moment]
  rw [sum_comm,mul_sum]
  calc
    _ ≤ ∑ j : Fin N → J, g.coeff j * (A * C^N * (N.factorial:ℝ)^s) := by
      apply sum_le_sum
      intro j _
      rw [← mul_sum,mul_left_comm]
      have hn : 0 ≤ g.coeff j := div_nonneg (prod_nonneg (fun _ _ => g.nonneg _)) (by positivity)
      exact mul_le_mul_of_nonneg_left (hh b hcov N j) hn
    _ = _ := by
      rw [← sum_mul,he,envelope,Nat.add_zero,mul_pow]
      ring

end Toda.Cluster
