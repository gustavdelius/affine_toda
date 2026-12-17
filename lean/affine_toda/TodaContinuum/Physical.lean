module

public import TodaContinuum.PhysicalWeight

/-! Continuity and exponential convergence to the mass matrix on each
half-line, in the original cyclic coordinates. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Toda.Classical Toda.Cyclic Toda.Probe Complex Filter Topology
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {ξ : ℂ}

def coeff (m : ℝ) (a : ZMod h) (ξ : ℂ) (v : ZMod h → ℂ) (i l : ZMod h) :=
  ∑ j, amp m a j ξ * (v j)^2 * Probe.root j i * Probe.root j l

theorem left_factor (reg : ∀ j x, single m a ξ j x ≠ 0) (i l : ZMod h) (x : ℝ) :
    Regular.matrix m a ξ x i l - free h m i l =
      (Real.exp (particleMass m a*x):ℂ) *
        coeff m a ξ (fun j => (single m a ξ j x)⁻¹) i l := by
  rw [free_entry,Regular.matrix,V,← Finset.sum_sub_distrib,coeff,Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [← sub_mul,← sub_mul,weight_formula reg]
  ring

theorem right_factor (reg : ∀ j x, single m a ξ j x ≠ 0) (i l : ZMod h) (x : ℝ) :
    Regular.matrix m a ξ x i l - free h m i l =
      (Real.exp (-particleMass m a*x):ℂ) *
        coeff m a ξ (fun j => (Real.exp (particleMass m a*x):ℂ) * (single m a ξ j x)⁻¹) i l := by
  rw [left_factor reg,neg_mul,Real.exp_neg,ofReal_inv]
  unfold coeff
  rw [Finset.mul_sum,Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  have r : (Real.exp (particleMass m a*x):ℂ) ≠ 0 := ofReal_ne_zero.mpr (Real.exp_pos _).ne'
  field_simp

theorem coeff_limit (m : ℝ) (a : ZMod h) (ξ : ℂ) (i l : ZMod h)
    {F : Filter ℝ} {v : ℝ → ZMod h → ℂ} {u : ZMod h → ℂ}
    (hv : ∀ j, Tendsto (fun x => v x j) F (𝓝 (u j))) :
    Tendsto (fun x => coeff m a ξ (v x) i l) F (𝓝 (coeff m a ξ u i l)) := by
  exact tendsto_finsetSum Finset.univ fun j _ =>
    ((((hv j).pow 2).const_mul (amp m a j ξ)).mul_const (Probe.root j i)).mul_const (Probe.root j l)

theorem tends (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0)
    (i l : ZMod h) :
    Tendsto (fun x => Regular.matrix m a ξ x i l) atBot (𝓝 (free h m i l)) ∧
    Tendsto (fun x => Regular.matrix m a ξ x i l) atTop (𝓝 (free h m i l)) := by
  have u := coeff_limit m a ξ i l (v := fun x j => (single m a ξ j x)⁻¹)
    (u := fun _ => 1) (inv_left hm ha ξ)
  have v := coeff_limit m a ξ i l
    (v := fun x j => (Real.exp (particleMass m a*x):ℂ) * (single m a ξ j x)⁻¹)
    (u := fun j => exp (-ξ) * wave (-a) j) (inv_scaled hm ha ξ)
  have ul : Tendsto (fun x : ℝ => (Real.exp (particleMass m a*x):ℂ)) atBot (𝓝 0) := by
    rw [← ofReal_zero]
    exact tendsto_ofReal_iff.mpr (Real.tendsto_exp_atBot.comp
      ((tendsto_const_mul_atBot_of_pos (particle_positive ha hm)).mpr tendsto_id))
  have vr : Tendsto (fun x : ℝ => (Real.exp (-particleMass m a*x):ℂ)) atTop (𝓝 0) := by
    rw [← ofReal_zero]
    exact tendsto_ofReal_iff.mpr (Real.tendsto_exp_atBot.comp
      ((tendsto_const_mul_atBot_of_neg (neg_neg_of_pos (particle_positive ha hm))).mpr tendsto_id))
  have t := (ul.mul u).add_const (free h m i l)
  have s := (vr.mul v).add_const (free h m i l)
  rw [zero_mul,zero_add] at t s
  exact ⟨t.congr' (.of_forall fun x => (sub_eq_iff_eq_add.mp (left_factor reg i l x)).symm),
    s.congr' (.of_forall fun x => (sub_eq_iff_eq_add.mp (right_factor reg i l x)).symm)⟩

theorem potential (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    Domain.Potential (Regular.matrix m a ξ) := by
  refine ⟨?_,fun i l => ⟨_,(tends hm ha reg i l).1⟩,fun i l => ⟨_,(tends hm ha reg i l).2⟩⟩
  intro i l
  have c (j : ZMod h) : Continuous (single m a ξ j) := by unfold single tau pulse; fun_prop
  have d (j : ZMod h) : Continuous (weight m (single m a ξ) j) :=
    Continuous.div ((continuous_const.mul (c _)).mul (c _)) ((c j).pow 2)
      (fun x => pow_ne_zero 2 (reg j x))
  exact continuous_finsetSum _ fun j _ =>
    ((d j).mul continuous_const).mul continuous_const

theorem exponential (hm : 0 < m) (ha : a ≠ 0) (reg : ∀ j x, single m a ξ j x ≠ 0) :
    ∃ C d : ℝ, 0 ≤ C ∧ 0 < d ∧ ∀ᶠ x : ℝ in atBot, ∀ i j,
      ‖Regular.matrix m a ξ x i j - free h m i j‖ ≤ C * Real.exp (d*x) := by
  let K (i j : ZMod h) := ‖coeff m a ξ (fun _ => 1) i j‖ + 1
  have k (i j) : 0 ≤ K i j := by unfold K; positivity
  let C := ∑ i, ∑ j, K i j
  have c (i j) : K i j ≤ C := by
    exact (Finset.single_le_sum (f := K i) (fun l _ => k _ l) (Finset.mem_univ j)).trans
      (Finset.single_le_sum (f := fun t => ∑ l, K t l)
        (fun t _ => Finset.sum_nonneg fun l _ => k _ _) (Finset.mem_univ i))
  refine ⟨C,particleMass m a,Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => k _ _,
    particle_positive ha hm,?_⟩
  simp only [eventually_all]
  intro i j
  have u := coeff_limit m a ξ i j (v := fun x l => (single m a ξ l x)⁻¹)
    (u := fun _ => 1) (inv_left hm ha ξ)
  filter_upwards [u.norm.eventually (gt_mem_nhds (show ‖coeff m a ξ (fun _ => 1) i j‖ < K i j by
    unfold K; linarith))] with x hx
  rw [left_factor reg,norm_mul,Complex.norm_real,Real.norm_of_nonneg (Real.exp_pos _).le,mul_comm]
  exact mul_le_mul_of_nonneg_right ((le_of_lt hx).trans (c i j)) (Real.exp_pos _).le

end Toda.Physical
