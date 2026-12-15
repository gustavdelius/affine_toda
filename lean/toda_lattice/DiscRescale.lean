import DiscStep
open Filter Topology MeasureTheory Toda.NN Toda.Cylinder Toda.Transfer
open scoped BoundedContinuousFunction
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]

def enlarge (g : GasData J R 0) {A : ℝ} (ha : 0 ≤ A) : GasData J R 0 where
  activity := fun j => A * g.activity j
  charge := g.charge
  external := g.external
  nonneg := fun j => mul_nonneg ha (g.nonneg j)

omit [DecidableEq R] in
theorem potential_scale (m : Mesh P L) (g : GasData J R 0) {A : ℝ} (ha : 0 ≤ A) :
    halfPotential m (enlarge g ha) = (A:ℂ) • halfPotential m g := by
  apply BoundedContinuousFunction.ext
  intro x
  change potential m (enlarge g ha) x / 2 = (A:ℂ) * (potential m g x / 2)
  rw [← mul_div_assoc]
  congr 1
  unfold potential source
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  have he : rowB m (enlarge g ha) i = A * rowB m g i := by
    simp only [rowB,activity,Mesh.fugacity,wickFugacity,enlarge]
    ring
  rw [he,Complex.ofReal_mul,mul_assoc]
  rfl

theorem disc_rescale (m : Mesh P L) (g : GasData J R 0) {A : ℝ} (ha : 0 < A) :
    discStep m (enlarge g ha.le) (A:ℂ)⁻¹ = normalizedStep m g := by
  rw [← disc_physical,discStep,discStep,family,family,potential_scale,
    inv_smul_smul₀ (Complex.ofReal_ne_zero.mpr ha.ne'),one_smul]

def reference (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :=
  (freeScale m R:ℂ) • freeRow m R

theorem disc_zero (m : Mesh P L) (g : GasData J R 0) :
    discStep m g 0 = reference m R := by
  have he : multiply (rowLaw m.W R) 1 = 1 := by
    apply ContinuousLinearMap.ext
    intro x
    change multiply (rowLaw m.W R) 1 x = x
    apply Lp.ext
    filter_upwards [multiply_ae 1 x] with t ht
    rw [ht]
    exact one_mul _
  rw [discStep,family,zero_smul,NormedSpace.exp_zero,sandwich,he,one_mul,mul_one]
  rfl

theorem disc_power (m : Mesh P L) (g : GasData J R 0) (C : ℝ)
    (hc : ∀ n : ℕ, ‖normalizedStep m (balancedGas g) ^ n‖ ≤ Real.exp (C*(n*m.a)))
    (n : ℕ) (z : ℂ) (hz : ‖z‖ ≤ 1) :
    ‖discStep m g z ^ n‖ ≤ Real.exp (C*(n*m.a)) := by
  by_cases hn : n = 0
  · simpa [hn] using hc 0
  have hh := hc 1
  rw [pow_one,Nat.cast_one,one_mul] at hh
  refine (norm_pow_le' _ (Nat.pos_of_ne_zero hn)).trans ?_
  refine (pow_le_pow_left₀ (norm_nonneg _) ((disc_domination m g hz).trans hh) n).trans_eq ?_
  rw [← Real.exp_nat_mul]
  congr 1
  ring

end Toda.OS
