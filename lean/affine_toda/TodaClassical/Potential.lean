module

public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

/-! The classical potential, its directional derivatives and the rank-one bosonic truncation.
A root acts by its real linear form on the physical field space. -/

@[expose] public section
noncomputable section
namespace Toda.Classical

section RealPotential
variable {J V : Type*} [Fintype J] [AddCommGroup V] [Module ℝ V]

/-- Exponential sum with a common subtraction. The potential subtracts one and
its derivatives subtract zero. -/
def expSum (α : J → V →ₗ[ℝ] ℝ) (n : J → ℝ) (β c r : ℝ) (x : V) : ℝ :=
  c * ∑ j, n j * (Real.exp (β * α j x) - r)

def potential (α : J → V →ₗ[ℝ] ℝ) (n : J → ℝ) (m β : ℝ) : V → ℝ :=
  expSum α n β (m^2 / β^2) 1

theorem potential_zero (α : J → V →ₗ[ℝ] ℝ) (n : J → ℝ) (m β : ℝ) :
    potential α n m β 0 = 0 := by
  simp [potential, expSum]

/-- The weighted sum of root forms vanishes. Separation is required only on
the physical space, since the ambient cyclic coordinates have a constant mode. -/
theorem unique_vacuum (α : J → V →ₗ[ℝ] ℝ) (n : J → ℝ) (m β : ℝ)
    (hm : 0 < m) (hβ : 0 < β) (hn : ∀ j, 0 < n j)
    (balance : ∀ x, ∑ j, n j * α j x = 0)
    (separate : ∀ x, (∀ j, α j x = 0) → x = 0)
    {x : V} (hx : x ≠ 0) :
    potential α n m β 0 < potential α n m β x := by
  rw [potential_zero]
  unfold potential expSum
  apply mul_pos (by positivity)
  have h : ∑ j, n j * (β * α j x) = 0 := by
    simp_rw [mul_left_comm (n _) β]
    rw [← Finset.mul_sum, balance, mul_zero]
  have hex : ∃ j, α j x ≠ 0 := by
    by_contra! hzero
    exact hx (separate x hzero)
  obtain ⟨i, hi⟩ := hex
  rw [← h]
  refine Finset.sum_lt_sum (fun j _ => mul_le_mul_of_nonneg_left ?_ (hn j).le)
    ⟨i, Finset.mem_univ _, mul_lt_mul_of_pos_left ?_ (hn i)⟩
  · exact le_sub_iff_add_le.mpr (Real.add_one_le_exp _)
  · exact lt_sub_iff_add_lt.mpr (Real.add_one_lt_exp (mul_ne_zero hβ.ne' hi))

/-- Derivative on the actual line through x in direction v. -/
def along (v : V) (f : V → ℝ) (x : V) := deriv (fun t : ℝ => f (x + t • v)) 0

def mixed : List V → (V → ℝ) → V → ℝ
  | [], f => f
  | v :: vs, f => mixed vs (along v f)

theorem expSum_derivative (α : J → V →ₗ[ℝ] ℝ) (n : J → ℝ) (β c r : ℝ) (v x : V) :
    HasDerivAt (fun t : ℝ => expSum α n β c r (x + t • v))
      (expSum α (fun j => n j * α j v) β (c * β) 0 x) 0 := by
  unfold expSum
  simp only [map_add, map_smul, smul_eq_mul, sub_zero]
  rw [mul_assoc c, Finset.mul_sum]
  apply HasDerivAt.const_mul
  refine HasDerivAt.fun_sum ?_
  intro j _
  have h := (((((hasDerivAt_id' (0 : ℝ)).mul_const (α j v)).const_add
    (α j x)).const_mul β).exp.sub_const r).const_mul (n j)
  convert h using 1
  simp only [zero_mul, add_zero, one_mul]
  ring

theorem expSum_mixed (α : J → V →ₗ[ℝ] ℝ) (β : ℝ) (vs : List V) (n : J → ℝ) (c r : ℝ)
    (hl : vs ≠ []) :
    mixed vs (expSum α n β c r) 0 =
      c * β^vs.length * ∑ j, n j * (vs.map (α j)).prod := by
  induction vs generalizing n c r with
  | nil => contradiction
  | cons v vs ih =>
    have he : along v (expSum α n β c r) = expSum α (fun j => n j * α j v) β (c * β) 0 :=
      funext fun x => (expSum_derivative α n β c r v x).deriv
    rw [mixed, he]
    by_cases h : vs = []
    · subst vs
      simp [mixed, expSum]
    · rw [ih _ _ _ h, List.length_cons, pow_succ]
      simp only [List.map_cons, List.prod_cons, mul_assoc]
      ring

/-- eq-n-point-couplings, with an arbitrary ordered list of external directions. -/
theorem n_point_couplings (α : J → V →ₗ[ℝ] ℝ) (n : J → ℝ) (m β : ℝ) (hβ : β ≠ 0)
    (vs : List V) (hl : 2 ≤ vs.length) :
    mixed vs (potential α n m β) 0 =
      m^2 * β^(vs.length - 2) * ∑ j, n j * (vs.map (α j)).prod := by
  unfold potential
  rw [expSum_mixed α β vs n _ _ (by intro h; simp [h] at hl)]
  have he : β^vs.length = β^(vs.length-2) * β^2 := by
    rw [← pow_add, Nat.sub_add_cancel hl]
  rw [he]
  field_simp

end RealPotential

/-- The odd-root pair contribution of eq-super-components, with µ₀ = µ₁ = 2m.
The two opposite roots are represented by a and −a. -/
def oddPairPotential (a m β x : ℝ) : ℝ :=
  let r : Bool → ℝ := fun i => if i then a else -a
  1 / (2 * β^2) * ∑ i, ∑ j, (2*m) * (2*m) * (r i * r j) *
    Real.exp (β * (r i + r j) * x)

def rankOneRoot (a : ℝ) (i : Bool) : ℝ →ₗ[ℝ] ℝ :=
  (if i then 2*a else -(2*a)) • LinearMap.id

theorem even_root_length {a : ℝ} (ha : a^2 = 1/2) : (2*a)^2 = 2 := by
  rw [mul_pow, ha]
  norm_num

/-- With the fermions set to zero, the potential is precisely the two-root
real Toda potential, with unchanged parameters. The kinetic term is common. -/
theorem bosonic_truncation {a : ℝ} (ha : a^2 = 1/2) (m β : ℝ) :
    oddPairPotential a m β = potential (rankOneRoot a) (fun _ => 1) m β := by
  funext x
  simp [oddPairPotential, potential, expSum, rankOneRoot, ← sq, ha,
    ← two_mul, mul_comm β]
  ring_nf

/-- The normalization α = √2 / 2 gives both exponentials and the cross term −2. -/
theorem super_sinh_gordon_components (m β x : ℝ) :
    oddPairPotential (Real.sqrt 2 / 2) m β x =
    m^2 / β^2 * (Real.exp (Real.sqrt 2 * β * x) +
      Real.exp (-(Real.sqrt 2) * β * x) - 2) := by
  have ha : (Real.sqrt 2 / 2)^2 = 1/2 := by
    rw [div_pow, Real.sq_sqrt (by norm_num)]
    norm_num
  rw [bosonic_truncation ha]
  simp only [potential, expSum, rankOneRoot, Fintype.sum_bool, ite_true,
    Bool.false_eq_true, ite_false, LinearMap.smul_apply, LinearMap.id_apply, smul_eq_mul]
  ring_nf

theorem bosonic_mass {a : ℝ} (ha : a^2 = 1/2) (m β : ℝ) (hm : 0 < m) (hβ : β ≠ 0) :
    Real.sqrt (deriv (deriv (oddPairPotential a m β)) 0) = 2*m := by
  have h := n_point_couplings (rankOneRoot a) (fun _ => 1) m β hβ [1,1] (by simp)
  have d (f : ℝ → ℝ) : along 1 f = deriv f := by
    funext x
    simp [along, deriv_comp_const_add]
  rw [mixed, mixed, mixed, d, d] at h
  rw [bosonic_truncation ha, h]
  simp [rankOneRoot]
  rw [show 2*m = Real.sqrt ((2*m)^2) from (Real.sqrt_sq (by positivity)).symm]
  congr 1
  ring_nf
  rw [ha]
  ring

end Toda.Classical

