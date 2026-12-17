module

public import TodaContinuum.MinorOperator
public import TodaContinuum.MinorTranspose
public import TodaContinuum.MinorContinuous

/-! The Fredholm series controls invertibility on L² via its first minor. -/
@[expose] public section
noncomputable section
namespace Toda.Minor
open Filter Topology MeasureTheory Toda.Fredholm
variable {α : Type*} {K : α → α → ℂ} {D : ℝ}

variable [MeasurableSpace α] [TopologicalSpace α] [BorelSpace α] [SecondCountableTopology α]
  {μ : Measure α} [IsFiniteMeasure μ]

theorem compose {J A B : α → α → ℂ} (k : Good K) (j : Good J) (a : Good A) (b : Good B)
    (e : ∀ x z, (∫ y, K x y * J y z ∂μ) = A x z - B x z) :
    operator μ k * operator μ j = operator μ a - operator μ b := by
  apply ContinuousLinearMap.ext
  intro u
  apply Lp.ext
  change (operator μ k (operator μ j u) : Lp ℂ 2 μ) =ᵐ[μ] (operator μ a u - operator μ b u : Lp ℂ 2 μ)
  filter_upwards [representation k (operator μ j u),representation a u,representation b u,
    Lp.coeFn_sub (operator μ a u) (operator μ b u)] with x p q r s
  rw [p,s,Pi.sub_apply,q,r]
  have i := (Lp.memLp u).integrable (by norm_num)
  have l : action μ K (operator μ j u) x = action μ K (action μ J u) x := by
    apply integral_congr_ae
    filter_upwards [representation j u] with y hy
    rw [hy]
  rw [l,fubini k j i x,action,action,← integral_sub (row a i x) (row b i x)]
  simp_rw [e,sub_mul]

variable {N : ℕ → ℕ} {x : ∀ n, Fin (N n) → α} {label : ∀ n, α → Fin (N n)}

theorem inverse (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (h : Good K) (nz : det μ K ≠ 0) :
    ∃ r : Good (resolvent μ K), (1 + operator μ h) * (1 - operator μ r) = 1 ∧
      (1 - operator μ r) * (1 + operator μ h) = 1 := by
  obtain ⟨D,p,b⟩ := h.bound
  obtain ⟨c,g⟩ := regular hl hx h.cont p b nz
  let r : Good (resolvent μ K) := ⟨c,g⟩
  have a := compose (μ := μ) h r h r (fun i j =>
    eq_sub_iff_add_eq.mpr ((add_comm _ _).trans (equation hl hx h.cont p b nz i j)))
  have t := compose (μ := μ) r h h r (fun i j =>
    eq_sub_iff_add_eq.mpr ((add_comm _ _).trans (right_equation hl hx h.cont p b nz i j)))
  refine ⟨r,?_,?_⟩
  · rw [mul_sub,mul_one,add_mul,one_mul,a]
    abel
  · rw [sub_mul,one_mul,mul_add,mul_one,t]
    abel

theorem unit (hl : ∀ n, Measurable (label n))
    (hx : ∀ᵐ y ∂μ, Tendsto (fun n => x n (label n y)) atTop (𝓝 y))
    (h : Good K) (nz : det μ K ≠ 0) : IsUnit (1 + operator μ h) := by
  obtain ⟨r,l,u⟩ := inverse hl hx h nz
  exact ⟨⟨_,1 - operator μ r,l,u⟩,rfl⟩

end Toda.Minor
