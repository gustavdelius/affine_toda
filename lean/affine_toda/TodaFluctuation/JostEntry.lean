module

public import TodaFluctuation.JostLeading

/-! Wronskian entries for the Hirota form. At the right end only the
asymptotic values and rationality in real exponentials are inputs. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Complex Filter Topology Toda.Wronskian

variable {ι : Type*} [Fintype ι] {V : Potential ι} {u v : Wave ι}
  {κ τ z A : ℂ} {a b : ι → ℂ}

structure Form (u : Wave ι) (κ A : ℂ) (a : ι → ℂ) : Prop where
  value : ∀ i, Tendsto (fun x : ℝ => exp (-(κ*x)) * u.f i x) atTop (𝓝 (A * a i))
  rational : ∀ i, RationalExp (fun x : ℝ => exp (-(κ*x)) * u.f i x)

theorem normalized_deriv (hu : Solves V z u) (i : ι) (κ : ℂ) :
    (fun x : ℝ => exp (-(κ*x)) * u.d i x) =
    fun x => deriv (fun y : ℝ => exp (-(κ*y)) * u.f i y) x +
      κ * (exp (-(κ*x)) * u.f i x) := by
  funext x
  have de : HasDerivAt (fun y : ℝ => -(κ*y)) (-κ) x := by
    simpa using! ((hasDerivAt_id' x).ofReal_comp.const_mul κ).neg
  change _ = deriv ((fun y : ℝ => exp (-(κ*y))) * u.f i) x + _
  rw [(de.cexp.mul (hu.first i x)).deriv]
  ring

theorem rational_deriv (hu : Solves V z u) (h : Form u κ A a) (i : ι) :
    RationalExp (fun x : ℝ => exp (-(κ*x)) * u.d i x) := by
  rw [normalized_deriv hu]
  exact rat_add (rat_deriv (h.rational i)) (rat_mul (rational (Toda.Jost.constant κ)) (h.rational i))

theorem slope_limit (hu : Solves V z u) (h : Form u κ A a) : Tail atTop u κ A a := by
  refine ⟨h.value, fun i => ?_⟩
  rw [normalized_deriv hu]
  simpa only [zero_add] using (slope (h.rational i) (h.value i)).add ((h.value i).const_mul κ)

theorem rational_wronskian (hu : Solves V z u) (hv : Solves V z v)
    (p : Form u κ A a) (q : Form v (-τ) 1 b) :
    RationalExp (fun x : ℝ => exp (-((κ-τ)*x)) * W u v x) := by
  have r := rat_sum Finset.univ _ (fun i =>
    rat_sub (rat_mul (p.rational i) (rational_deriv hv q i))
      (rat_mul (rational_deriv hu p i) (q.rational i)))
  convert r using 1
  funext x
  rw [W, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [mul_sub, mul_mul_mul_comm (exp _) (u.f i x), mul_mul_mul_comm (exp _) (u.d i x),
    ← exp_add, show -(κ*x) + -(-τ*x) = -((κ-τ)*x) by ring]

theorem clear {f : ℝ → ℂ} {δ : ℂ}
    (a : RationalExp (fun x : ℝ => exp (-(δ*x)) * f x)) : Nonempty (Cleared f δ) := by
  obtain ⟨m,n,⟨s,c,em⟩,⟨t,d,en⟩,hn,h⟩ := a
  obtain ⟨z,hz⟩ := eventually_atTop.mp (hn.and h)
  refine ⟨⟨s,t,c,d,z,?_,?_⟩⟩
  · by_contra! he
    apply (hz z le_rfl).1
    rw [en]
    exact Finset.sum_eq_zero fun i hi => by rw [he i hi, zero_mul]
  · intro x hx
    rw [← en, ← em]
    obtain ⟨v,w⟩ := hz x hx.le
    rw [← (eq_div_iff v).mp w, ← mul_assoc, ← mul_assoc, ← exp_add, add_neg_cancel,
      exp_zero, one_mul]

theorem hirota {m n : ℝ} (hz : z.im ≠ 0)
    (hκ : κ^2 = (m:ℂ)-z) (hτ : τ^2 = (n:ℂ)-z)
    (hs : ∀ x i j, V x i j = V x j i) (hu : Solves V z u) (hv : Solves V z v)
    (p : Form u κ A a) (q : Form v (-τ) 1 b)
    (orth : κ ≠ τ → ∑ i, a i*b i = 0) (x : ℝ) :
    W u v x = (-2*κ*A) * ∑ i, a i*b i := by
  obtain ⟨d⟩ := clear (rational_wronskian hu hv p q)
  exact hirota_entry hz hκ hτ hs hu hv (slope_limit hu p) (slope_limit hv q) orth (fun _ => d) x

end Toda.Jost
