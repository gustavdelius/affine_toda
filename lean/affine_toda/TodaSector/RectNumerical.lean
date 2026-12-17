module

public import TodaSector.Strip
public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.Topology.MetricSpace.HausdorffDistance

/-! The sign of the numerical range is opposite to the semigroup
generator. Cauchy–Schwarz on unit vectors controls every shifted norm. -/
@[expose] public section
noncomputable section
namespace Toda.Sector
open Complex Set
open scoped InnerProductSpace
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
  {A : E →ₗ.[ℂ] E} {z : ℂ} {α v d : ℝ}

def halfStrip (α v : ℝ) : Set ℂ := {z | α ≤ z.re ∧ |z.im| ≤ v}

def Numerical (A : E →ₗ.[ℂ] E) (α v : ℝ) : Prop :=
  ∀ x : A.domain, ‖(x:E)‖ = 1 → ⟪(x:E),-A x⟫_ℂ ∈ halfStrip α v

theorem unit_lower (p : Numerical A α v) (q : ∀ w ∈ halfStrip α v, d ≤ dist z w)
    (x : A.domain) (hx : ‖(x:E)‖ = 1) :
    d ≤ ‖(-z) • (x:E) - A x‖ := by
  have a : ⟪(x:E),(x:E)⟫_ℂ = 1 := by simp [inner_self_eq_norm_sq_to_K,hx]
  have e : ⟪(x:E),(-z) • (x:E) - A x⟫_ℂ = ⟪(x:E),-A x⟫_ℂ - z := by
    rw [inner_sub_right,inner_smul_right,a,mul_one,inner_neg_right]
    abel
  have r := norm_inner_le_norm (𝕜 := ℂ) (x:E) ((-z) • (x:E) - A x)
  rw [e,hx,one_mul] at r
  have s := q _ (p x hx)
  rw [dist_comm,dist_eq_norm] at s
  exact s.trans r

theorem numerical_lower (p : Numerical A α v)
    (q : ∀ w ∈ halfStrip α v, d ≤ dist z w) : Lower A z d := by
  intro x
  by_cases h : (x:E) = 0
  · rw [h,norm_zero,mul_zero]
    exact norm_nonneg _
  have t := norm_pos_iff.mpr h
  let a : ℂ := ↑(‖(x:E)‖⁻¹)
  have n : ‖a‖ = ‖(x:E)‖⁻¹ := by
    unfold a
    rw [Complex.norm_real,Real.norm_of_nonneg (by positivity)]
  have m : ‖((a • x : A.domain) : E)‖ = 1 := by
    change ‖a • (x:E)‖ = 1
    rw [norm_smul,n,inv_mul_cancel₀ t.ne']
  have b := unit_lower p q (a • x) m
  rw [A.map_smul] at b
  change d ≤ ‖(-z) • a • (x:E) - a • A x‖ at b
  rw [smul_comm (-z) a,← smul_sub,norm_smul,n,le_inv_mul_iff₀ t,mul_comm] at b
  exact b

theorem numerical_strip (p : Numerical A α v) : Strip A α v := by
  intro w r h
  refine numerical_lower p (fun u hu => ?_)
  rcases h with h|h
  · rw [dist_comm,dist_eq_norm]
    have a := Complex.re_le_norm (u-w)
    rw [sub_re] at a
    linarith [hu.1]
  · rw [dist_eq_norm]
    have a := Complex.abs_im_le_norm (w-u)
    rw [sub_im] at a
    have e : |w.im| ≤ |w.im-u.im| + |u.im| := by
      simpa only [sub_add_cancel] using abs_add_le (w.im-u.im) u.im
    linarith [hu.2]

theorem outside_halfStrip [CompleteSpace E] (p : Numerical A α v) (l : Left A)
    (hz : z ∉ halfStrip α v) : -z ∈ A.resolventSet := by
  by_cases g : α ≤ z.re
  · have q : v < |z.im| := lt_of_not_ge (fun r => hz ⟨g,r⟩)
    exact outside (numerical_strip p) l (sub_pos.mpr q) (.inr le_rfl)
  · exact outside (numerical_strip p) l (sub_pos.mpr (lt_of_not_ge g)) (.inl le_rfl)

theorem distance_bound [CompleteSpace E] (p : Numerical A α v) (l : Left A)
    (hv : 0 ≤ v) (hz : z ∉ halfStrip α v) :
    ‖R A z‖ ≤ (Metric.infDist z (halfStrip α v))⁻¹ := by
  have n : (halfStrip α v).Nonempty := ⟨(α:ℂ),le_rfl,by simpa using hv⟩
  have c : IsClosed (halfStrip α v) := (isClosed_le continuous_const continuous_re).inter
    (isClosed_le continuous_im.abs continuous_const)
  have h := outside_halfStrip p l hz
  exact (LinearPMap.isResolventAt_resolvent h).norm_le_inv ((c.notMem_iff_infDist_pos n).mp hz)
    (numerical_lower p (fun _ hu => Metric.infDist_le_dist_of_mem hu))

end Toda.Sector
