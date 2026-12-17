module

public import Mathlib.Analysis.Complex.CauchyIntegral
public import Mathlib.Analysis.Meromorphic.Basic

/-! Contour moments of the resolvent (A − w)⁻¹. The relation G is the graph of A − z. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]

def Resolves (G : E → E → Prop) (R : ℂ → E →L[ℂ] E) (z : ℂ) : Prop :=
  ∀ᶠ w in 𝓝[≠] z, ∀ x y, G x y ↔ R w (y - (w-z) • x) = x

def projection (R : ℂ → E →L[ℂ] E) (z : ℂ) (r : ℝ) : E →L[ℂ] E :=
  -(2 * π * I)⁻¹ • ∮ w in C(z,r), R w

def moment (R : ℂ → E →L[ℂ] E) (z : ℂ) (r : ℝ) (k : ℤ) (x : E) : E :=
  -(2 * π * I)⁻¹ • ∮ w in C(z,r), (w-z)^k • R w x

def tower (G : E → E → Prop) : ℕ → E → Prop
  | 0, x => x = 0
  | n+1, x => ∃ y, G x y ∧ tower G n y

structure OnCircle (G : E → E → Prop) (R : ℂ → E →L[ℂ] E) (z : ℂ) (r : ℝ) : Prop where
  pos : 0 < r
  cont : ContinuousOn R (sphere z r)
  graph : ∀ w ∈ sphere z r, ∀ x y, G x y ↔ R w (y - (w-z) • x) = x

variable {R : ℂ → E →L[ℂ] E} {G : E → E → Prop} {z : ℂ} {r : ℝ}

omit [CompleteSpace E] in
theorem integrate_apply {H : ℂ → E →L[ℂ] E} (h : CircleIntegrable H z r) (x : E) :
    (∮ w in C(z,r), H w) x = ∮ w in C(z,r), H w x := by
  rw [circleIntegral, ContinuousLinearMap.intervalIntegral_apply h.out]
  simp only [circleIntegral, smul_apply]

theorem integrate_map {f : ℂ → E} (h : CircleIntegrable f z r) (A : E →L[ℂ] E) :
    A (∮ w in C(z,r), f w) = ∮ w in C(z,r), A (f w) := by
  rw [circleIntegral, ← A.intervalIntegral_comp_comm h.out]
  simp only [circleIntegral, map_smul]

omit [CompleteSpace E] in
theorem zero_moment (h : OnCircle G R z r) (x : E) :
    moment R z r 0 x = projection R z r x := by
  simp only [projection, smul_apply,
    integrate_apply (h.cont.circleIntegrable h.pos.le), moment, zpow_zero, one_smul]

omit [CompleteSpace E] in
theorem puncture (h : OnCircle G R z r) {w : ℂ} (hw : w ∈ sphere z r) : w-z ≠ 0 := by
  intro e
  rw [sub_eq_zero.mp e, mem_sphere, dist_self] at hw
  exact h.pos.ne hw

omit [CompleteSpace E] in
theorem weight (h : OnCircle G R z r) (k : ℤ) :
    ContinuousOn (fun w => (w-z)^k) (sphere z r) :=
  (continuousOn_id.sub continuousOn_const).zpow₀ k
    (fun _ hw => Or.inl (puncture h hw))

omit [CompleteSpace E] in
theorem regular (h : OnCircle G R z r) (k : ℤ) (x : E) :
    CircleIntegrable (fun w => (w-z)^k • R w x) z r :=
  ((weight h k).smul (h.cont.clm_apply continuousOn_const)).circleIntegrable h.pos.le

end Toda.Riesz
