module

public import TodaResolvent.RieszSpectral

/-! The first contour moment represents the shifted operator on the projection range. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz
open Filter Topology Metric Complex circleIntegral
open scoped Real
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
variable {R : ℂ → E →L[ℂ] E} {G : E → E → Prop} {z : ℂ} {r : ℝ}

def first (R : ℂ → E →L[ℂ] E) (z : ℂ) (r : ℝ) : E →L[ℂ] E :=
  -(2 * π * I)⁻¹ • ∮ w in C(z,r), (w-z) • R w

abbrev space (R : ℂ → E →L[ℂ] E) (z : ℂ) (r : ℝ) :=
  LinearMap.range (projection R z r).toLinearMap

def part (R : ℂ → E →L[ℂ] E) (z : ℂ) (r : ℝ) : Module.End ℂ (space R z r) :=
  (projection R z r).toLinearMap.rangeRestrict.comp
    ((first R z r).toLinearMap.comp (space R z r).subtype)

omit [CompleteSpace E] in
theorem first_moment (h : OnCircle G R z r) (x : E) : moment R z r 1 x = first R z r x := by
  have hi : CircleIntegrable (fun w => (w-z) • R w) z r :=
    ((continuousOn_id.sub continuousOn_const).smul h.cont).circleIntegrable h.pos.le
  simp only [first, smul_apply, integrate_apply hi, moment, zpow_one]

theorem first_action (h : OnCircle G R z r) {x y : E} (e : G x y)
    {n : ℕ} (t : tower G n y) : first R z r x = y := by
  have a := recurrence h 0 e
  rw [zero_moment h, zero_add, first_moment h, integral_sub_zpow_of_ne (by decide : (0:ℤ) ≠ -1),
    zero_smul, smul_zero, sub_eq_zero, fixes h t] at a
  exact a.symm

theorem acts (h : OnCircle G R z r) (x : space R z r)
    {n : ℕ} (t : tower G n x.val) : G x.val (part R z r x).val := by
  change G x.val (projection R z r (first R z r x.val))
  cases n with
  | zero =>
    change x.val = 0 at t
    have b := h.pos
    have mem : z + (r:ℂ) ∈ sphere z r := by simp [abs_of_pos b]
    rw [t,map_zero,map_zero,h.graph _ mem]
    simp
  | succ n =>
    obtain ⟨y,e,p⟩ := t
    rw [first_action h e p, fixes h p]
    exact e

theorem kills (h : OnCircle G R z r) (x : space R z r)
    {n : ℕ} (t : tower G n x.val) : (part R z r ^ n) x = 0 := by
  induction n generalizing x with
  | zero =>
    rw [pow_zero]
    exact Subtype.ext t
  | succ n ih =>
    obtain ⟨y,e,p⟩ := t
    rw [pow_succ]
    apply ih (part R z r x)
    change tower G n (projection R z r (first R z r x.val))
    rw [first_action h e p, fixes h p]
    exact p

theorem restricted (h : Resolves G R z) (m : MeromorphicAt R z) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), IsNilpotent (part R z r) ∧
      ∀ x : space R z r, G x.val (part R z r x).val := by
  filter_upwards [regular_circles h m, spectral h m] with r hr ht
  obtain ⟨n,t⟩ := ht.2.2
  have p (x : space R z r) : tower G n x.val := by
    obtain ⟨y,hy⟩ := x.property
    rw [← hy]
    exact t y
  refine ⟨⟨n, ?_⟩, fun x => acts hr x (p x)⟩
  exact LinearMap.ext fun x => kills hr x (p x)

end Toda.Riesz
