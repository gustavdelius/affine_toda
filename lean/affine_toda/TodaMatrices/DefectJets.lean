module

public import TodaMatrices.DefectTypes
public import TodaMatrices.DefectGauge
public import TodaMatrices.DefectDelay
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-! Physical meaning of the coordinates used for the action, gauge and delay.
All derivatives here are along a real parameter, e.g. a light-cone line. -/
@[expose] public section
noncomputable section
namespace Toda.Defect
open Toda.Classical Complex Matrix

variable {h : ℕ}

/-- The two diagonal/off-diagonal coefficient derivatives used in the Lax
identities are chain rules, with no choice of square-root branch. -/
theorem root_jets (b : ℂ) (x y : ℝ → Col h) (dx dy : Col h) (t : ℝ)
    (hx : ∀ j, HasDerivAt (fun s => x s j) (dx j) t)
    (hy : ∀ j, HasDerivAt (fun s => y s j) (dy j) t) (j : ZMod h) :
    let p := fun i => b/2*dx i
    let q := fun i => b/2*dy i
    HasDerivAt (fun s => uRoot b (x s) (y s) j) (du (uRoot b (x t) (y t)) p q j) t ∧
    HasDerivAt (fun s => vRoot b (x s) (y s) j) (dv (vRoot b (x t) (y t)) p q j) t := by
  dsimp only [du, dv, uRoot, vRoot]
  rw [← mul_sub, ← mul_sub (b/2) (dy j), mul_comm (b/2*(dx j-dy j)),
    mul_comm (b/2*(dy j-dx (j+1)))]
  exact ⟨(((hx j).sub (hy j)).const_mul (b/2)).cexp,
    (((hy j).sub (hx (j+1))).const_mul (b/2)).cexp⟩

def tauJet (Y : ℝ → ℂ) (a : ℂ) (t : ℝ) :=
  deriv (fun s => 1 + a * Y s) t / (1 + a * Y t)

private theorem computeJet {Y : ℝ → ℂ} {d : ℂ} {t : ℝ} (e : HasDerivAt Y (d * Y t) t)
    (a : ℂ) : tauJet Y a t = d * (a * Y t / (1 + a * Y t)) := by
  rw [tauJet, ((e.const_mul a).const_add 1).deriv]
  ring

/-- Logarithmic derivatives of the τ ratios, used where the τ's are nonzero. -/
theorem ratio_jets {Y : ℝ → ℂ} {d : ℂ} {t : ℝ} (e : HasDerivAt Y (d * Y t) t)
    (r z : ℂ) :
    tauJet Y 1 t - tauJet Y z t = d*logP z (Y t) ∧
    tauJet Y (-r^2*z) t - tauJet Y 1 t = d*logR r z (Y t) := by
  simp only [computeJet e, one_mul, logP, logR]
  constructor <;> ring

variable [NeZero h]

/-- Changing the primitive adds a constant which drops out of the action. -/
theorem lift_invariance (x : plane ℂ h) (U V : Col h) (hv : diff h U = diff h V) :
    selfTerm x.val U = selfTerm x.val V ∧ crossTerm x.val U = crossTerm x.val V := by
  have hspan : x.val ∈ Submodule.span ℂ (Set.range (root (h := h) (K := ℂ))) :=
    (span_roots ℂ h).symm ▸ x.property
  have dot : x.val ⬝ᵥ U = x.val ⬝ᵥ V := by
    refine Submodule.span_induction (p := fun v _ => v ⬝ᵥ U = v ⬝ᵥ V) ?_ ?_ ?_ ?_ hspan
    · rintro _ ⟨j, rfl⟩
      rw [root_dot, root_dot]
      exact congrFun hv j
    · rw [zero_dotProduct, zero_dotProduct]
    · intro u v _ _ hu hv'
      rw [add_dotProduct, add_dotProduct, hu, hv']
    · intro c v _ h'
      rw [smul_dotProduct, smul_dotProduct, h']
  have es (W : Col h) : selfTerm x.val W = x.val ⬝ᵥ (diff h W) - 2*(x.val ⬝ᵥ W) := by
    unfold selfTerm dotProduct
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro j _
    change x.val j * (-W j-W (j+1)) = x.val j * (W j-W (j+1)) - 2*(x.val j*W j)
    ring
  have ec (W : Col h) : crossTerm x.val W = 2*(x.val ⬝ᵥ W) := by
    unfold crossTerm dotProduct
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    ring
  rw [es, es, ec, ec, dot, hv]
  exact ⟨rfl,rfl⟩

omit [NeZero h] in
private theorem on_columns {a r : ℂ} (ha : a ≠ 0) (j : ZMod h) (P Q : Col h → ℂ)
    (e : ∀ w, P w - Q w = a*w j*r) : (∀ w, P w = Q w) ↔ r = 0 := by
  constructor
  · intro hp
    have k := e (fun _ => 1)
    rw [hp, sub_self, mul_one] at k
    exact (mul_eq_zero.mp k.symm).resolve_left ha
  · intro hr w
    rw [← sub_eq_zero, e, hr, mul_zero]

omit [NeZero h] in
theorem gauge_minus_iff {l σ : ℂ} (hl : l ≠ 0) (hs : σ ≠ 0)
    (m : ℂ) (u v pp qp pm qm : Col h) (hu : ∀ i, u i ≠ 0) (hv : ∀ i, v i ≠ 0)
    (j : ZMod h) :
    ((∀ w, L σ l (du u pp qp) (dv v pp qp) w j =
        L σ l u v (ap m l qp (right u v) w) j - ap m l pp (left u v) (L σ l u v w) j) ∧
     (∀ w, L σ l (du u pm qm) (dv v pm qm) w (j+1) =
        L σ l u v (am m l qm (right u v) w) (j+1) -
          am m l pm (left u v) (L σ l u v w) (j+1))) ↔
    gap (m*σ) v pp qp j = 0 ∧ step (-(m/σ)) u pm qm j = 0 := by
  apply and_congr
  · apply on_columns (hu j) j
    intro w
    exact L_plus m u v pp qp w j hl σ
  · apply on_columns (mul_ne_zero (div_ne_zero hs hl) (hv j)) j
    intro w
    simpa only [add_sub_cancel_right] using L_minus m u v pm qm w (j+1) hl hs

omit [NeZero h] in
theorem gauge_plus_iff {l σ : ℂ} (hl : l ≠ 0) (hs : σ ≠ 0)
    (m : ℂ) (u v pp qp pm qm : Col h) (hu : ∀ i, u i ≠ 0) (hv : ∀ i, v i ≠ 0)
    (j : ZMod h) :
    ((∀ w, M σ l (du u pp qp) (dv v pp qp) w j =
        M σ l u v (ap m l pp (left u v) w) j - ap m l qp (right u v) (M σ l u v w) j) ∧
     (∀ w, M σ l (du u pm qm) (dv v pm qm) w j =
        M σ l u v (am m l pm (left u v) w) j - am m l qm (right u v) (M σ l u v w) j)) ↔
    step (m*σ) u pp qp j = 0 ∧ gap (-(m/σ)) v pm qm j = 0 := by
  apply and_congr
  · apply on_columns (mul_ne_zero (neg_ne_zero.mpr (div_ne_zero hl hs)) (hv j)) (j+1)
    intro w
    exact M_plus m u v pp qp w j hs l
  · apply on_columns (hu j) j
    intro w
    exact M_minus m u v pm qm w j hl hs

/-- The common Hirota exponential has the two characteristic derivatives
used in the component conditions, at every spacetime point. -/
theorem pulse_jets (a j : ZMod h) (m : ℝ) (θ ξ : ℂ) (x t : ℝ) :
    let Y := fun y s => wave a j * pulse a m θ ξ y s
    HasDerivAt (fun r : ℝ => Y (x+r) (t+r)) ((particleMass m a : ℂ)*exp (-θ)*Y x t) 0 ∧
    HasDerivAt (fun r : ℝ => Y (x-r) (t+r)) (-(particleMass m a : ℂ)*exp θ*Y x t) 0 := by
  dsimp only
  have d (A K C : ℂ) : HasDerivAt (fun r : ℝ => A*exp (K*r+C)) (K*(A*exp C)) 0 := by
    have e := (((((hasDerivAt_id' (0:ℝ)).ofReal_comp).const_mul K).add_const C).cexp.const_mul A)
    simp only [ofReal_one, mul_one, ofReal_zero, mul_zero, zero_add] at e
    rw [mul_left_comm, mul_comm K]
    exact e
  let M := (particleMass m a : ℂ)
  let C := M*((x:ℂ)*cosh θ-(t:ℂ)*sinh θ)+ξ
  have e1 (r : ℝ) :
      pulse a m θ ξ (x+r) (t+r) = exp (M*exp (-θ)*r+C) := by
    unfold pulse C M
    rw [← cosh_sub_sinh]
    push_cast
    ring_nf
  have e2 (r : ℝ) :
      pulse a m θ ξ (x-r) (t+r) = exp (-M*exp θ*r+C) := by
    unfold pulse C M
    rw [← cosh_add_sinh θ]
    push_cast
    ring_nf
  simp_rw [e1, e2]
  exact ⟨d _ _ _, d _ _ _⟩

/-- Cartan factors of the scaled inverse M in physical coordinates.
The lift Y of the two velocities in the action is also available for the
fields themselves, since the component sum of each is zero. -/
theorem cartan_factors (b : ℂ) (x y : plane ℂ h) :
    ∃ A B : Col h, (∀ i, A i ≠ 0) ∧ (∀ i, B i ≠ 0) ∧
      uRoot b x.val y.val = (fun i => A i*B i) ∧
      vRoot b x.val y.val = (fun i => A i*B (i+1)) := by
  have ex : x.val ∈ LinearMap.range (diff h) := by rw [diff_range]; exact x.property
  have ey : y.val ∈ LinearMap.range (diff h) := by rw [diff_range]; exact y.property
  obtain ⟨X,hx⟩ := ex
  obtain ⟨Y,hy⟩ := ey
  let V := fun i => X i + X (i+1) - 2*Y i
  refine ⟨fun i => exp (b/2*(x.val i - y.val i - V i)), fun i => exp (b/2*V i),
    fun _ => exp_ne_zero _, fun _ => exp_ne_zero _, ?_, ?_⟩
  · funext i
    rw [uRoot, ← exp_add]
    congr 1
    ring
  · funext i
    rw [vRoot, ← exp_add, ← hx, ← hy]
    congr 1
    simp only [diff, LinearMap.coe_mk, AddHom.coe_mk, V]
    ring

omit [NeZero h] in
/-- The same pair of reflections interchanges the two component systems
at the level of their residuals. -/
theorem reflected_rows (c : ℂ) (u v p q : Col h) (j : ZMod h) :
    gap c (fun i => u (-i)) (reflect 1 p) (reflect 0 q) j = step c u p q (-j) ∧
    step c (fun i => v (-i)) (reflect 1 p) (reflect 0 q) j = gap c v p q (-j) := by
  simp only [gap, step, reflect, zero_sub, show (1:ZMod h)-j = -j+1 by ring,
    show -(j-1) = -j+1 by ring, show -(j+1) = -j-1 by ring,
    show (1:ZMod h)-(j+1) = -j by ring]
  constructor <;> ring

end Toda.Defect
