module

public import TodaProof.CauchyShift
public import TodaAnalysis.Modes
public import Mathlib.Analysis.Analytic.Uniqueness

/-! Scale all amplitudes by a single parameter. At zero the determinant is one.
Analytic continuation then removes the temporary invertibility condition. -/
@[expose] public section
noncomputable section
namespace Toda.Cauchy
open Toda.Theta Filter Topology
variable {N : Type*} [LinearOrder N] [Fintype N]

def Eqn (P Q u : N → ℂ) : Prop :=
  let c := fun S : Finset N =>
    (∏ i ∈ S, ∏ k ∈ S with i < k, pair P Q i k) * ∏ i ∈ S, u i
  let p := slopes (P - Q)
  let q := slopes (P⁻¹ - Q⁻¹)
  let f := fun v : N → ℂ => ∑ S : Finset N,
    (∏ i ∈ S, ∏ k ∈ S with i < k, pair P Q i k) * ∏ i ∈ S, v i
  (∑ S, c S) * (∑ S, c S * (p S * q S)) - (∑ S, c S * p S) * (∑ S, c S * q S) =
    (∑ S, c S)^2 - f (fun i => u i * (Q i / P i)) * f (fun i => u i * (P i / Q i))

theorem extend (P Q : N → ℂ) (h : ∀ i j, P i - Q j ≠ 0)
    (reg : ∀ u, (base P Q u).det ≠ 0 → Eqn P Q u) (u : N → ℂ) : Eqn P Q u := by
  let w := fun z : ℂ => fun i => z * u i
  let c := fun (v : N → ℂ) (S : Finset N) =>
    (∏ i ∈ S, ∏ k ∈ S with i < k, pair P Q i k) * ∏ i ∈ S, v i
  let f := fun v => ∑ S, c v S
  let p := slopes (P - Q)
  let q := slopes (P⁻¹ - Q⁻¹)
  let L := fun z => f (w z) * (∑ S, c (w z) S * (p S * q S)) -
    (∑ S, c (w z) S * p S) * (∑ S, c (w z) S * q S)
  let R := fun z => f (w z)^2 -
    f (fun i => w z i * (Q i / P i)) * f (fun i => w z i * (P i / Q i))
  have an (x : ℂ) (S : Finset N) (v : ℂ → N → ℂ)
      (hv : ∀ i, AnalyticAt ℂ (fun z => v z i) x) :
      AnalyticAt ℂ (fun z => c (v z) S) x := by
    unfold c
    exact analyticAt_const.mul (Finset.analyticAt_fun_prod S (f := fun i z => v z i)
      (fun i _ => hv i))
  have aw (x : ℂ) (S : Finset N) : AnalyticAt ℂ (fun z => c (w z) S) x :=
    an x S w (fun _ => by unfold w; fun_prop)
  have af (x : ℂ) : AnalyticAt ℂ (fun z => f (w z)) x :=
    Finset.analyticAt_fun_sum _ (fun S _ => aw x S)
  have am (x : ℂ) (r : Finset N → ℂ) :
      AnalyticAt ℂ (fun z => ∑ S, c (w z) S * r S) x := by
    refine Finset.analyticAt_fun_sum _ fun S _ => ?_
    exact (aw x S).mul analyticAt_const
  have ag (x : ℂ) (v : N → ℂ) :
      AnalyticAt ℂ (fun z => f (fun i => w z i * v i)) x := by
    unfold f
    refine Finset.analyticAt_fun_sum _ fun S _ => ?_
    exact an x S (fun z i => w z i * v i) (fun _ => by unfold w; fun_prop)
  have al : AnalyticOnNhd ℂ L Set.univ := fun x _ =>
    ((af x).mul (am x (fun S => p S * q S))).sub ((am x p).mul (am x q))
  have ar : AnalyticOnNhd ℂ R Set.univ := fun x _ =>
    ((af x).pow 2).sub ((ag x (fun i => Q i / P i)).mul (ag x (fun i => P i / Q i)))
  have d (z : ℂ) : (base P Q (w z)).det = f (w z) := expansion P Q h (w z)
  have ne : f (w 0) ≠ 0 := by
    rw [← d, show w 0 = 0 by ext i; simp [w]]
    simp [base]
  have e : L =ᶠ[𝓝 0] R := by
    filter_upwards [(af 0).continuousAt.eventually_ne ne] with z hz
    exact reg (w z) (by rw [d]; exact hz)
  have eq : Eqn P Q (w 1) := congrFun (al.eq_of_eventuallyEq ar e) 1
  rwa [show w 1 = u by ext i; simp [w]] at eq

end Toda.Cauchy
