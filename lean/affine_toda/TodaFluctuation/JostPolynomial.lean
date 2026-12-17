module

public import TodaFluctuation.JostEntry
public import Mathlib.Algebra.MvPolynomial.Eval

/-! Hypothesis H in terms of ordinary multivariate polynomial quotients.
The substitutions need not have distinct or commensurable frequencies. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Filter Topology Complex

variable {I ι : Type*}

def evaluate (μ : I → ℝ) (ξ : I → ℂ) (p : MvPolynomial I ℂ) (x : ℝ) : ℂ :=
  MvPolynomial.eval (fun i => exp (μ i*(x:ℂ) + ξ i)) p

theorem polynomial (μ : I → ℝ) (ξ : I → ℂ) (p : MvPolynomial I ℂ) :
    Poly (evaluate μ ξ p) := by
  unfold evaluate
  induction p using MvPolynomial.induction_on with
  | C a => simpa only [MvPolynomial.eval_C] using constant a
  | add p q hp hq =>
    simpa only [map_add] using add hp hq
  | mul_X p i hp =>
    simpa only [map_mul,MvPolynomial.eval_X] using mul hp (basic (μ i) (ξ i))

theorem of_polynomials {u : Wronskian.Wave ι} {κ A : ℂ} {a : ι → ℂ}
    (μ : I → ℝ) (ξ : I → ℂ) (p q : ι → MvPolynomial I ℂ)
    (regular : ∀ i, ∀ᶠ x in atTop, evaluate μ ξ (q i) x ≠ 0)
    (wave : ∀ i, ∀ᶠ x in atTop, u.f i x =
      exp (κ*x) * (evaluate μ ξ (p i) x / evaluate μ ξ (q i) x))
    (lim : ∀ i, Tendsto (fun x => evaluate μ ξ (p i) x / evaluate μ ξ (q i) x)
      atTop (𝓝 (A * a i))) : Form u κ A a := by
  have eq (i : ι) : (fun x : ℝ => exp (-(κ*x))*u.f i x) =ᶠ[atTop]
      (fun x => evaluate μ ξ (p i) x / evaluate μ ξ (q i) x) := by
    filter_upwards [wave i] with x hx
    rw [hx,← mul_assoc,← exp_add,neg_add_cancel,exp_zero,one_mul]
  exact ⟨fun i => (lim i).congr' (eq i).symm,fun i =>
    ⟨_,_,polynomial μ ξ (p i),polynomial μ ξ (q i),regular i,eq i⟩⟩

end Toda.Jost
