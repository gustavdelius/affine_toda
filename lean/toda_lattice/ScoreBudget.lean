import CloseGain
open Finset Equiv Toda.Cylinder Toda.Cylinder.Mode Toda.NN
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {N M T W m : ℕ} {a D l t e : ℝ} {x : Labels N M → Site T W}
    {u b : Labels N M → ℝ}

def residual (a l : ℝ) (m : ℕ) (x : Labels N M → Site T W) (u : Labels N M → ℝ)
    (p : Perm (Fin N)) (i : Labels N M) :=
  score a l m x p i - min (score a l m x p i) (u i)

theorem residual_nonneg (p : Perm (Fin N)) (i : Labels N M) :
    0 ≤ residual a l m x u p i := sub_nonneg.mpr (min_le_left _ _)

theorem residual_pair (ha : 0 < a) (hr : Labels N M → ℝ) (hl : ∀ i, hr i ≤ l)
    (p : Perm (Fin N)) (m : ℕ) (x : Labels N M → Site T W)
    (i j : Labels N M) (h : before p j i) :
    pairScale a (hr i) (x i) (x j) ≤
      residual a l m x (fun k => selfLog a l (hr k)) p i := by
  by_cases hp : 0 < pairScale a (hr i) (x i) (x j)
  · apply le_sub_iff_add_le'.mpr
    exact (add_le_add_left (min_le_right _ _) _).trans
      ((pair_active ha (hl i) m _ _ hp).trans (score_lead _ _ _ _ p i j h))
  exact (le_of_not_gt hp).trans (residual_nonneg p i)

theorem average_sub {A : Type} [Fintype A] (f g : A → ℝ) :
    average (fun p => f p - g p) = average f - average g := by
  rw [average,sum_sub_distrib,sub_div]; rfl

def totalScore (a l : ℝ) (m : ℕ) (x : Labels N M → Site T W) (p : Perm (Fin N)) :=
  ∑ i : Fin N, score a l m x p (.inl i)

theorem score_budget (ha : 0 < a) (hc : inflation m*l ≤ D) (hs : Spaced a D x)
    (ht : 0 ≤ t) (he : 0 ≤ e) (hu : ∀ i, Close a l m x i (u i))
    (hb : ∀ i, b (.inl i) ≤ t * ((m:ℝ)/(m+1))) (hf : ∀ j, b (.inr j) ≤ e*m) :
    (∑ i, b i*u i) + t * average (fun p => ∑ i, residual a l m x u p i) ≤
      (t+M*e) * average (totalScore a l m x) := by
  let A := average (totalScore a l m x)
  have h1 (i : Fin N) : b (.inl i)*u (.inl i) +
      t * average (fun p => residual a l m x u p (.inl i)) ≤
      t * average (fun p => score a l m x p (.inl i)) := by
    unfold residual
    rw [average_sub]
    linarith [mul_le_mul_of_nonneg_right (hb i) (hu (.inl i)).1,
      mul_le_mul_of_nonneg_left (moving_gain i (hu (.inl i))) ht]
  have h2 (j : Fin M) : b (.inr j)*u (.inr j) +
      t * average (fun p => residual a l m x u p (.inr j)) ≤ e*A := by
    have hh : m*u (.inr j) ≤ A := (average_const _).symm.le.trans
      (average_mono (fixed_gain ha hc hs j (hu (.inr j))))
    simp only [residual,score_fixed,min_eq_left (hu (.inr j)).1, sub_self,average_const,mul_zero,add_zero]
    linarith [mul_le_mul_of_nonneg_right (hf j) (hu (.inr j)).1,mul_le_mul_of_nonneg_left hh he]
  rw [average_sum univ (residual a l m x u),mul_sum,← sum_add_distrib,Fintype.sum_sum_type]
  refine (add_le_add (sum_le_sum fun i _ => h1 i) (sum_le_sum fun j _ => h2 j)).trans_eq ?_
  rw [← mul_sum,← average_sum univ (fun p i => score a l m x p (.inl i)),
    sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul]
  change t*A + _ = (t+M*e)*A
  ring

end Toda.Cluster
