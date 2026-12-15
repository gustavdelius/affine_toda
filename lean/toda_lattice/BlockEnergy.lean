import ChargeBudget
open Real Finset Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster
variable {I J R : Type} [Fintype I] [DecidableEq I] [DecidableEq J] [Fintype R]
    {T W m : ℕ} {a p Q t : ℝ} {z : I → ℝ}

def block (f : I → J) (k : I) := univ.filter (fun j => f j = f k)

omit [DecidableEq I] in
theorem block_sum (f : I → J) (u v : I → ℝ) {B : ℝ} (hb : 0 ≤ B)
    (he : ∀ k, ∑ i ∈ block f k, u i ≤ ∑ i ∈ block f k, v i + B) :
    ∑ i, u i ≤ ∑ i, v i + Fintype.card I * B := by
  have h (i) (hi : i ∈ univ) : f i ∈ univ.image f := mem_image_of_mem f hi
  rw [← sum_fiberwise_of_maps_to h u,← sum_fiberwise_of_maps_to h v]
  have hc : (↑(univ.image f).card:ℝ) ≤ Fintype.card I := by exact_mod_cast
    (show (univ.image f).card ≤ Fintype.card I by simpa using card_image_le (s := univ) (f := f))
  refine le_trans ?_ (add_le_add_right (mul_le_mul_of_nonneg_right hc hb) _)
  rw [← nsmul_eq_mul, ← sum_const, ← sum_add_distrib]
  apply sum_le_sum
  intro j hj
  obtain ⟨i,_,rfl⟩ := mem_image.mp hj
  exact he i

theorem peers_eq (f : I → J) (i : I) : peers f i = (block f i).erase i := by
  ext j
  simp [block,peers]

theorem block_energy (x : I → Site T W) (q : I → Field R) (f : I → J) (r : J → ℝ)
    (hm : ∀ i, (block f i).card ≤ m) (ha : 0 < a) (hr : ∀ i, 0 ≤ r (f i))
    (hp : 0 ≤ p) (ht : 0 ≤ t) (hq : ∀ i, ‖q i‖ ≤ Q)
    (h : ∀ i, Subcritical (block f i) q p t)
    (hz : ∀ i, 0 ≤ z i) (he : ∀ i j, f i = f j → i ≠ j →
        pairScale a (r (f i)) (x i) (x j) ≤ max (z i) (z j)) :
    ∑ i, -(p/2) * (∑ j ∈ peers f i, ⟪q i,q j⟫ * pairProfile a (r (f i)) (x i) (x j)) ≤
      t * ∑ i, z i + Fintype.card I * loss m (p/(4*π)*Q^2) t (log 4) := by
  conv_rhs => rw [mul_sum]
  refine block_sum f _ _ (loss_nonneg _ (by positivity) ht (log_nonneg (by norm_num))) ?_
  intro k
  have hf (i) (hi : i ∈ block f k) : f i = f k := (mem_filter.mp hi).2
  conv_rhs => rw [← mul_sum]
  refine le_trans (le_of_eq ?_) (charge_bound x (hm k) ha (hr k) hp ht (fun i _ => hq i)
    (h k) (fun i _ => hz i) ?_)
  · apply sum_congr rfl
    intro i hi
    rw [peers_eq,show block f i = block f k by simp only [block,hf i hi],hf i hi]
  intro i hi j hj hij
  simpa only [hf i hi] using he i j ((hf i hi).trans (hf j hj).symm) hij

end Toda.Cluster
