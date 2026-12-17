import TimeSamples
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer

variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {A : ℕ → H →L[ℂ] H} {q : ℕ → ℕ}

structure TightRows (A : ℕ → H →L[ℂ] H) (q : ℕ → ℕ) : Prop where
  grow : Tendsto q atTop atTop
  zero : FreeZero A q
  bound : ∃ C : ℝ, ∀ i k : ℕ, ‖A i ^ k‖ ≤ Real.exp (C * (k * dt (q i)))
  smooth : ∀ (f k : ℕ → ℕ) (t : ℝ), Tendsto f atTop atTop → (∀ j, 0 < k j) → 0 < t →
    Tendsto (fun j => (k j:ℝ)*dt (q (f j))) atTop (𝓝 t) →
    Collective (fun j => A (f j) ^ k j)

namespace TightRows
variable (b : TightRows A q)
include b

theorem select {g : ℕ → ℕ} (hg : Tendsto g atTop atTop)
    {t : ℝ} {p : ℕ → PositiveRat} (hp : ∀ n, ((p n).val:ℝ) < t)
    {d z : ℕ → H} (hz : ∀ n, Tendsto
      (fun j => (A (g j) ^ sample q (p n).val (g j)) (d n)) atTop (𝓝 (z n)))
    {k : ℕ → ℕ} (hk : Tendsto (fun j => (k j:ℝ)*dt (q (g j))) atTop (𝓝 t)) :
    ∃ f l : ℕ → ℕ, Tendsto f atTop atTop ∧ (∀ n, l n ≤ k (f n)) ∧
      (∀ n, dist ((p n).val:ℝ) ((l n:ℝ)*dt (q (g (f n)))) < dt n) ∧
      ∀ n, dist ((A (g (f n)) ^ l n) (d n)) (z n) < dt n := by
  have h (n) : ∃ j, n ≤ j ∧ sample q (p n).val (g j) ≤ k j ∧
      dist ((p n).val:ℝ) (↑(sample q (p n).val (g j))*dt (q (g j))) < dt n ∧
      dist ((A (g j) ^ sample q (p n).val (g j)) (d n)) (z n) < dt n := by
    have ht := (sample_time b.grow
      (by exact_mod_cast (p n).property : 0 < ((p n).val:ℝ))).comp hg
    obtain ⟨j,hj,hjk,ha,hd⟩ := ((eventually_ge_atTop n).and
      ((ht.eventually_lt hk (hp n)).and
        ((ht.eventually (Metric.ball_mem_nhds _ (dt_pos n))).and
          ((hz n).eventually (Metric.ball_mem_nhds _ (dt_pos n)))))).exists
    refine ⟨j,hj,?_,by rw [dist_comm]; exact ha,hd⟩
    have hl : (sample q (p n).val (g j):ℝ) < k j :=
      lt_of_mul_lt_mul_right hjk (dt_pos _).le
    exact_mod_cast hl.le
  choose f hf hle ha hd using h
  exact ⟨f,fun n => sample q (p n).val (g (f n)),tendsto_atTop_mono hf tendsto_id,hle,ha,hd⟩

theorem identify {g : ℕ → ℕ} (hg : Tendsto g atTop atTop)
    {t : ℝ} {p : ℕ → PositiveRat} (hp : ∀ n, ((p n).val:ℝ) < t)
    (ht : Tendsto (fun n => ((p n).val:ℝ)) atTop (𝓝 t))
    {d z : ℕ → H} {x y : H} (hd : Tendsto d atTop (𝓝 x))
    (hz : ∀ n, Tendsto (fun j => (A (g j) ^ sample q (p n).val (g j)) (d n)) atTop (𝓝 (z n)))
    {k : ℕ → ℕ} (hk : Tendsto (fun j => (k j:ℝ)*dt (q (g j))) atTop (𝓝 t))
    (hy : Tendsto (fun j => (A (g j)^k j) x) atTop (𝓝 y)) : Tendsto z atTop (𝓝 y) := by
  obtain ⟨f,l,hf,hle,ha,he⟩ := b.select hg hp hz hk
  have h0 : Tendsto dt atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  have hl : Tendsto (fun n => (l n:ℝ) * dt (q (g (f n)))) atTop (𝓝 t) :=
    ht.congr_dist (squeeze_zero (fun _ => dist_nonneg) (fun n => (ha n).le) h0)
  let r := fun n => k (f n) - l n
  have hr : Tendsto (fun n => (r n:ℝ)*dt (q (g (f n)))) atTop (𝓝 0) := by
    simpa only [r,Nat.cast_sub (hle _),sub_mul,Function.comp_apply,sub_self] using
      (hk.comp hf).sub hl
  have ht' := b.zero (g ∘ f) r (fun _ => x) x (hg.comp hf) hr tendsto_const_nhds
  obtain ⟨C,hC⟩ := b.bound
  have hc := (Real.continuous_exp.tendsto _).comp (hl.const_mul C)
  have hu := hc.mul (ht'.sub hd).norm
  rw [sub_self,norm_zero,mul_zero] at hu
  have hv : Tendsto (fun n => (A (g (f n)) ^ l n) (d n)) atTop (𝓝 y) := by
    apply (hy.comp hf).congr_dist
    refine squeeze_zero (fun _ => dist_nonneg) (fun n => ?_) hu
    simp only [Function.comp_apply,dist_eq_norm]
    have hh : A (g (f n)) ^ k (f n) = A (g (f n)) ^ l n * A (g (f n)) ^ r n := by
      rw [← pow_add,show l n + r n = k (f n) from Nat.add_sub_of_le (hle n)]
    rw [hh,mul_apply_eq_comp,← map_sub]
    exact ((A (g (f n)) ^ l n).le_opNorm _).trans
      (mul_le_mul_of_nonneg_right (hC _ _) (norm_nonneg _))
  exact hv.congr_dist (squeeze_zero (fun _ => dist_nonneg) (fun n => (he n).le) h0)

end TightRows
end Toda.Transfer
