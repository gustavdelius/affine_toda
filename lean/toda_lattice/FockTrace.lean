import FockNorm
import PositiveTrace
open Filter Topology Real MeasureTheory Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine

variable {W : ℕ} {R I J : Type} [Fintype R]

def partition (W : ℕ) (R : Type) [Fintype R] (k : ℕ) :=
  ∏ j : Index W R, (1 - r j ^ k)⁻¹

theorem partition_sum {k : ℕ} (hk : 0 < k) :
    HasSum (fun n : Index W R → ℕ => (value r n)^k) (partition W R k) := by
  have h (j : Index W R) := hasSum_geometric_of_lt_one
    (pow_nonneg (decay_pos j.1).le k) (pow_lt_one₀ (decay_pos j.1).le (decay_lt j.1) hk.ne')
  refine (occupation_sum (g := fun j n => (r j ^ k)^n)
    (a := fun j => (1-r j ^ k)⁻¹) h).congr_fun fun n => ?_
  rw [value,← Finset.prod_pow]
  exact Finset.prod_congr rfl fun _ _ => pow_right_comm _ _ _

theorem bessel_coord {v : J → Space I} (hv : Orthonormal ℂ v) (s : Finset J) (i : I) :
    ∑ j ∈ s, ‖v j i‖^2 ≤ 1 := by
  classical
  have h := hv.sum_inner_products_le (s := s) (lp.single 2 i (1 : ℂ))
  simpa [lp.inner_single_right,lp.norm_single (by norm_num : (0:ENNReal) < 2),
    RCLike.inner_apply] using h

variable [DecidableEq R]
namespace Model
variable {e : (Index W R → ℕ) ↪ I} (m : Model e)

theorem expectation (x : States W R) (k : ℕ) :
    HasSum (fun n => (m.ρ * value r n)^k * ‖m.embed x (e n)‖^2)
      (inner ℂ x ((K W R ^ k) x)).re := by
  rw [← m.embed.inner_map_map]
  have h := (lp.hasSum_inner (𝕜 := ℂ) (m.embed x) (m.embed ((K W R ^ k) x))).mapL Complex.reCLM
  have he := (e.injective.hasSum_iff (f := fun i =>
    (inner ℂ (m.embed x i) (m.embed ((K W R ^ k) x) i)).re) (by
      intro i hi
      rw [m.outside hi,inner_zero_left,Complex.zero_re])).mpr h
  refine he.congr_fun fun n => ?_
  simp only [Function.comp_apply,power,RCLike.inner_apply,mul_assoc]
  rw [mul_comm (m.embed x _),RCLike.conj_mul]
  change _ = ((((m.ρ * value r n)^k:ℝ):ℂ) * (‖m.embed x (e n)‖:ℂ)^2).re
  rw [← Complex.ofReal_pow,← Complex.ofReal_mul,Complex.ofReal_re]

theorem partial_trace {b : J → States W R} (hb : Orthonormal ℂ b) (s : Finset J)
    {k : ℕ} (hk : 0 < k) :
    ∑ j ∈ s, (inner ℂ (b j) ((K W R ^ k) (b j))).re ≤ m.ρ^k * partition W R k := by
  have h := hasSum_sum (s := s) (f := fun j n =>
    (m.ρ * value r n)^k * ‖m.embed (b j) (e n)‖^2)
    (a := fun j => (inner ℂ (b j) ((K W R ^ k) (b j))).re)
    (fun j _ => m.expectation (b j) k)
  refine hasSum_le ?_ h ((partition_sum hk).mul_left (m.ρ^k))
  intro n
  rw [← Finset.mul_sum,mul_pow]
  exact mul_le_of_le_one_right (mul_nonneg (pow_nonneg m.pos.le _)
    (pow_nonneg (weight_pos _).le _))
    (bessel_coord (m.embed.orthonormal_comp_iff.mpr hb) s (e n))

theorem trace_bound (T : ℕ) :
    (tr (K W R ^ (T+1))).re ≤ m.ρ^(T+1) * partition W R (T+1) := by
  let F := (freeHalf _).pair (rowLaw W R)
  have : TopologicalSpace.SeparableSpace (States W R) := by
    have := slice_countable (rowLaw W R)
    infer_instance
  let b := (exists_hilbertBasis ℂ (States W R)).choose_spec.choose
  have h : HasSum (fun j => inner ℂ (b j) ((K W R ^ (T+1)) (b j)))
      (tr (K W R ^ (T+1))) := by
    change HasSum (fun j => inner ℂ (b j) ((F.op ^ (T+1)) (b j))) (tr (F.op ^ (T+1)))
    rw [F.tr_power,pow_succ]
    exact F.diagonal b _
  exact le_of_tendsto (h.mapL Complex.reCLM) (Eventually.of_forall fun s =>
    m.partial_trace b.orthonormal s (Nat.succ_pos T))

end Model
end Toda.Cylinder.Sine
