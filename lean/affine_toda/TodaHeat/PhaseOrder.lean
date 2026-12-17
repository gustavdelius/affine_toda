module

public import TodaHeat.PhaseRoot
public import TodaHeat.PhaseLevel
public import TodaFluctuation.CyclicOrder

/-! Compute the meromorphic order at every complex momentum. At the
threshold opposite orders cancel within the level. -/
@[expose] public section
noncomputable section
namespace Toda.Phase
open Filter Topology
open Toda.Classical (particleMass particle_positive)
open Toda.Cyclic (κ)
open Toda.CyclicLimit (Particle)
variable {h : ℕ} [NeZero h] {m M : ℝ} {a : ZMod h} {z : ℂ}

def order (m : ℝ) (a : ZMod h) (M : ℝ) (z : ℂ) : ℤ :=
  ∑ i ∈ channels h m M, jump (κ m a i.val) z

theorem order_eq (m : ℝ) (a : ZMod h) (M : ℝ) (z : ℂ) :
    meromorphicOrderAt (levelC m a M) z = ↑(order m a M z) := by
  have e (r : ℝ) : wellC r = line r / line (-r) := by
    funext k
    simp only [wellC,Pi.div_apply,line,Complex.ofReal_neg,sub_neg_eq_add]
  let c : ℤ →+ WithTop ℤ :=
    { toFun := fun n => ↑n, map_zero' := WithTop.coe_zero, map_add' := WithTop.coe_add }
  have u (r : ℝ) : MeromorphicAt (wellC r) z := by
    rw [e]
    exact (line_analytic _ _).meromorphicAt.div (line_analytic _ _).meromorphicAt
  rw [levelC_eq,meromorphicOrderAt_fun_prod
    (f := fun i : Particle h => wellC (κ m a i.val)) (fun i _ => u _)]
  change _ = c (∑ i ∈ channels h m M, jump (κ m a i.val) z)
  rw [map_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [e]
  exact quotient_order _ _

theorem order_neg (m : ℝ) (a : ZMod h) (M : ℝ) (z : ℂ) :
    order m a M (-z) = -order m a M z := by
  simp only [order,jump_neg,Finset.sum_neg_distrib]

theorem threshold (m : ℝ) (a : ZMod h) (M : ℝ) :
    meromorphicOrderAt (levelC m a M) 0 = 0 := by
  have e := order_neg m a M 0
  rw [neg_zero] at e
  rw [order_eq,show order m a M 0 = 0 by omega,WithTop.coe_zero]

theorem level_meromorphic (m : ℝ) (a : ZMod h) (M : ℝ) (z : ℂ) :
    MeromorphicAt (levelC m a M) z :=
  MeromorphicAt.fun_prod (s := channels h m M) (F := fun i : Particle h => Cyclic.transmission m a i.val)
    (fun i _ => Cyclic.meromorphic m a i.val z)

theorem threshold_analytic (m : ℝ) (a : ZMod h) (M : ℝ) :
    ∃ g : ℂ → ℂ, AnalyticAt ℂ g 0 ∧ g 0 ≠ 0 ∧ ∀ᶠ z in 𝓝[≠] 0, levelC m a M z = g z := by
  obtain ⟨g,hg,p,e⟩ := (meromorphicOrderAt_eq_int_iff (n := 0)
    (level_meromorphic m a M 0)).mp (threshold m a M)
  exact ⟨g,hg,p,by simpa only [zpow_zero,one_smul] using e⟩

theorem support (hm : 0 < m) (hz : order m a M z ≠ 0) :
    ∃ r : ℝ, z = point r ∧ |r| ≤ M ∧ 0 < M := by
  unfold order at hz
  obtain ⟨i,hi,hn⟩ := Finset.exists_ne_zero_of_sum_ne_zero hz
  have p : particleMass m i.val = M := (Finset.mem_filter.mp hi).2
  have v : 0 < M := p ▸ particle_positive i.property hm
  have b : |κ m a i.val| ≤ M :=
    abs_le_of_sq_le_sq (by rw [← p]; exact Heat.bound m a i.val) v.le
  by_cases e : z = point (κ m a i.val)
  · exact ⟨_,e,b,v⟩
  by_cases f : z = point (-κ m a i.val)
  · exact ⟨_,f,by rw [abs_neg]; exact b,v⟩
  simp [jump,e,f] at hn

theorem normalized_support (hm : 0 < m) (hz : meromorphicOrderAt (levelC m a M) z ≠ 0) :
    ∃ w : ℝ, z = point (M*w) ∧ |w| ≤ 1 ∧ 0 < M := by
  rw [order_eq,← WithTop.coe_zero,Ne,WithTop.coe_inj] at hz
  obtain ⟨r,e,b,v⟩ := support hm hz
  refine ⟨r/M,?_,?_,v⟩
  · rw [mul_div_cancel₀ _ v.ne',e]
  · rw [abs_div,abs_of_pos v,div_le_iff₀ v,one_mul]
    exact b

end Toda.Phase
