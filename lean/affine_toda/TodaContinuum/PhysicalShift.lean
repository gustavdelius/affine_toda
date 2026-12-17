module

public import TodaContinuum.PhysicalRoots

/-! A constant all-ones perturbation changes only the scalar channel.
All weak generalized nullspaces remain exactly the same. -/
@[expose] public section
noncomputable section
namespace Toda.Physical
open Filter Topology MeasureTheory Toda.Domain Toda.WeakDomain
variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z c : ℂ}

omit [Fintype ι] in
theorem shift_potential (p : Potential V) (w : ℂ) :
    Potential (fun x i j => V x i j + w) := by
  refine ⟨fun i j => (p.cont i j).add continuous_const,fun i j => ?_,fun i j => ?_⟩
  · exact ⟨_,(p.left i j).choose_spec.add_const w⟩
  · exact ⟨_,(p.right i j).choose_spec.add_const w⟩

theorem shift_graph {u v : State ι} (w : ℂ) (t : ∑ i, u i = 0) (g : Graph V z u v) :
    Graph (fun x i j => V x i j + w) z u v := by
  obtain ⟨f,d,r,st,rep,eq⟩ := g
  refine ⟨f,d,r,st,rep,fun i => ?_⟩
  have a := Lp.coeFn_fun_finsetSum Finset.univ u
  rw [t] at a
  filter_upwards [a,ae_all_iff.mpr rep,Lp.coeFn_zero ℂ 2 volume,eq i] with x hx e b g
  have k : ∑ j, f j x = 0 := by simpa only [b,Pi.zero_apply,e] using hx.symm
  simp only [g,applyV,add_mul,Finset.sum_add_distrib,← Finset.mul_sum,k,mul_zero,add_zero]

theorem shift_inclusion (p : Potential V) (col : ∀ j x, ∑ i, V x i j = c) (w : ℂ) :
    rootSpace V z ⊆ rootSpace (fun x i j => V x i j + w) z := by
  rintro u ⟨n,h⟩
  refine ⟨n,?_⟩
  induction n generalizing u with
  | zero => exact h
  | succ n ih =>
    have e := root_total (z := z) (u := u) p col ⟨n+1,h⟩
    obtain ⟨v,g,r⟩ := h
    exact ⟨v,shift_graph w e g,ih r⟩

theorem shift_roots (p : Potential V) (col : ∀ j x, ∑ i, V x i j = c) (w : ℂ) :
    rootSpace V z = rootSpace (fun x i j => V x i j + w) z := by
  apply Set.Subset.antisymm (shift_inclusion p col w)
  have r (j x) : ∑ i, (V x i j + w) = c + ∑ _i : ι, w := by
    rw [Finset.sum_add_distrib,col]
  simpa only [add_neg_cancel_right] using shift_inclusion (z := z) (shift_potential p w) r (-w)

end Toda.Physical
