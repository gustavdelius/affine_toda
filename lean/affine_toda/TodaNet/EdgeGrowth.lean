module

public import TodaNet.Seed

/-! The outgoing direction of each obstruction rules out any nonzero
globally admissible linear combination of the obstructions. -/
@[expose] public section
noncomputable section
namespace Toda.SimpleNet
open Filter Topology MeasureTheory Toda.Domain Toda.Spectrum Toda.WeakDomain Toda.Asymptotic Submodule

variable {C ι : Type*} [Fintype C] [Fintype ι] {V : ℝ → ι → ι → ℂ}
    {z : ℂ} {p : C → ℕ} {k t : C → ℂ} {e f : C → ι → ℂ}
    (d : ∀ c, Seed V z (p c) (k c) (t c) (e c) (f c))

theorem separates (hf : LinearIndependent ℂ f) (ht : ∀ c, 0 < (t c).re) :
    Disjoint (span ℂ (Set.range (fun c => (d c).v))) (admissible ι) := by
  rw [disjoint_def]
  intro x hx hr
  obtain ⟨a,rfl⟩ := (mem_span_range_iff_exists_fun ℂ).mp hx
  choose G b hb rem hg using fun c => (d c).outgoing
  have mem (i : ι) : MemLp ((∑ c, (a c * b c) • G c) i) 2 rightMeasure := by
    let v := fun c x => a c * ((d c).v i x - b c * G c i x)
    have hv : MemLp (fun x => ∑ c, v c x) 2 rightMeasure :=
      memLp_finsetSum Finset.univ (f := v) (fun c _ => (rem c i).const_mul _)
    have eq : (∑ c, (a c * b c) • G c) i =
        (∑ c, a c • (d c).v) i - (fun x => ∑ c, v c x) := by
      funext x
      simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Pi.sub_apply, v, mul_sub,
        Finset.sum_sub_distrib, sub_sub_cancel, mul_assoc]
    rw [eq]
    exact ((hr.2 i).mono_measure Measure.restrict_le_self).sub hv
  have zero (c : C) : a c = 0 := (mul_eq_zero.mp
    (right_independent (f := G) hf hg ht (fun j => a j * b j) mem c)).resolve_right (hb c)
  exact Finset.sum_eq_zero fun c _ => by rw [zero, zero_smul]

omit [Fintype C] in
theorem active (j : Σ c, Fin (p c)) (small : ∀ c, p c ≤ 1) : p j.1 = 1 :=
  Nat.le_antisymm (small _) (Nat.succ_le_of_lt (Nat.zero_le _ |>.trans_lt j.2.isLt))

omit [Fintype C] in
theorem unique (small : ∀ c, p c ≤ 1) : Function.Injective (fun j : Σ c, Fin (p c) => j.1) := by
  rintro ⟨i,r⟩ ⟨j,s⟩ h
  change i = j at h
  subst j
  have z (a : Fin (p i)) : a.val = 0 :=
    Nat.eq_zero_of_le_zero (Nat.le_of_lt_succ (a.isLt.trans_le (small i)))
  exact congrArg (Sigma.mk i) (Fin.ext ((z r).trans (z s).symm))

end Toda.SimpleNet
