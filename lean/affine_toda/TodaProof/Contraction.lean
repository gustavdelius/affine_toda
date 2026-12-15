module

public import TodaProof.Estimate
public import TodaProof.Bound
public import TodaProof.Uniqueness
public import TodaProof.LeftControl

/-! The incoming dimension bound without asymptotic integration.
For a sufficiently negative b the closed-channel values at b determine the
whole solution. Threshold and open channels use two forward estimates. -/
@[expose] public section
noncomputable section
namespace Toda.Control
open Filter Topology Toda.Domain Toda.Spectrum

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ} {k : ι → ℂ}

abbrev Closed (k : ι → ℂ) := {i // 0 < (k i).re}

theorem determining (pot : Potential V) (a : Exponential V z k) (hk : ∀ i, 0 ≤ (k i).re) :
    ∃ b : ℝ, ∀ f ∈ twice ι, f ∈ square ι leftMeasure → op V z f = 0 →
      (∀ i : Closed k, f i.val b = 0) → f = 0 := by
  obtain ⟨C,d,b,hC,hd,hb,smallness,row⟩ := small a
  refine ⟨b, ?_⟩
  intro f hf hl eq zero
  obtain ⟨lim,B,hB,bound⟩ := left_mode_decay pot hf hl eq
  let s := insert (0 : ℝ) {r : ℝ | ∃ i x, x ≤ b ∧ r = ‖f i x‖}
  have ub : BddAbove s := by
    refine ⟨B, ?_⟩
    rintro r (rfl | ⟨i,x,hx,rfl⟩)
    · exact hB
    · exact bound x (hx.trans hb) i
  let M := sSup s
  have hm : 0 ≤ M := le_csSup ub (Set.mem_insert _ _)
  have mx (x : ℝ) (hx : x ≤ b) (i : ι) : ‖f i x‖ ≤ M :=
    le_csSup ub (Or.inr ⟨i,x,hx,rfl⟩)
  have improve : M ≤ M * (C / d / d * Real.exp (d*b)) := by
    refine csSup_le ⟨0, Set.mem_insert _ _⟩ ?_
    rintro r (rfl | ⟨i,x,hx,rfl⟩)
    · exact mul_nonneg hm (mul_nonneg (div_nonneg (div_nonneg hC hd.le) hd.le)
        (Real.exp_pos _).le)
    · rw [← mul_assoc, ← mul_div_assoc, ← mul_div_assoc]
      exact second (mul_nonneg hm hC) hd (hf i).1 (hf i).2.1
        (fun y hy => forcing eq hm (mx y hy) i (row y hy i)) (hk i)
        (fun hi => zero ⟨i,hi⟩) (lim i).1 (lim i).2 x hx
  have nonpos : M ≤ 0 := by
    by_contra! hp
    exact (not_lt_of_ge improve) (mul_lt_of_lt_one_right hp smallness)
  exact unique pot hf eq (b := b) fun x hx i =>
    norm_le_zero_iff.mp ((mx x hx i).trans nonpos)

theorem incoming_bound (pot : Potential V) (a : Exponential V z k) (hk : ∀ i, 0 ≤ (k i).re) :
    LeftBound V z (Fintype.card (Closed k)) := by
  obtain ⟨b,hb⟩ := determining pot a hk
  intro K adm
  let E : K →ₗ[ℂ] (Closed k → ℂ) :=
    { toFun := fun u i => u.val i.val b
      map_add' := fun _ _ => rfl
      map_smul' := fun _ _ => rfl }
  have inj : Function.Injective E := by
    apply (injective_iff_map_eq_zero E).mpr
    intro u hu
    obtain ⟨hf,hl,eq⟩ := adm u.val u.property
    exact Subtype.ext (hb _ hf hl eq (fun i => congrFun hu i))
  have fin := FiniteDimensional.of_injective E inj
  exact ⟨fin, (LinearMap.finrank_le_finrank_of_injective inj).trans_eq
    (Module.finrank_fintype_fun_eq_card ℂ)⟩

end Toda.Control
