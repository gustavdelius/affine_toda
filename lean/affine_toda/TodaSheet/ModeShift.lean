module

public import TodaSheet.ModeUnique
public import TodaResolvent.RieszLocal

/-! Changing the spectral parameter in the graph and extending a bounded
free inverse analytically around a point of the physical sheet. -/
@[expose] public section
noncomputable section
namespace Toda.FreeMode
open Filter Topology MeasureTheory Toda.Domain Toda.WeakDomain Toda.Modal

theorem shift {ι : Type} [Fintype ι] (V : ℝ → ι → ι → ℂ) (z w : ℂ) (u r : State ι) :
    Graph V z u r ↔ Graph V w u (r - (w-z) • u) := by
  have same (f : FieldVec ι) (e : ∀ i, u i =ᵐ[volume] f i) (i : ι) :
      ∀ᵐ x, applyV V f i x - z * f i x - r i x =
        applyV V f i x - w * f i x - (r - (w-z) • u) i x := by
    filter_upwards [e i,Lp.coeFn_sub (r i) ((w-z) • u i),Lp.coeFn_smul (w-z) (u i)]
      with x a b c
    simp only [Pi.sub_apply,Pi.smul_apply,b,c,a,smul_eq_mul]
    ring
  constructor
  · rintro ⟨f,g,k,d,e,p⟩
    refine ⟨f,g,k,d,e,fun i => ?_⟩
    filter_upwards [p i,same f e i] with x h t using h.trans t
  · rintro ⟨f,g,k,d,e,p⟩
    refine ⟨f,g,k,d,e,fun i => ?_⟩
    filter_upwards [p i,same f e i] with x h t using h.trans t.symm

theorem local_free {h : ℕ} [NeZero h] {m : ℝ} {z : ℂ}
    {S : State (ZMod h) →L[ℂ] State (ZMod h)} (p : ∀ r, S r ∈ plane h)
    (e : ∀ u r, r ∈ plane h →
      (Graph (fun _ i j => Physical.free h m i j) z u r ↔ S r = u)) :
    ∃ R : ℂ → State (ZMod h) →L[ℂ] State (ZMod h),
      R z = S ∧ AnalyticAt ℂ R z ∧ (∀ w r, R w r ∈ plane h) ∧ ∀ᶠ w in 𝓝 z,
        ∀ u r, r ∈ plane h →
          (Graph (fun _ i j => Physical.free h m i j) w u r ↔ R w r = u) := by
  let B := fun w : ℂ => 1 - (w-z) • S
  have bz : B z = 1 := by
    change 1 - (z-z) • S = 1
    rw [sub_self,show (0:ℂ) • S = 0 from zero_smul ℂ S,sub_zero]
  have a : AnalyticAt ℂ B z :=
    (analyticAt_const (v := (1 : State (ZMod h) →L[ℂ] State (ZMod h)))).sub
      ((analyticAt_id.sub (analyticAt_const (v := z))).smul (analyticAt_const (v := S)))
  have t : IsUnit (B z) := by rw [bz]; exact isUnit_one
  have b : AnalyticAt ℂ Ring.inverse (B z) := analyticAt_inverse t.unit
  refine ⟨fun w => S * Ring.inverse (B w),by
    change S * Ring.inverse (B z) = S
    rw [bz,Ring.inverse_one,mul_one],
    (analyticAt_const (v := S)).mul (b.comp a),fun w r => p (Ring.inverse (B w) r),?_⟩
  filter_upwards [a.continuousAt.eventually (Units.isOpen.mem_nhds t)] with w hw
  intro u r hr
  let y := Ring.inverse (B w) r
  have q : y - (w-z) • S y = r :=
    congrArg (fun P : State (ZMod h) →L[ℂ] State (ZMod h) => P r) (Ring.mul_inverse_cancel _ hw)
  have hy : y ∈ plane h := by
    rw [sub_eq_iff_eq_add.mp q]
    exact (plane h).add_mem hr ((plane h).smul_mem _ (p _))
  have g := (shift _ z w (S y) y).mp ((e _ _ hy).mpr rfl)
  rw [q] at g
  change _ ↔ S y = u
  constructor
  · exact fun h => sub_eq_zero.mp (free_unique (diff g h))
  · exact fun h => h ▸ g

end Toda.FreeMode
