module

public import TodaProof.WeakZero
public import TodaProof.Primitive
public import TodaProof.Classes

/-! A weak eigenfunction with continuous inhomogeneity has a classical
representative. First take one primitive, then bootstrap the equation. -/
@[expose] public section
noncomputable section
namespace Toda.WeakDomain
open Filter MeasureTheory Toda.Domain Toda.Spectrum

variable {f g h : ℝ → ℂ}

private theorem replace_rhs (w : Weak f g) (e : g =ᵐ[volume] h) : Weak f h := by
  intro φ hc hd
  rw [w φ hc hd]
  congr 1
  exact integral_congr_ae (e.mul EventuallyEq.rfl)

theorem antiderivative (w : Weak f g) (lf : MemLp f 2 volume) (lg : LocallyIntegrable g volume) :
    ∃ c : ℂ, f =ᵐ[volume] fun x => (∫ t in (0:ℝ)..x, g t) + c := by
  obtain ⟨con,p⟩ := primitive lg
  have a := lf.locallyIntegrable (by norm_num)
  have s := subtract a lg con.locallyIntegrable lg w p
  rw [sub_self] at s
  obtain ⟨c,hc⟩ := constant (a.sub con.locallyIntegrable) s
  refine ⟨c, ?_⟩
  filter_upwards [hc] with x hx
  rw [Pi.sub_apply] at hx
  exact (sub_eq_iff_eq_add'.mp hx)

theorem regular (w : Weak f g) (lf : MemLp f 2 volume)
    (e : g =ᵐ[volume] h) (ch : Continuous h) :
    ∃ F, f =ᵐ[volume] F ∧ ∀ x, HasDerivAt F (h x) x := by
  obtain ⟨c,hc⟩ := antiderivative (replace_rhs w e) lf ch.locallyIntegrable
  refine ⟨_,hc,fun x => ?_⟩
  exact (intervalIntegral.integral_hasDerivAt_right (ch.intervalIntegrable 0 x)
    ch.aestronglyMeasurable.stronglyMeasurableAtFilter ch.continuousAt).add_const c

variable {ι : Type*} [Fintype ι] {V : ℝ → ι → ι → ℂ} {z : ℂ}

/-- Weak data and the equation for one step of a generalized eigenvector. -/
theorem upgrade (pot : Potential V) {u v w r : FieldVec ι}
    (a : ∀ i, H2 (u i) (v i) (w i)) (cr : ∀ i, Continuous (r i))
    (eq : ∀ i, ∀ᵐ x, w i x = applyV V u i x - z * u i x - r i x) :
    ∃ f ∈ admissible ι, (∀ i, u i =ᵐ[volume] f i) ∧ op V z f = r := by
  have c (i : ι) : ∃ F, u i =ᵐ[volume] F ∧ Continuous F := by
    have lg := (a i).first.locallyIntegrable (by norm_num)
    obtain ⟨b,hb⟩ := antiderivative (a i).weak_first (a i).zero lg
    exact ⟨_,hb,(primitive lg).1.add continuous_const⟩
  choose F hF cf using c
  let H : FieldVec ι := fun i x => applyV V F i x - z * F i x - r i x
  have ch (i : ι) : Continuous (H i) :=
    ((continuous_finsetSum _ (fun j _ => (pot.cont i j).mul (cf j))).sub
      (continuous_const.mul (cf i))).sub (cr i)
  have hw (i : ι) : w i =ᵐ[volume] H i := by
    filter_upwards [eq i, ae_all_iff.mpr hF] with x hx hh
    simp only [hx, H, applyV, hh]
  choose G hG dg using fun i => regular (a i).weak_second (a i).first (hw i) (ch i)
  have cg (i : ι) : Continuous (G i) :=
    continuous_iff_continuousAt.mpr fun x => (dg i x).continuousAt
  have df (i : ι) (x : ℝ) : HasDerivAt (F i) (G i x) x := by
    obtain ⟨f,hf,df⟩ := regular (a i).weak_first (a i).zero (hG i) (cg i)
    have cc : Continuous f := continuous_iff_continuousAt.mpr fun y => (df y).continuousAt
    rw [Measure.eq_of_ae_eq ((hF i).symm.trans hf) (cf i) cc]
    exact df x
  have f1 (i) : deriv (F i) = G i := funext fun x => (df i x).deriv
  have f2 (i) : deriv (G i) = H i := funext fun x => (dg i x).deriv
  refine ⟨F, ⟨?_, fun i => (a i).zero.ae_eq (hF i)⟩, hF, ?_⟩
  · intro i
    rw [f1, f2]
    exact ⟨fun x => (df i x).differentiableAt, fun x => (dg i x).differentiableAt, ch i⟩
  · funext i x
    rw [op, f1, f2]
    exact sub_sub_cancel _ _

end Toda.WeakDomain
