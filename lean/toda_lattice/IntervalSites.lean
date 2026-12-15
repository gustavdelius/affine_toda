import GreenLimit
import FreeContinuity
open Real Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Transfer Toda.Cylinder.Mode
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L t : ℝ} {l : ℕ}

def clockTime (x : Point 1) : ℝ := AddCircle.equivIoc 1 0 x.1

theorem clock_coe (x : Point 1) : (clockTime x : AddCircle (1:ℝ)) = x.1 :=
  AddCircle.coe_equivIoc

theorem clock_pos (x : Point 1) : 0 < clockTime x := (AddCircle.equivIoc 1 0 x.1).property.1

theorem ae_clock (L t : ℝ) (l : ℕ) :
    ∀ᵐ x ∂area 1 L l, ∀ j, clockTime (x j) < 1 ∧ clockTime (x j) ≠ t := by
  have ha (a : ℝ) : ∀ᵐ x ∂cylinder 1 L, x.1 ≠ (a : AddCircle (1:ℝ)) :=
    Measure.quasiMeasurePreserving_fst.ae (Measure.ae_ne _ _)
  have he : ∀ᵐ x ∂cylinder 1 L, clockTime x < 1 ∧ clockTime x ≠ t := by
    filter_upwards [ha 1,ha t] with x h1 h2
    have hn (a : ℝ) (h : x.1 ≠ (a : AddCircle (1:ℝ))) : clockTime x ≠ a :=
      fun e => h ((clock_coe x).symm.trans (congrArg _ e))
    have hu : clockTime x ≤ 1 := by
      simpa only [clockTime,zero_add] using (AddCircle.equivIoc 1 0 x.1).property.2
    exact ⟨hu.lt_of_ne (hn 1 h1),hn t h2⟩
  exact ae_all_iff.mpr fun j => (Measure.tendsto_eval_ae_ae
    (μ := fun _ : Fin l => cylinder 1 L) (i := j)).eventually he

namespace Schedule
variable (b : Schedule L)

def atSite (x : Point 1) (i : ℕ) : Site (b.t i) (b.w i) := ((b.rows Unit).m i).locate x

theorem space_limit (x : Point 1) (hx : interiorPoint L x) :
    Tendsto (fun i => coord (b.atSite x i).2 * dt (b.t i)) atTop (𝓝 x.2) :=
  (lookup_limit (fun i => dt_pos (b.t i)) (b.rows Unit).period b.space
    (b.rows Unit).small x hx).snd_nhds

theorem clock_limit (x : Point 1) (hx : interiorPoint L x) (hu : clockTime x < 1) :
    Tendsto (fun i => ((b.atSite x i).1.val:ℝ) * dt (b.t i)) atTop (𝓝 (clockTime x)) := by
  have hc := covers (fun i => dt_pos (b.t i)) (b.rows Unit).period b.space (b.rows Unit).small
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  filter_upwards [hc x hx,(b.rows Unit).small.eventually (gt_mem_nhds hε),
    (b.rows Unit).small.eventually (gt_mem_nhds (sub_pos.mpr hu))] with i hi ha hb
  change dt (b.t i) < ε at ha
  change dt (b.t i) < 1 - clockTime x at hb
  have hp := dt_pos (b.t i)
  have he : rep 1 (dt (b.t i)) x.1 = clockTime x := by
    have hm : clockTime x ∈ Set.Ioc (-dt (b.t i)/2) (-dt (b.t i)/2+1) :=
      ⟨by linarith [clock_pos x],by linarith⟩
    rw [← clock_coe x,rep,AddCircle.equivIoc_coe_eq hm]
  have hh : rep 1 (dt (b.t i)) x.1 ∈ bin (dt (b.t i)) (-dt (b.t i)/2) (b.atSite x i).1 :=
    hi.1
  rw [he] at hh
  rw [Real.dist_eq,abs_lt]
  constructor <;> linarith [hh.1,hh.2]

end Schedule
end Toda.Cylinder.Sine
