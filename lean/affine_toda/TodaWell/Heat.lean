module

public import TodaWell.Action
public import TodaWell.Translate
public import TodaWell.Erf

@[expose] public section
noncomputable section
namespace Toda.Well
open Filter Topology Complex MeasureTheory Set Toda.Channel

variable {a c t M : ℝ} {z b : ℂ}

open Toda.Generation (CZero)

/-- The two scalar heat semigroups, shifted by the same constant energy. -/
def wellHeat (M : ℝ) (ha : 0 < a) : Flow := translate (M^2-a^2) (kink ha)
def freeHeat (M a : ℝ) : Flow := translate (M^2-a^2) (flat a)

theorem well_flow (M : ℝ) (ha : 0 < a) :
    CZero (scalarGraph (fun x => M^2 + potential a x)) (wellHeat M ha) := by
  have p := translate_flow (kink_flow ha) (M^2-a^2)
  rw [show (fun x => a^2 + potential a x + (M^2-a^2)) = (fun x => M^2 + potential a x) by
    funext; ring] at p
  exact p

theorem free_flow (M a : ℝ) :
    CZero (scalarGraph (fun _ => M^2)) (freeHeat M a) := by
  have p := translate_flow (flat_flow a) (M^2-a^2)
  rw [show a^2 + (M^2-a^2) = M^2 by ring] at p
  exact p

theorem well_trace (M : ℝ) (ha : 0 < a) (ht : 0 < t) :
    Schatten.HasTrace (wellHeat M ha t - freeHeat M a t) ↑(Gauss.term M a t) := by
  have e := Sector.trace_smul (exp (-↑(M^2-a^2)*↑t)) (kink_trace ha ht)
  rw [smul_sub,smul_eq_mul] at e
  rw [Gauss.term,ofReal_mul,ofReal_exp,ofReal_mul,ofReal_neg,
    show -(t:ℂ)*↑(M^2-a^2) = -↑(M^2-a^2)*↑t by ring]
  exact e

theorem poschl_teller (M : ℝ) (ha : 0 < a) :
    ∃ U V : Flow, CZero (scalarGraph (fun x => M^2 + potential a x)) U ∧
      CZero (scalarGraph (fun _ => M^2)) V ∧
      ∀ t : ℝ, 0 < t → Schatten.HasTrace (U t - V t)
        ↑(Real.exp (-t*(M^2-a^2)) * Gauss.erf (a*Real.sqrt t)) :=
  ⟨_,_,well_flow M ha,free_flow M a,fun _ ht => well_trace M ha ht⟩

def relative (M a t : ℝ) : ℂ :=
  if h : 0 < a then Schatten.trace (wellHeat M h t - freeHeat M a t) else 0

theorem as_wells (hm : 0 < M) (C : Family M) (ht : 0 < t) :
    (↑(sumErf M t (level M C)) : ℂ) =
      ∑ w ∈ widths M (level M C), (order M (level M C) w : ℂ) * relative M (M*w) t := by
  rw [sumErf,ofReal_sum]
  refine Finset.sum_congr rfl fun w hw => ?_
  have hp := ((width_mem (level M C) hm (bounded_level C)).mp hw).1
  have q := mul_pos hm hp
  rw [relative,dite_eq_left q,(well_trace M q ht).value,Gauss.term,mul_assoc,
    show -t*M^2*(1-w^2) = -t*(M^2-(M*w)^2) by ring,ofReal_mul,ofReal_intCast]

end Toda.Well
