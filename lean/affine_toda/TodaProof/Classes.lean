module

public import TodaProof.Operator
public import Mathlib.MeasureTheory.Measure.OpenPos

/-! Continuous representatives of the chains embed linearly into the
finite product of scalar L² spaces. Thus independence persists after
passage to almost-everywhere equivalence classes. -/
@[expose] public section
noncomputable section
namespace Toda.Spectrum
open Toda.Domain MeasureTheory

abbrev admissible (ι : Type*) := twice ι ⊓ square ι volume

variable {ι : Type*}

def toClasses : admissible ι →ₗ[ℂ] (ι → Lp ℂ 2 (volume : Measure ℝ)) where
  toFun f i := (f.property.2 i).toLp (f.val i)
  map_add' f g := funext fun i => MemLp.toLp_add (f.property.2 i) (g.property.2 i)
  map_smul' c f := funext fun i => MemLp.toLp_const_smul c (f.property.2 i)

theorem classes_injective : Function.Injective (toClasses (ι := ι)) := by
  intro f g h
  apply Subtype.ext
  funext i
  have e := (MemLp.toLp_eq_toLp_iff (f.property.2 i) (g.property.2 i)).mp (congrFun h i)
  exact Measure.eq_of_ae_eq e (f.property.1 i).1.continuous (g.property.1 i).1.continuous

theorem in_classes {A : Type*} {v : A → FieldVec ι} (m : ∀ i, v i ∈ admissible ι)
    (h : LinearIndependent ℂ v) :
    LinearIndependent ℂ (fun i => toClasses (ι := ι) ⟨v i,m i⟩) := by
  have t : LinearIndependent ℂ (fun i => (⟨v i,m i⟩ : admissible ι)) :=
    LinearIndependent.of_comp (admissible ι).subtype h
  exact t.map' toClasses (LinearMap.ker_eq_bot.mpr classes_injective)

end Toda.Spectrum
