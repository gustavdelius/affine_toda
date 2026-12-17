module

public import TodaResolvent.PaisBar

/-! Two dual coordinate maps preserve the bilinear Wronskian. For equally
many channels and physical components the charge pairing supplies both maps. -/
@[expose] public section
noncomputable section
namespace Toda.Pais
open Matrix Toda.Wronskian Toda.Jost

variable {C ι : Type*} [Fintype C] [Fintype ι] {κ : C → ℂ} {f g : C → Wave ι}
    {bar : Equiv.Perm C} {D : ℂ} {e : C → ι → ℂ} {A B : Matrix C ι ℂ}

def express (A : Matrix C ι ℂ) (u : Wave ι) : Wave C where
  f i x := (A *ᵥ fun j => u.f j x) i
  d i x := (A *ᵥ fun j => u.d j x) i

def Charged [DecidableEq C] (κ : C → ℂ) (bar : Equiv.Perm C) (e : C → ι → ℂ)
    (f g : C → Wave ι) (D : ℂ) : Prop :=
  Quadrature κ (fun c => express (Matrix.of fun i => e (bar i)) (f c))
    (fun c => express (Matrix.of e) (g (bar c))) D

variable [DecidableEq ι]

theorem dual_table (ab : Aᵀ * B = 1) (f g : C → Wave ι) (x : ℝ) :
    table (fun c => express A (f c)) (fun c => express B (g c)) x = table f g x := by
  have pair_eq (u v : ι → ℂ) : (A *ᵥ u) ⬝ᵥ (B *ᵥ v) = u ⬝ᵥ v := by
    rw [dotProduct_comm, ← dotProduct_transpose_mulVec, mulVec_mulVec, ab, one_mulVec]
  ext b c
  simp only [table, Matrix.of_apply, W, express, Finset.sum_sub_distrib]
  exact congrArg₂ (· - ·) (pair_eq (fun i => (f b).f i x) (fun i => (g c).d i x))
    (pair_eq (fun i => (f b).d i x) (fun i => (g c).f i x))

variable [DecidableEq C]

theorem jost_pais_basis (hk : ∀ c, 0 < (κ c).re) (ab : Aᵀ * B = 1)
    (h : Quadrature κ (fun c => express A (f c)) (fun c => express B (g (bar c))) D) :
    D = (table f g 0).det / (free κ bar).det := by
  rw [← dual_table ab f g 0]
  exact jost_pais_bar (bar := bar) (g := fun c => express B (g c)) hk h

theorem jost_pais_charge (hk : ∀ c, 0 < (κ c).re) (he : Charge e bar)
    (eq : Fintype.card C = Fintype.card ι) (h : Charged κ bar e f g D) :
    D = (table f g 0).det / (free κ bar).det := by
  have dual : (Matrix.of (fun i => e (bar i)))ᵀ * Matrix.of e = 1 := by
    apply (Matrix.mul_eq_one_comm_of_equiv (Fintype.equivOfCardEq eq)).mp
    ext b c
    unfold Charge at he
    simp [Matrix.mul_apply, he, Matrix.one_apply]
  exact jost_pais_basis (bar := bar) (g := g) (f := f) hk dual h

end Toda.Pais
