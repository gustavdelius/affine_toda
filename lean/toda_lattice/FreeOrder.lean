import RadiusOrder
import Thermal
open Filter Topology MeasureTheory Toda.Transfer Real
open scoped ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer

variable {D J : Type} [Fintype D] [DecidableEq D] [Fintype J]

theorem bare_overlap {C : Matrix D D ℝ} (hC : C.PosSemidef) (p t : Field D) :
    inner ℂ (((Toda.Cylinder.freeHalf D).pair (free C)).v p)
      (((Toda.Cylinder.freeHalf D).pair (free C)).u t) =
      (boltzmann C (t-p) : ℂ) := by
  rw [← gaussian_vertex hC]
  change inner ℂ ((Toda.Cylinder.freeHalf D).bar.wave _ _) ((Toda.Cylinder.freeHalf D).wave _ _) = _
  rw [Factor.single]
  simp [Factor.plane,Toda.Cylinder.freeHalf,Factor.bar,vertex_diff]

theorem bare_positive {C : Matrix D D ℝ} (hC : C.PosSemidef) :
    ((Toda.Cylinder.freeHalf D).pair (free C)).positive := by
  intro p t
  rw [bare_overlap hC,Complex.ofReal_re,Complex.ofReal_im]
  exact ⟨rfl,(boltzmann_bounds hC _).1⟩

theorem overlap_bound {C : Matrix D D ℝ} (hC : C.PosSemidef)
    {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (p t : Field D) :
    Real.exp (-(∑ j, b j)) * ((Toda.Cylinder.freeHalf D).pair (free C)).k p t ≤
      ((half hb q).pair (free C)).k p t := by
  unfold Pair.k
  rw [bare_overlap hC,Complex.ofReal_re]
  change _ ≤ (inner ℂ ((half hb q).bar.wave (free C) p) ((half hb q).wave (free C) t)).re
  rw [overlap hC hb,Complex.ofReal_re,gas]
  apply mul_le_mul_of_nonneg_left _ (Real.exp_pos _).le
  rw [← coefficient_zero C b q (t-p)]
  exact (absolute_convergence hC hb q _).of_norm.le_tsum 0
    (fun i _ => (coefficient_bounds hC hb q _ i).1)

end Toda.Transfer

namespace Toda.OS
open Toda.NN Toda.Cylinder Toda.Cylinder.Mode
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]

def freeRow (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :=
  transferStep m.W R (freeHalf _)

def rowMass (m : Mesh P L) (g : GasData J R 0) :=
  ∑ j, activity m.a (fun _ => 1) (fun i : Site 0 m.W => m.fugacity g (0,i.2)) j

omit [DecidableEq R] in
theorem mass_time (m : Mesh P L) (g : GasData J R 0) :
    ∑ j, m.activities g j = (↑(m.T+1:ℕ):ℝ) * rowMass m g := by
  have he : m.fugacity g = fun i : Site m.T m.W => m.fugacity g (0,i.2) :=
    funext fun u => (row_activity m g u).symm
  have ht (f : Time 0 → ℝ) : ∑ t, f t = f 0 := Fin.sum_univ_one f
  unfold Mesh.activities
  rw [he]
  simp only [rowMass,activity,Fintype.sum_prod_type,ht,Finset.sum_const,Finset.card_univ,
    Fintype.card_fin,nsmul_eq_mul,Time,Site]

theorem comparison_free (m : Mesh P L) (g : GasData J R 0) :
    Real.exp (-rowMass m g) * (spectralRadius ℂ (freeRow m R)).toReal ≤
      (spectralRadius ℂ (rowStep m g)).toReal := by
  let ν := rowLaw m.W R
  let G := (freeHalf _).pair ν
  have hf := bare_positive (field_pos R 0 m.W).posSemidef
  have hc : G.positive := hf
  obtain ⟨s,hsp,hgs,hev,_⟩ := Pair.vacuum hc ((freeHalf _).k_cont ν) zero_lt_one
  let z := fun i : Site 0 m.W => m.fugacity g (0,i.2)
  have hz : ∀ i j, 0 ≤ z i j := fun i => wick_nonneg _ _ (fun _ => g.nonneg) (0,i.2)
  have hb := activity_nonneg m.a (n := fun _ => 1) (fun _ => zero_le_one) hz
  let q := atSites (Site 0 m.W) g.charge
  obtain ⟨r,hr,hfr,_,_⟩ := (transfer_vacuum m.W m.pos (n := fun _ => 1)
    (fun _ => zero_le_one) hz g.charge).2.2
  have hf' := positive_overlap (field_pos R 0 m.W).posSemidef hb q
  have hh := Pair.radius_compare hf' hc (Real.exp_pos _) (overlap_bound
    (field_pos R 0 m.W).posSemidef hb q) hr.le hfr hev
  rw [Complex.norm_real,Real.norm_eq_abs,abs_of_pos hsp] at hh
  change (spectralRadius ℂ (freeRow m R)) = _ at hgs
  change (spectralRadius ℂ (rowStep m g)) = _ at hfr
  rw [hgs,hfr,ENNReal.toReal_ofReal hsp.le,ENNReal.toReal_ofReal hr.le]
  exact hh

end Toda.OS
