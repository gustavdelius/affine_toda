import SignedLimit
import PositiveTrace
import AbsKernel
open Filter Topology MeasureTheory Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open Toda.Transfer Real
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]

theorem trace_control (m : Mesh P L) (g : GasData J R 0) :
    ‖rowStep m g‖^(m.T+1) ≤ (tr (rowStep m (balancedGas g) ^ (m.T+1))).re := by
  let ν := rowLaw m.W R
  let b := halfRow m (balancedGas g)
  let F := b.pair ν
  have hb : b.bar = b := by
    have h : b.bar.f = b.f := by
      funext x
      change starRingEnd ℂ ((halfRow m (balancedGas g)).f x) = (halfRow m (balancedGas g)).f x
      rw [split_row,Complex.conj_ofReal]
    exact (show ∀ e f : Factor (Site 0 m.W × R), e.f = f.f → e = f by
      rintro ⟨a,_,_⟩ ⟨c,_,_⟩ he
      change a = c at he
      subst c; rfl) _ _ h
  have he (p) : F.v p = F.u p := by
    change b.bar.wave ν p = b.wave ν p
    rw [hb]
  have hsc : TopologicalSpace.SeparableSpace (Slice ν) := by
    have := slice_countable ν
    infer_instance
  let z := fun i : Site 0 m.W => m.fugacity (balancedGas g) (0,i.2)
  have hz : ∀ i j, 0 ≤ z i j := fun i => wick_nonneg _ _
    (fun _ => (balancedGas g).nonneg) (0,i.2)
  obtain ⟨ρ,hr,hs,hv,_⟩ := (transfer_vacuum m.W m.pos (n := fun _ => 1)
    (fun _ => zero_le_one) hz (balancedGas g).charge).2.2
  have hn : ‖rowStep m g‖ ≤ ‖F.op‖ :=
    abs_op (ν := ν) (halfRow m g) b (split_row m g)
  exact (pow_le_pow_left₀ (norm_nonneg _) hn _).trans (F.gram_trace he m.T hr hs hv)

def freeTrace (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :=
  (tr (transferStep m.W R (freeHalf _) ^ (m.T+1))).re

theorem freeTrace_spec (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :
    0 < freeTrace m R ∧
    tr (transferStep m.W R (freeHalf _) ^ (m.T+1)) = (freeTrace m R : ℂ) := by
  obtain ⟨c,hc,he,_⟩ := trace_factor (W := m.W) m.T m.a
    (n := fun _ : Unit => 1) (fun _ => zero_le_one)
    (z := fun _ _ => 0) (fun _ _ => le_rfl) (fun _ => (0:Field R))
  unfold freeTrace
  rw [he,Complex.ofReal_re]
  exact ⟨hc,rfl⟩

def scaleFactor (m : Mesh P L) (g : GasData J R 0) :=
  Real.exp (∑ j, m.activities g j) / freeTrace m R

theorem scale_pos (m : Mesh P L) (g : GasData J R 0) : 0 < scaleFactor m g :=
  div_pos (Real.exp_pos _) (freeTrace_spec m R).1

theorem scaled_trace (m : Mesh P L) (g : GasData J R 0) :
    scaleFactor m g * (tr (rowStep m g ^ (m.T+1))).re = latticeXi m g Fin.elim0 := by
  have h := thermal_eq m g
  unfold thermal at h
  rw [(freeTrace_spec m R).2,← mul_div_assoc,mul_comm,div_eq_mul_inv,mul_assoc,
    ← div_eq_mul_inv,← Complex.ofReal_div] at h
  simpa only [scaleFactor, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero, mul_comm] using congrArg Complex.re h

theorem norm_gas (m : Mesh P L) (g : GasData J R 0) :
    scaleFactor m g * ‖rowStep m g‖^(m.T+1) ≤ latticeXi m (balancedGas g) Fin.elim0 := by
  rw [← scaled_trace]
  have he : scaleFactor m (balancedGas g) = scaleFactor m g := by
    unfold scaleFactor
    rw [split_sum]
  rw [he]
  exact mul_le_mul_of_nonneg_left (trace_control m g) (scale_pos m g).le

end Toda.OS
