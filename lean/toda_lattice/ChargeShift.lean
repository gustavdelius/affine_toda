import CoherentTests
open Real MeasureTheory Toda.Transfer
open scoped BoundedContinuousFunction RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
variable {D : Type} [Fintype D]

def vertexFn (q : Field D) : Field D →ᵇ ℂ :=
  BoundedContinuousFunction.mkOfBound ⟨vertex q,continuous_vertex q⟩ 2 (fun x y => by
    rw [dist_eq_norm]
    exact (norm_sub_le (vertex q x) (vertex q y)).trans (by simp only [norm_vertex]; norm_num))

variable {W : ℕ} {R : Type} [Fintype R] [DecidableEq R]

def shift (q : Row W R) : Field (Index W R) :=
  times (fun j => (√(stiff j))⁻¹) (B W R q)

theorem shift_freq (q : Row W R) (v : Field (Index W R)) :
    freqVec (v + shift q) = freqVec v + B W R q := by
  ext j
  change √(stiff j) * (v j + (√(stiff j))⁻¹ * B W R q j) =
    √(stiff j) * v j + B W R q j
  rw [mul_add,mul_inv_cancel_left₀ (sqrt_pos.mpr (stiff_pos j)).ne']

def insertCharge (q : Row W R) := multiply (rowLaw W R) (vertexFn q)

theorem shift_packet (q : Row W R) (v : Field (Index W R)) :
    insertCharge q (packet (freqVec v)) = packet (freqVec (v + shift q)) := by
  rw [shift_freq]
  apply Lp.ext
  filter_upwards [multiply_ae (vertexFn q) (packet (freqVec v)),
    packet_ae (freqVec v),packet_ae (freqVec v + B W R q)] with x ha hb hc
  change multiply (rowLaw W R) (vertexFn q) (packet (freqVec v)) x = _
  rw [ha,hb,hc,raw,raw,vertex_add]
  have he : vertex (B W R q) (B W R x) = vertex q x := by
    rw [vertex,vertex,LinearIsometryEquiv.inner_map_map]
  rw [he,show vertexFn q x = vertex q x from rfl]
  ring

theorem shift_coherent (q : Row W R) (v : Field (Index W R)) (c : ℝ) :
    insertCharge q (coherent c v) =
      (exp (-⟪v,shift q⟫ - ‖shift q‖^2/2):ℂ) • coherent c (v + shift q) := by
  rw [coherent,map_smul,shift_packet,coherent,smul_smul,← Complex.ofReal_mul,
    ← mul_div_assoc,← exp_add]
  have he : -⟪v,shift q⟫ - ‖shift q‖^2/2 + ‖v + shift q‖^2/2 = ‖v‖^2/2 := by
    rw [norm_add_sq_real]
    ring
  rw [he]

end Toda.Cylinder.Sine
