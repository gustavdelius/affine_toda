module

public import TodaMatrices.BoundaryFusion

/-! Cyclic-vector proof of spin-1 uniqueness. The last coordinate of
the image of the highest-weight vector determines the entire map. -/

@[expose] public section
namespace Toda.Boundary
variable {F : Type*} [Field F] {r y s t : F}

def middle (F : Type*) [Field F] : Triplet F := (0,1,0)
def bottom (F : Type*) [Field F] : Triplet F := (0,0,1)

/-- Nonzero coefficients used for cyclicity and for the three corner entries. -/
structure Regular (r y : F) : Prop where
  root : r ≠ 0
  spectral : y ≠ 0
  spin : r + (r⁻¹)^3 ≠ 0
  left : detFactor (y/r) ≠ 0
  center : detFactor y ≠ 0
  right : detFactor (y*r) ≠ 0

private theorem corner_ne (h : Regular r y) (s t : F) :
    (fused r y s t (top F)).2.2 ≠ 0 := by
  have he : r^2 * ((y/r)^2 - ((y*r)⁻¹)^2) = detFactor y := by
    unfold detFactor
    field_simp [h.root, h.spectral]
  rw [fusion_corner, he]
  exact mul_ne_zero (mul_ne_zero h.left h.center) h.right

theorem fusion_ne (h : Regular r y) (s t : F) : fused r y s t ≠ 0 := by
  intro he
  apply corner_ne h s t
  rw [he]
  rfl

private theorem cyclic (h : Regular r y)
    {L : Triplet F →ₗ[F] Triplet F} (hL : spinSolves r y s t L) (hz : L (top F) = 0) :
    L = 0 := by
  have hm : L (middle F) = 0 := by
    have he := hL.1 (top F)
    have ht : spin₁ r y t (top F) = (t*r^4) • top F + (r*y⁻¹) • middle F := by
      simp [spin₁, top, middle, smul_eq_mul]
    rw [ht, map_add, map_smul, map_smul, hz, smul_zero, zero_add] at he
    have hn := mul_ne_zero h.root (inv_ne_zero h.spectral)
    apply (smul_eq_zero_iff_right hn).mp
    rw [he]
    simp [spin₁]
  have hb : L (bottom F) = 0 := by
    have he := hL.1 (middle F)
    have ht : spin₁ r y t (middle F) =
        (y*(r^3+r⁻¹)) • top F + t • middle F + ((r+(r⁻¹)^3)*y⁻¹) • bottom F := by
      simp [spin₁, top, middle, bottom, smul_eq_mul]
    simp only [ht, map_add, map_smul, hz, hm, smul_zero, zero_add] at he
    have hn := mul_ne_zero h.spin (inv_ne_zero h.spectral)
    apply (smul_eq_zero_iff_right hn).mp
    rw [he]
    simp [spin₁]
  apply LinearMap.ext
  intro v
  have hv : v = v.1 • top F + v.2.1 • middle F + v.2.2 • bottom F := by
    simp [top, middle, bottom, smul_eq_mul]
  conv_lhs => rw [hv]
  simp [hz, hm, hb]

set_option maxHeartbeats 1800000 in
theorem corner_injective (h : Regular r y) {L : Triplet F →ₗ[F] Triplet F}
    (hL : spinSolves r y s t L) (hz : (L (top F)).2.2 = 0) : L = 0 := by
  have heq : (r*y⁻¹) • spin₀ r y s (top F) + (y/r * (t*r^4)) • top F =
      (y/r) • spin₁ r y t (top F) + (r*y⁻¹ * (s*(r⁻¹)^4)) • top F := by
    simp [spin₁, spin₀, flipTriple, top, smul_eq_mul]
    ring_nf
    simp
  have he := congrArg L heq
  simp only [map_add, map_smul, hL.1, hL.2] at he
  have hm := congrArg (fun v : Triplet F => v.2.2) he
  simp [spin₁, spin₀, flipTriple, smul_eq_mul, hz] at hm
  have hm' : (L (top F)).2.1 = 0 := by
    have hr := h.root
    have hy := h.spectral
    have hn := mul_ne_zero (mul_ne_zero h.spin hr) h.left
    apply (mul_eq_zero.mp (show (r+(r⁻¹)^3)*r*detFactor (y/r)*(L (top F)).2.1 = 0 by
      unfold detFactor
      field_simp at hm ⊢
      linear_combination -hm)).resolve_left hn
  have ha := congrArg (fun v : Triplet F => v.2.1) he
  simp [spin₁, spin₀, flipTriple, smul_eq_mul, hz, hm'] at ha
  have ha' : (L (top F)).1 = 0 := by
    have hr := h.root
    have hy := h.spectral
    apply (mul_eq_zero.mp (show detFactor y * (L (top F)).1 = 0 by
      unfold detFactor
      field_simp at ha ⊢
      linear_combination -ha)).resolve_left h.center
  exact cyclic h hL (Prod.ext ha' (Prod.ext hm' hz))

private theorem closed {L N : Triplet F →ₗ[F] Triplet F}
    (hL : spinSolves r y s t L) (hN : spinSolves r y s t N) (a : F) :
    spinSolves r y s t (L - a • N) := by
  constructor
  · intro v
    simp only [LinearMap.sub_apply, LinearMap.smul_apply, hL.1, hN.1]
    simp [spin₁, smul_eq_mul]
    ring_nf
    simp
  · intro v
    simp only [LinearMap.sub_apply, LinearMap.smul_apply, hL.2, hN.2]
    simp [spin₀, spin₁, flipTriple, smul_eq_mul]
    ring_nf
    simp

theorem boundary_fusion (h : Regular r y) {L : Triplet F →ₗ[F] Triplet F}
    (hL : spinSolves r y s t L) : ∃ a : F, L = a • fused r y s t := by
  let a := (L (top F)).2.2 / (fused r y s t (top F)).2.2
  refine ⟨a, sub_eq_zero.mp (corner_injective h
    (closed hL (fusion_intertwines h.root h.spectral s t) a) ?_)⟩
  simp [a, smul_eq_mul, corner_ne h s t]

end Toda.Boundary
