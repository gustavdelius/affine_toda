module

public import TodaMatrices.Boundary

/-! Part VII boundary fusion in principal gradation. Coordinates are
(++,+−,−+,−−). We clear the highest-weight denominator of the braid. -/

@[expose] public section
namespace Toda.Boundary
variable {F : Type*} [Field F]
abbrev PairSpace (F : Type*) := F × F × F × F
abbrev Triplet (F : Type*) := F × F × F

/-- The action of 1 ⊗ K. -/
def act (X : Two F) : PairSpace F →ₗ[F] PairSpace F where
  toFun v := (X 0 0*v.1 + X 0 1*v.2.1, X 1 0*v.1 + X 1 1*v.2.1,
    X 0 0*v.2.2.1 + X 0 1*v.2.2.2, X 1 0*v.2.2.1 + X 1 1*v.2.2.2)
  map_add' v w := by simp [mul_add]; ring_nf; simp
  map_smul' c v := by simp [smul_eq_mul]; ring_nf; simp

def braid (q x z : F) : PairSpace F →ₗ[F] PairSpace F where
  toFun v := ((q^2*x^2 - z^2)*v.1,
    (q^2-1)*x*z*v.2.1 + q*(x^2-z^2)*v.2.2.1,
    q*(x^2-z^2)*v.2.1 + (q^2-1)*x*z*v.2.2.1, (q^2*x^2 - z^2)*v.2.2.2)
  map_add' v w := by simp [mul_add]; ring_nf; simp
  map_smul' c v := by simp [smul_eq_mul]; ring_nf; simp

def flipPair (v : PairSpace F) : PairSpace F := (v.2.2.2, v.2.2.1, v.2.1, v.1)

def tensor₁ (q x z e : F) (v : PairSpace F) : PairSpace F :=
  (e*q^2*v.1 + q*z*v.2.1 + x*v.2.2.1,
   q*z⁻¹*v.1 + e*v.2.1 + x*v.2.2.2,
   x⁻¹*v.1 + e*v.2.2.1 + q⁻¹*z*v.2.2.2,
   x⁻¹*v.2.1 + q⁻¹*z⁻¹*v.2.2.1 + e*(q⁻¹)^2*v.2.2.2)

def tensor₀ (q x z e : F) (v : PairSpace F) : PairSpace F :=
  flipPair (tensor₁ q x z e (flipPair v))

def fusedPair (q x z s t : F) : PairSpace F →ₗ[F] PairSpace F :=
  (act (reflection q x s t)).comp ((braid q x z⁻¹).comp (act (reflection q z s t)))

variable {q x z r y : F}

set_option maxHeartbeats 1800000 in
theorem braid_tensor (hq : q ≠ 0) (hx : x ≠ 0) (hz : z ≠ 0) (e : F) (v : PairSpace F) :
    braid q x z (tensor₁ q x z e v) = tensor₁ q z x e (braid q x z v) := by
  simp [braid, tensor₁]
  field_simp
  ring_nf
  simp

set_option maxHeartbeats 1800000 in
theorem act_tensor (hq : q ≠ 0) (hx : x ≠ 0) (hz : z ≠ 0) (s t : F) (v : PairSpace F) :
    act (reflection q z s t) (tensor₁ q x z t v) =
      tensor₁ q x z⁻¹ t (act (reflection q z s t) v) := by
  simp [act, tensor₁, reflection, two, entry, detFactor]
  field_simp
  ring_nf
  simp

theorem fused_pair_one (hq : q ≠ 0) (hx : x ≠ 0) (hz : z ≠ 0)
    (s t : F) (v : PairSpace F) :
    fusedPair q x z s t (tensor₁ q x z t v) =
      tensor₁ q z⁻¹ x⁻¹ t (fusedPair q x z s t v) := by
  simp only [fusedPair, LinearMap.comp_apply, act_tensor hq hx hz, braid_tensor hq hx (inv_ne_zero hz),
    act_tensor hq (inv_ne_zero hz) hx]

private theorem flip_fused (q x z s t : F) (v : PairSpace F) :
    fusedPair q x z s t (flipPair v) = flipPair (fusedPair q x z t s v) := by
  have a (u i j : F) (w : PairSpace F) :
      act (reflection q u i j) (flipPair w) = flipPair (act (reflection q u j i) w) := by
    simp [act, reflection, two, flipPair, add_comm]
  have b (w : PairSpace F) :
      braid q x z⁻¹ (flipPair w) = flipPair (braid q x z⁻¹ w) := by
    simp [braid, flipPair, add_comm]
  simp only [fusedPair, LinearMap.comp_apply, a, b]

theorem fused_pair_zero (hq : q ≠ 0) (hx : x ≠ 0) (hz : z ≠ 0)
    (s t : F) (v : PairSpace F) :
    fusedPair q x z s t (tensor₀ q x z s v) =
      tensor₀ q z⁻¹ x⁻¹ s (fusedPair q x z s t v) := by
  rw [tensor₀, flip_fused, fused_pair_one hq hx hz, flip_fused, tensor₀]

/-- At x=y/r, z=y*r, q=r² the middle tensor coordinates coincide.
Use the basis ++, (+−)+(−+), −−. -/
def embed : Triplet F →ₗ[F] PairSpace F where
  toFun v := (v.1, v.2.1, v.2.1, v.2.2)
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

def project : PairSpace F →ₗ[F] Triplet F where
  toFun v := (v.1, v.2.1, v.2.2.2)
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

def spin₁ (r y e : F) (v : Triplet F) : Triplet F :=
  (e*r^4*v.1 + y*(r^3+r⁻¹)*v.2.1,
    r*y⁻¹*v.1 + e*v.2.1 + y/r*v.2.2,
    (r+(r⁻¹)^3)*y⁻¹*v.2.1 + e*(r⁻¹)^4*v.2.2)

def flipTriple (v : Triplet F) : Triplet F := (v.2.2, v.2.1, v.1)
def spin₀ (r y e : F) (v : Triplet F) := flipTriple (spin₁ r y e (flipTriple v))

theorem embed_one (hr : r ≠ 0) (hy : y ≠ 0) (e : F) (v : Triplet F) :
    embed (spin₁ r y e v) = tensor₁ (r^2) (y/r) (y*r) e (embed v) := by
  simp [embed, tensor₁, spin₁]
  field_simp
  ring_nf
  simp

theorem embed_zero (hr : r ≠ 0) (hy : y ≠ 0) (e : F) (v : Triplet F) :
    embed (spin₀ r y e v) = tensor₀ (r^2) (y/r) (y*r) e (embed v) :=
  congrArg flipPair (embed_one hr hy e (flipTriple v))

def fused (r y s t : F) : Triplet F →ₗ[F] Triplet F :=
  project.comp ((fusedPair (r^2) (y/r) (y*r) s t).comp embed)

set_option maxHeartbeats 6000000 in
theorem fusion_image (hr : r ≠ 0) (hy : y ≠ 0) (s t : F) (v : Triplet F) :
    embed (fused r y s t v) = fusedPair (r^2) (y/r) (y*r) s t (embed v) := by
  simp [embed, project, fused, fusedPair, braid, act, reflection, detFactor, entry, two]
  field_simp
  ring

def spinSolves (r y s t : F) (L : Triplet F →ₗ[F] Triplet F) : Prop :=
  (∀ v, L (spin₁ r y t v) = spin₁ r y⁻¹ t (L v)) ∧
  (∀ v, L (spin₀ r y s v) = spin₀ r y⁻¹ s (L v))

theorem fusion_intertwines (hr : r ≠ 0) (hy : y ≠ 0) (s t : F) :
    spinSolves r y s t (fused r y s t) := by
  have hinj : Function.Injective (embed (F := F)) := by
    intro a b h
    exact congrArg project h
  have a : (y*r)⁻¹ = y⁻¹/r := by rw [mul_inv, div_eq_mul_inv]
  have b : (y/r)⁻¹ = y⁻¹*r := by rw [div_eq_mul_inv, mul_inv, inv_inv]
  constructor
  · intro v
    apply hinj
    rw [fusion_image hr hy, embed_one hr hy,
      fused_pair_one (pow_ne_zero 2 hr) (div_ne_zero hy hr) (mul_ne_zero hy hr),
      embed_one hr (inv_ne_zero hy), fusion_image hr hy, a, b]
  · intro v
    apply hinj
    rw [fusion_image hr hy, embed_zero hr hy,
      fused_pair_zero (pow_ne_zero 2 hr) (div_ne_zero hy hr) (mul_ne_zero hy hr),
      embed_zero hr (inv_ne_zero hy), fusion_image hr hy, a, b]

def top (F : Type*) [Field F] : Triplet F := (1,0,0)

theorem fusion_corner (r y s t : F) :
    (fused r y s t (top F)).2.2 =
      detFactor (y/r) * (r^2 * ((y/r)^2 - ((y*r)⁻¹)^2)) * detFactor (y*r) := by
  simp [top, embed, project, fused, fusedPair, braid, act, reflection, two]
  ring

/-- Change of basis from eq-spin-j, where F has unit subdiagonal and
E has [2] on the superdiagonal, to the triplet coordinates used above. -/
def rescale (r : F) (v : Triplet F) : Triplet F :=
  (v.1, r⁻¹*v.2.1, (r^2+(r⁻¹)^2)*v.2.2)

def book₁ (q y e : F) (v : Triplet F) : Triplet F :=
  (e*q^2*v.1 + y*(q+q⁻¹)*v.2.1,
    q*y⁻¹*v.1 + e*v.2.1 + y*(q+q⁻¹)*v.2.2,
    q⁻¹*y⁻¹*v.2.1 + e*(q⁻¹)^2*v.2.2)

def book₀ (q y e : F) (v : Triplet F) : Triplet F :=
  (e*(q⁻¹)^2*v.1 + q⁻¹*y⁻¹*(q+q⁻¹)*v.2.1,
    y*v.1 + e*v.2.1 + q*y⁻¹*(q+q⁻¹)*v.2.2,
    y*v.2.1 + e*q^2*v.2.2)

theorem spin_basis (hr : r ≠ 0) (hy : y ≠ 0) (e : F) (v : Triplet F) :
    rescale r (book₁ (r^2) y e v) = spin₁ r y e (rescale r v) ∧
    rescale r (book₀ (r^2) y e v) = spin₀ r y e (rescale r v) := by
  constructor <;> simp [rescale, book₁, book₀, spin₀, spin₁, flipTriple]
  all_goals
    field_simp
    try ring_nf
    simp

end Toda.Boundary
