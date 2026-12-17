module

public import Mathlib.Tactic.Module
public import Mathlib.Tactic.FieldSimp
public import Mathlib.LinearAlgebra.Dual.Lemmas
public import Mathlib.LinearAlgebra.Matrix.ConjTranspose

/-! A single edge and a missing edge, in the coproduct convention of Part VII.
All parameters act centrally through the algebra structure. -/

@[expose] public section
namespace Toda.Serre
variable {K A : Type*} [Field K] [Ring A] [Algebra K A]

/-- Simply laced quantum Serre polynomial. -/
def cubic (q : K) (x y : A) := x^2 * y - (q + q⁻¹) • (x * y * x) + y * x^2

/-- One Drinfeld–Jimbo node, with the two-sided Cartan inverse explicit. -/
structure Node (q : K) (A : Type*) [Ring A] [Algebra K A] where
  e : A
  f : A
  k : A
  ki : A
  invL : ki * k = 1
  invR : k * ki = 1
  ke : k * e = q^2 • (e * k)
  kf : k * f = (q⁻¹)^2 • (f * k)
  ef : e * f - f * e = (q - q⁻¹)⁻¹ • (k - ki)

variable {q : K} (i j : Node q A)

/-- Only the oriented positive and negative Serre relations are used. -/
structure Edge : Prop where
  kk : i.k * j.k = j.k * i.k
  ke : i.k * j.e = q⁻¹ • (j.e * i.k)
  ek : j.k * i.e = q⁻¹ • (i.e * j.k)
  kf : i.k * j.f = q • (j.f * i.k)
  fk : j.k * i.f = q • (i.f * j.k)
  ef : i.e * j.f = j.f * i.e
  fe : i.f * j.e = j.e * i.f
  ee : cubic q i.e j.e = 0
  ff : cubic q i.f j.f = 0

def phi (c : K) := c • (i.f * i.k)
def boundary (c s : K) := i.e + phi i c + s • i.k

private theorem swap {a b : A} {r : K} (h : a * b = r • (b * a)) (z : A) :
    a * (b * z) = r • (b * (a * z)) := by
  rw [← mul_assoc, h, smul_mul_assoc, mul_assoc]

private theorem swap₀ {a b : A} (h : a * b = b * a) (z : A) :
    a * (b * z) = b * (a * z) := by rw [← mul_assoc, h, mul_assoc]

theorem phi_e (c : K) :
    phi i c * i.e =
      q^2 • (i.e * phi i c - (c / (q - q⁻¹)) • (i.k * i.k - 1)) := by
  have h : i.f * i.e = i.e * i.f - (q - q⁻¹)⁻¹ • (i.k - i.ki) := by
    rw [← i.ef, sub_sub_cancel]
  unfold phi
  rw [smul_mul_assoc, mul_assoc, i.ke, mul_smul_comm, ← mul_assoc, h, sub_mul,
    smul_mul_assoc, sub_mul, i.invL, mul_assoc, mul_smul_comm]
  module

theorem k_phi (c : K) : i.k * phi i c = (q⁻¹)^2 • (phi i c * i.k) := by
  unfold phi
  rw [mul_smul_comm, swap i.kf, smul_mul_assoc, mul_assoc]
  module

private theorem reduce_fe (c : K) (z : A) :
    phi i c * (i.e * z) =
      q^2 • (i.e * (phi i c * z) - (c / (q - q⁻¹)) • (i.k * (i.k * z) - z)) := by
  rw [← mul_assoc, phi_e, smul_mul_assoc, sub_mul, smul_mul_assoc, sub_mul,
    one_mul, mul_assoc, mul_assoc]

private theorem e_part (h : Edge i j) (c : K) :
    phi i c * j.e = q⁻¹ • (j.e * phi i c) := by
  unfold phi
  rw [smul_mul_assoc, mul_assoc, h.ke, mul_smul_comm, swap₀ h.fe, mul_smul_comm]
  module

private theorem k_part (h : Edge i j) (c : K) :
    j.k * phi i c = q • (phi i c * j.k) := by
  unfold phi
  rw [mul_smul_comm, swap h.fk, ← h.kk, smul_mul_assoc, mul_assoc]
  module

private theorem f_part (h : Edge i j) (c : K) :
    i.k * phi j c = q • (phi j c * i.k) := by
  unfold phi
  rw [mul_smul_comm, swap h.kf, h.kk, smul_mul_assoc, mul_assoc]
  module

private theorem ef_part (h : Edge i j) (c : K) :
    phi j c * i.e = q⁻¹ • (i.e * phi j c) := by
  unfold phi
  rw [smul_mul_assoc, mul_assoc, h.ek, mul_smul_comm, swap₀ h.ef.symm, mul_smul_comm]
  module

set_option maxHeartbeats 3500000 in
theorem phi_serre (h : Edge i j) (hq : q ≠ 0) (c d : K) :
    cubic q (phi i c) (phi j d) = 0 := by
  calc
    _ = (c^2*d) • (cubic q i.f j.f * (i.k^2 * j.k)) := by
      simp only [cubic, phi, sq, add_mul, sub_mul, smul_mul_assoc, mul_smul_comm, mul_assoc,
        swap i.kf, swap h.kf, swap h.fk, swap₀ h.kk.symm, h.kk.symm]
      match_scalars <;> field_simp
    _ = 0 := by rw [h.ff, zero_mul, smul_zero]


private theorem den (hq : q ≠ 0) (hd : q - q⁻¹ ≠ 0) : -1 + q^2 ≠ 0 := by
  rw [show -1 + q^2 = (q - q⁻¹)*q by rw [sub_mul, inv_mul_cancel₀ hq]; ring]
  exact mul_ne_zero hd hq

set_option maxHeartbeats 3500000 in
theorem cubic_e (h : Edge i j) (hq : q ≠ 0) (hd : q - q⁻¹ ≠ 0) (c s : K) :
    cubic q (boundary i c s) j.e = (q*c) • j.e := by
  calc
    _ = cubic q i.e j.e + (q*c) • j.e := by
      simp only [cubic, boundary, sq, add_mul, mul_add, smul_mul_assoc, mul_smul_comm, mul_assoc,
        i.ke, k_phi i c, swap h.ke, h.ke,
        swap (e_part i j h c), e_part i j h c, phi_e, mul_sub, sub_mul,
        mul_one, one_mul]
      match_scalars <;> field_simp <;> ring_nf
      field_simp [den hq hd]
      ring
    _ = _ := by rw [h.ee, zero_add]

set_option maxHeartbeats 3500000 in
theorem cubic_phi (h : Edge i j) (hq : q ≠ 0) (hd : q - q⁻¹ ≠ 0) (c d s : K) :
    cubic q (boundary i c s) (phi j d) = (q*c) • phi j d := by
  calc
    _ = cubic q (phi i c) (phi j d) + (q*c) • phi j d := by
      simp only [cubic, boundary, sq, add_mul, mul_add, smul_mul_assoc, mul_smul_comm, mul_assoc,
        i.ke, k_phi i c, swap (f_part i j h d), f_part i j h d,
        swap (ef_part i j h d), ef_part i j h d, reduce_fe, phi_e, mul_sub, sub_mul,
        mul_one, one_mul]
      match_scalars <;> field_simp <;> ring_nf
      field_simp [den hq hd]
      ring
    _ = _ := by rw [phi_serre i j h hq c d, zero_add]

set_option maxHeartbeats 3500000 in
theorem cubic_k (h : Edge i j) (hq : q ≠ 0) (hd : q - q⁻¹ ≠ 0) (c s : K) :
    cubic q (boundary i c s) j.k = (q*c) • j.k +
      ((1-q)*(1-q⁻¹)*s^2 - q*c) • (i.k^2 * j.k) := by
  simp only [cubic, boundary, sq, add_mul, mul_add, smul_mul_assoc, mul_smul_comm, mul_assoc,
    i.ke, k_phi i c, swap₀ h.kk, h.kk,
    swap (k_part i j h c), k_part i j h c, swap h.ek, h.ek,
    reduce_fe, phi_e, mul_sub, sub_mul, mul_one, one_mul]
  match_scalars <;> field_simp <;> ring_nf
  all_goals
    field_simp [den hq hd]
    ring

private theorem cubic_split (q t : K) (x y z w : A) :
    cubic q x (y + z + t • w) = cubic q x y + cubic q x z + t • cubic q x w := by
  simp only [cubic, mul_add, add_mul, smul_mul_assoc, mul_smul_comm]
  module

def obstruction (q c s t : K) := t * ((1-q)*(1-q⁻¹)*s^2 - q*c)

/-- Book eq-serre-obstruction. The four parameters are unrestricted. -/
theorem serre_obstruction (h : Edge i j) (hq : q ≠ 0) (hd : q - q⁻¹ ≠ 0) (c d s t : K) :
    cubic q (boundary i c s) (boundary j d t) = (q*c) • boundary j d t +
      obstruction q c s t • (i.k^2 * j.k) := by
  unfold obstruction
  rw [show boundary j d t = j.e + phi j d + t • j.k from rfl, cubic_split, cubic_e i j h hq hd, cubic_phi i j h hq hd,
    cubic_k i j h hq hd]
  module

structure DisjointNodes : Prop where
  ee : Commute i.e j.e
  ef : Commute i.e j.f
  ek : Commute i.e j.k
  fe : Commute i.f j.e
  ff : Commute i.f j.f
  fk : Commute i.f j.k
  ke : Commute i.k j.e
  kf : Commute i.k j.f
  kk : Commute i.k j.k

theorem nonadjacent (h : DisjointNodes i j) (c d s t : K) :
    boundary i c s * boundary j d t = boundary j d t * boundary i c s := by
  simp only [boundary, phi, add_mul, mul_add, smul_mul_assoc, mul_smul_comm, mul_assoc,
    h.ee.eq, h.ek.eq, h.ke.eq, h.kk.eq,
    swap₀ h.ef.eq, swap₀ h.ff.eq, swap₀ h.fe.eq, swap₀ h.fk.eq, swap₀ h.kf.eq]
  module

theorem standard (h : Edge i j) (hq : q ≠ 0) (hd : q - q⁻¹ ≠ 0) (c d : K) :
    cubic q (boundary i c 0) (boundary j d 0) = (q*c) • boundary j d 0 := by
  rw [serre_obstruction i j h hq hd, obstruction, zero_mul, zero_smul, add_zero]

/-- A nonzero Cartan monomial cannot hide a nonzero coefficient. -/
theorem no_obstruction_iff [Nontrivial A] (h : Edge i j) (hq : q ≠ 0)
    (hd : q - q⁻¹ ≠ 0) (c d s t : K) :
    cubic q (boundary i c s) (boundary j d t) = (q*c) • boundary j d t ↔
      t = 0 ∨ (1-q)*(1-q⁻¹)*s^2 = q*c := by
  have hn : i.k^2 * j.k ≠ 0 := by
    intro he
    have hu : i.k^2 * j.k * j.ki * i.ki * i.ki = 1 := by
      rw [mul_assoc _ j.k j.ki, j.invR, mul_one, sq, mul_assoc i.k i.k i.ki, i.invR,
        mul_one, i.invR]
    rw [he, zero_mul, zero_mul, zero_mul] at hu
    exact zero_ne_one hu
  rw [serre_obstruction i j h hq hd, add_eq_left, smul_eq_zero, or_iff_left hn,
    obstruction, mul_eq_zero, sub_eq_zero]

/-- When the obstruction survives, every subalgebra containing the boundary
generators contains the offending Cartan monomial. -/
theorem cartan_mem (h : Edge i j) (hq : q ≠ 0) (hd : q - q⁻¹ ≠ 0)
    (c d s t : K) (hn : obstruction q c s t ≠ 0) (B : Subalgebra K A)
    (hi : boundary i c s ∈ B) (hj : boundary j d t ∈ B) :
    i.k^2 * j.k ∈ B := by
  have hm : cubic q (boundary i c s) (boundary j d t) ∈ B :=
    B.add_mem (B.sub_mem (B.mul_mem (B.pow_mem hi 2) hj)
      (B.smul_mem (B.mul_mem (B.mul_mem hi hj) hi) (q+q⁻¹))) (B.mul_mem hj (B.pow_mem hi 2))
  rw [serre_obstruction i j h hq hd] at hm
  have ho := B.sub_mem hm (B.smul_mem hj (q*c))
  rw [add_sub_cancel_left] at ho
  have hu := B.smul_mem ho (obstruction q c s t)⁻¹
  rw [inv_smul_smul₀ hn] at hu
  exact hu

theorem onsager_iff [Nontrivial A] (h : Edge i j) (hq : q ≠ 0)
    (hd : q - q⁻¹ ≠ 0) (s t : K) :
    cubic q (boundary i q⁻¹ s) (boundary j q⁻¹ t) = boundary j q⁻¹ t ↔
      t = 0 ∨ (1-q)*(1-q⁻¹)*s^2 = 1 := by
  simpa only [mul_inv_cancel₀ hq, one_smul] using
    no_obstruction_iff i j h hq hd q⁻¹ q⁻¹ s t

/-- Propagation along a connected diagram. A directed edge goes from the
second node in the relation to the first, so its source controls the target.
The same scalar argument applies to one-dimensional modules. -/
theorem connected_criterion {I : Type*} (R : I → I → Prop)
    (conn : ∀ a b, Relation.ReflTransGen R a b)
    (incoming : ∀ b, ∃ a, R a b) (D : K) (s : I → K) :
    (∀ a b, R a b → s a = 0 ∨ D * s b ^ 2 = 1) ↔
    (∀ a, s a = 0) ∨ (∀ b, D * s b ^ 2 = 1) := by
  constructor
  · intro he
    by_cases hz : ∀ a, s a = 0
    · exact Or.inl hz
    right
    obtain ⟨a, ha⟩ := not_forall.mp hz
    have hn (b : I) : s b ≠ 0 := by
      induction conn a b with
      | refl => exact ha
      | tail _ hab ih =>
        have ht := (he _ _ hab).resolve_left ih
        intro h0
        rw [h0, zero_pow (by decide : (2 : ℕ) ≠ 0), mul_zero] at ht
        exact zero_ne_one ht
    intro b
    obtain ⟨u, hu⟩ := incoming b
    exact (he u b hu).resolve_left (hn u)
  · rintro (hz | hd) a b _
    · exact Or.inl (hz a)
    · exact Or.inr (hd b)

/-- The obstruction vanishes on the entire connected diagram precisely
on the two normalized branches (consequence 2 of prp-serre-obstruction). -/
theorem connected_onsager [Nontrivial A] (hq : q ≠ 0) (hd : q - q⁻¹ ≠ 0)
    {I : Type*} (R : I → I → Prop) (conn : ∀ a b, Relation.ReflTransGen R a b)
    (incoming : ∀ b, ∃ a, R a b) (g : I → Node q A)
    (edges : ∀ a b, R a b → Edge (g b) (g a)) (s : I → K) :
    (∀ a b, R a b →
      cubic q (boundary (g b) q⁻¹ (s b)) (boundary (g a) q⁻¹ (s a)) =
        boundary (g a) q⁻¹ (s a)) ↔
    (∀ a, s a = 0) ∨ (∀ b, (1-q)*(1-q⁻¹) * s b ^ 2 = 1) := by
  rw [← connected_criterion R conn incoming]
  exact forall_congr' fun a => forall_congr' fun b => forall_congr' fun h =>
    onsager_iff _ _ (edges a b h) hq hd _ _

/-- Part (i) of prp-one-dim-modules. A character of any algebra with
the normalized cubic relations can only take the two stated patterns of
generator values. This direction needs no presentation theorem. -/
theorem character_values (hq : q ≠ 0)
    {I : Type*} (R : I → I → Prop) (conn : ∀ a b, Relation.ReflTransGen R a b)
    (incoming : ∀ b, ∃ a, R a b) (g : I → A)
    (relations : ∀ a b, R a b → cubic q (g b) (g a) = g a)
    (χ : A →ₐ[K] K) :
    (∀ a, χ (g a) = 0) ∨ (∀ b, (1-q)*(1-q⁻¹) * χ (g b) ^ 2 = 1) := by
  apply (connected_criterion R conn incoming ((1-q)*(1-q⁻¹)) (fun a => χ (g a))).mp
  intro a b hab
  have he := congrArg χ (relations a b hab)
  simp only [cubic, map_add, map_sub, map_mul, map_pow, map_smul, smul_eq_mul] at he
  have hd : (1-q)*(1-q⁻¹) = 2 - (q+q⁻¹) := by
    rw [sub_mul, one_mul, mul_sub, mul_one, mul_inv_cancel₀ hq]
    ring
  have hz : χ (g a) * ((1-q)*(1-q⁻¹) * χ (g b)^2 - 1) = 0 := by
    rw [hd]
    calc
      _ = χ (g b)^2 * χ (g a) - (q+q⁻¹) * (χ (g b) * χ (g a) * χ (g b)) +
          χ (g a) * χ (g b)^2 - χ (g a) := by ring
      _ = 0 := sub_eq_zero.mpr he
  simpa only [mul_eq_zero, sub_eq_zero] using hz

end Toda.Serre
