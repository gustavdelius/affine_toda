module

public import TodaClassical.Roots
public import Mathlib.Analysis.Complex.Trigonometric
public import Mathlib.Tactic.LinearCombination

/-! Chapter 39. Write a velocity y as yⱼ=Yⱼ−Yⱼ₊₁. Then D y = 2Y modulo
a constant vector which drops out when paired with a physical field. -/
@[expose] public section
noncomputable section
namespace Toda.Defect
open Toda.Classical
variable {h : ℕ} [NeZero h]

def diff (h : ℕ) [NeZero h] : (ZMod h → ℂ) →ₗ[ℂ] (ZMod h → ℂ) where
  toFun Y i := Y i - Y (i+1)
  map_add' x y := by funext j; simp; ring
  map_smul' c x := by funext j; simp [mul_sub]

theorem diff_range (h : ℕ) [NeZero h] :
    LinearMap.range (diff h) = plane ℂ h := by
  apply le_antisymm
  · rintro _ ⟨x,rfl⟩
    change (∑ i, (x i - x (i+1))) = 0
    rw [Finset.sum_sub_distrib, sub_eq_zero]
    exact (Equiv.sum_comp (Equiv.addRight 1) x).symm
  · rw [← span_roots]
    apply Submodule.span_le.mpr
    rintro _ ⟨j,rfl⟩
    refine ⟨-Pi.single (j+1) 1, ?_⟩
    funext i
    simp [diff, root, Pi.single_apply]
    ring

def reflect (a : ZMod h) (x : ZMod h → ℂ) (j : ZMod h) := -x (a-j)
def liftReflection (a : ZMod h) (x : ZMod h → ℂ) (j : ZMod h) := x (a-j+1)

theorem reflected_velocity (a : ZMod h) (X : ZMod h → ℂ) :
    diff h (liftReflection a X) = reflect a (diff h X) := by
  funext i
  simp [diff, reflect, liftReflection, show a-(i+1)+1 = a-i by ring]

omit [NeZero h] in
theorem reflected_root (a j : ZMod h) :
    reflect a (root j) = root (a-j-1) := by
  funext i
  have u : a-i = j ↔ i = a-j := by constructor <;> intro e <;> linear_combination -e
  have v : a-i = j+1 ↔ i = a-j-1 := by constructor <;> intro e <;> linear_combination -e
  simp [reflect, root, Pi.single_apply, u, v]

def f (b : ℂ) (x y : ZMod h → ℂ) (j : ZMod h) := Complex.exp (b*(y j - x (j+1)))
def g (b : ℂ) (x y : ZMod h → ℂ) (j : ZMod h) := Complex.exp (b*(x j - y j))

omit [NeZero h] in
theorem exchange (b : ℂ) (x y : ZMod h → ℂ) (j : ZMod h) :
    f b (reflect 1 x) (reflect 0 y) j = g b x y (-j) ∧
    g b (reflect 1 x) (reflect 0 y) j = f b x y (-j) := by
  simp [f, g, reflect, show (1:ZMod h) - (j+1) = -j by ring,
    show (1:ZMod h)-j = -j+1 by ring]
  constructor <;> congr 2 <;> ring

def potential (m b σ : ℂ) (x y : ZMod h → ℂ) :=
  m/b^2 * ∑ j, (σ*(f b x y j-1) + σ⁻¹*(g b x y j-1))

theorem reflected_potential (m b σ : ℂ) (x y : ZMod h → ℂ) :
    potential m b σ (reflect 1 x) (reflect 0 y) = potential m b σ⁻¹ x y := by
  unfold potential
  congr 1
  conv_rhs => rw [← Equiv.sum_comp (Equiv.neg (ZMod h))]
  apply Finset.sum_congr rfl
  intro j _
  rw [(exchange b x y j).1, (exchange b x y j).2, inv_inv, add_comm]
  rfl

def selfTerm (x X : ZMod h → ℂ) := ∑ j, x j * (-X j - X (j+1))
def crossTerm (x Y : ZMod h → ℂ) := ∑ j, x j * (2*Y j)

theorem reflected_self (a : ZMod h) (x X : ZMod h → ℂ) :
    selfTerm (reflect a x) (liftReflection a X) = -selfTerm x X := by
  unfold selfTerm
  rw [← Finset.sum_neg_distrib]
  conv_rhs => rw [← Equiv.sum_comp (Equiv.subLeft a)]
  apply Finset.sum_congr rfl
  intro j _
  change -x (a-j) * (-X (a-j+1) - X (a-(j+1)+1)) = -(x (a-j) * (-X (a-j) - X (a-j+1)))
  rw [show a-(j+1)+1 = a-j by ring]
  ring

theorem reflected_cross (x Y : ZMod h → ℂ) :
    crossTerm (reflect 1 x) (liftReflection 0 Y) = -crossTerm x Y := by
  unfold crossTerm
  rw [← Finset.sum_neg_distrib]
  conv_rhs => rw [← Equiv.sum_comp (Equiv.subLeft (1 : ZMod h))]
  apply Finset.sum_congr rfl
  intro j _
  change -x (1-j) * (2*Y (0-j+1)) = -(x (1-j) * (2*Y (1-j)))
  rw [show (0:ZMod h)-j+1 = 1-j by ring]
  ring

def kinetic (x y X Y : ZMod h → ℂ) := selfTerm x X / 2 + crossTerm x Y + selfTerm y Y / 2

/-- eq-dc-types with left reflection ρ and right reflection ρπ⁻¹. -/
theorem types (m b σ : ℂ) (x y X Y : ZMod h → ℂ) :
    kinetic (reflect 1 x) (reflect 0 y) (liftReflection 1 X) (liftReflection 0 Y) -
      potential m b σ (reflect 1 x) (reflect 0 y) =
      -kinetic x y X Y - potential m b σ⁻¹ x y := by
  unfold kinetic
  rw [reflected_self, reflected_self, reflected_cross, reflected_potential]
  ring

end Toda.Defect
