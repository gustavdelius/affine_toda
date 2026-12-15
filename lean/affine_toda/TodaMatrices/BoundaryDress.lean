module

public import Mathlib.LinearAlgebra.Matrix.ConjTranspose

/-! The dressing argument in prp-defect-fusion-k (1). Work in a common
operator monoid, e.g. matrices with ordered bases on each three-leg space.
Products act rightmost first. R acts on slots 12 and S on 23. T, U move
the defect in slots 23 and P, V do so in 12. K acts on the last slot. -/

@[expose] public section
namespace Toda.Boundary
variable {I M : Type*} [AddCommGroup I] [Monoid M]

def dress (T U K : I → M) (x : I) := U x * K x * T x

theorem dress_unitary (T U K : I → M)
    (hT : ∀ x, T (-x) * U x = 1) (hU : ∀ x, U (-x) * T x = 1)
    (hK : ∀ x, K (-x) * K x = 1) (x : I) :
    dress T U K (-x) * dress T U K x = 1 := by
  unfold dress
  rw [← mul_assoc, ← mul_assoc, mul_assoc _ (T (-x)), hT, mul_one,
    mul_assoc _ (K (-x)), hK, mul_one, hU]

private theorem move₂ {a b c : M} (h : a*b = c) (w : M) :
    a*(b*w) = c*w := by rw [← mul_assoc, h]

private theorem move₃ {a b c d e f : M} (h : a*b*c = d*e*f) (w : M) :
    a*(b*(c*w)) = d*(e*(f*w)) := by
  simpa only [mul_assoc] using congrArg (fun z => z * w) h

private theorem exchange {a b : M} (h : Commute a b) (w : M) :
    a*(b*w) = b*(a*w) := by rw [← mul_assoc, h.eq, mul_assoc]

private theorem mixed {R S P Q T W V U : M}
    (h : S * P * W = Q * T * R) (hv : V * Q = 1) (hu : W * U = 1) :
    T * R * U = V * S * P := by
  calc
    _ = V * (Q * T * R) * U := by rw [← mul_assoc, ← mul_assoc, hv, one_mul]
    _ = _ := by rw [← h, ← mul_assoc, ← mul_assoc, mul_assoc _ W, hu, mul_one]

private theorem backward {R S X Y A B U V W Z : M}
    (h : S * Y * X = A * B * R)
    (hu : X * U = 1) (hv : Y * V = 1) (hw : W * A = 1) (hz : Z * B = 1) :
    R * U * V = Z * W * S := by
  calc
    _ = Z * W * (A * B * R) * U * V := by
      simp only [mul_assoc, move₂ hw, one_mul, move₂ hz]
    _ = _ := by
      rw [← h]
      simp only [mul_assoc, move₂ hu, one_mul, hv, mul_one]

/-- Only one orientation of the triangle is required. Mixed and reversed
orientations follow from the two-sided defect inverses. -/
theorem dress_reflection (R S T P U V K : I → M)
    (tri : ∀ x y, S (x-y) * P x * T y = P y * T x * R (x-y))
    (hT : ∀ x, T (-x) * U x = 1) (hU : ∀ x, U x * T (-x) = 1)
    (hP : ∀ x, P (-x) * V x = 1) (hV : ∀ x, V x * P (-x) = 1)
    (kp : ∀ x y, Commute (K x) (P y)) (kv : ∀ x y, Commute (K x) (V y))
    (re : ∀ x y, S (x-y) * K x * S (x+y) * K y =
      K y * S (x+y) * K x * S (x-y))
    (x y : I) :
    R (x-y) * dress T U K x * R (x+y) * dress T U K y =
      dress T U K y * R (x+y) * dress T U K x * R (x-y) := by
  have m := mixed (tri x (-y)) (hV y) (hT y)
  have n := mixed (tri y (-x)) (hV x) (hT x)
  have b := backward (tri (-y) (-x)) (hT x) (hP y) (hV x) (hU y)
  rw [sub_neg_eq_add] at m n
  rw [add_comm y x] at n
  rw [neg_sub_neg] at b
  have a (w : M) : S (x-y) * (K x * (S (x+y) * (K y * w))) =
      K y * (S (x+y) * (K x * (S (x-y) * w))) := by
    simpa only [mul_assoc] using congrArg (fun z => z * w) (re x y)
  simp only [dress, mul_assoc]
  rw [move₃ m, exchange (kv x y), exchange (kp y x).symm, move₃ b,
    a, ← mul_assoc (S (x-y)), tri x y, mul_assoc (P y), exchange (kv y x).symm,
    exchange (kp x y), move₃ n.symm]

end Toda.Boundary
