module

public import TodaFluctuation.JostFrame
public import TodaFluctuation.JostEntry

/-! The matrix factorization and Jost determinant ratio at a non-real
spectral parameter. The analytic Jost–Pais identification of the ratio
with a Fredholm determinant is a separate input. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Complex Filter Topology Toda.Wronskian

variable {C ι : Type*} [DecidableEq C] [Fintype ι] {V : Potential ι}
    {κ X : C → ℂ} {z : ℂ} {bar : Equiv.Perm C} {e : C → ι → ℂ}
    {f g u v : C → Wave ι}

/-- The pointwise data of Hypothesis H, with squared masses and the
charge permutation. Conjugate channels have the same rate. -/
structure Hirota (V : Potential ι) (z : ℂ) (κ X : C → ℂ) (bar : Equiv.Perm C)
    (e : C → ι → ℂ) (u v : C → Wave ι) : Prop where
  symmetry : ∀ x i j, V x i j = V x j i
  mass : ∀ b, ∃ m : ℝ, (κ b)^2 = (m:ℂ)-z
  conjugate : ∀ b, κ b = κ (bar b)
  charge : Charge e bar
  left : ∀ b, Solves V z (u b)
  right : ∀ b, Solves V z (v b)
  incoming : Incoming u κ e
  transmitted : ∀ b, Form (u b) (κ b) (X b) (e b)
  outgoing : ∀ b, Form (v b) (-κ b) 1 (e b)

theorem entry (h : Hirota V z κ X bar e u v) (hz : z.im ≠ 0) (x : ℝ) (b c : C) :
    W (u b) (v c) x = -2 * κ b * X b * if bar b = c then 1 else 0 := by
  obtain ⟨m,hm⟩ := h.mass b
  obtain ⟨n,hn⟩ := h.mass c
  have orth : κ b ≠ κ c → ∑ i, e b i * e c i = 0 := by
    intro ne
    rw [h.charge b c, ite_eq_right (fun eq => ne ((h.conjugate b).trans (congrArg κ eq)))]
  rw [hirota hz hm hn h.symmetry (h.left b) (h.right c) (h.transmitted b)
    (h.outgoing c) orth, h.charge b c]

variable [Fintype C]

theorem factor (h : Hirota V z κ X bar e u v) (hz : z.im ≠ 0) (x : ℝ) :
    table u v x = Matrix.diagonal X * free κ bar := by
  ext b c
  rw [Matrix.diagonal_mul]
  simp only [table,free,Matrix.of_apply,entry h hz]
  ring

/-- Conditions on the potential in mass coordinates used for both
incoming dimension bounds. The channel and coordinate index types may
differ. -/
structure Ends (C : Type*) [Fintype C] (V : Potential ι) (z : ℂ) (k : ι → ℂ) : Prop where
  card : Fintype.card ι = Fintype.card C
  potential : Domain.Potential V
  nonneg : ∀ i, 0 ≤ (k i).re
  left : Control.Exponential V z k
  right : Control.Exponential (fun x => V (-x)) z k

structure Frame (V : Potential ι) (z : ℂ) (κ : C → ℂ) (e : C → ι → ℂ)
    (f g : C → Wave ι) : Prop where
  left : ∀ b, Solves V z (f b)
  right : ∀ b, Solves V z (g b)
  incoming : Incoming f κ e
  outgoing : Outgoing g κ e

variable {k : ι → ℂ}

theorem ratio (d : Ends C V z k) (h : Hirota V z κ X bar e u v) (hz : z.im ≠ 0)
    (hk : ∀ b, 0 < (κ b).re) (j : Frame V z κ e f g) (x : ℝ) :
    (table f g x).det / (free κ bar).det = ∏ b, X b := by
  have out : Outgoing v κ e := by
    intro b i
    simpa only [neg_mul, neg_neg, one_mul] using (h.outgoing b).value i
  have l := dimension d.card.le d.potential d.left d.nonneg
  have r := dimension d.card.le (mirror_potential d.potential) d.right d.nonneg
  rw [same_det d.potential l r hk (independent h.charge) j.left j.right h.left h.right
    j.incoming j.outgoing h.incoming out x, factor h hz, Matrix.det_mul, Matrix.det_diagonal,
    mul_div_cancel_right₀ _ (free_nonzero hk bar)]

theorem jost_pais {D : ℂ} (d : Ends C V z k) (h : Hirota V z κ X bar e u v)
    (hz : z.im ≠ 0) (hk : ∀ b, 0 < (κ b).re) (j : Frame V z κ e f g) (x : ℝ)
    (identification : D = (table f g x).det / (free κ bar).det) : D = ∏ b, X b :=
  identification.trans (ratio d h hz hk j x)

end Toda.Jost
