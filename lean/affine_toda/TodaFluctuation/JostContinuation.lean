module

public import TodaFluctuation.JostGerm
public import TodaFluctuation.JostFactor

/-! Local meromorphic forms of the two Hirota identities and their
consequence for the order of a determinant. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Complex Filter Topology Toda.Wronskian

variable {C ι : Type*} [DecidableEq C] [Fintype ι] {V : Potential ι}
    {z : ℂ} {bar : Equiv.Perm C} {e : C → ι → ℂ}
    {X κ : C → ℂ → ℂ} {u v : ℂ → C → Wave ι} {x : ℝ}

def MeromorphicWave (u : ℂ → Wave ι) (z : ℂ) (x : ℝ) : Prop :=
  ∀ i, MeromorphicAt (fun w => (u w).f i x) z ∧ MeromorphicAt (fun w => (u w).d i x) z

theorem wronskian_germ {f g : ℂ → Wave ι}
    (p : MeromorphicWave f z x) (q : MeromorphicWave g z x) :
    MeromorphicAt (fun w => W (f w) (g w) x) z := by
  unfold W
  exact MeromorphicAt.fun_sum (G := fun i w =>
    (f w).f i x * (g w).d i x - (f w).d i x * (g w).f i x)
    (fun i _ => ((p i).1.mul (q i).2).sub ((p i).2.mul (q i).1))

theorem entry_germ (b c : C)
    (p : MeromorphicWave (fun w => u w b) z x)
    (q : MeromorphicWave (fun w => v w c) z x)
    (hk : MeromorphicAt (κ b) z) (hx : MeromorphicAt (X b) z)
    (h : ∀ᶠ w in 𝓝[≠] z, w.im ≠ 0 →
      Hirota V w (fun d => κ d w) (fun d => X d w) bar e (u w) (v w)) :
    (fun w => W (u w b) (v w c) x) =ᶠ[𝓝[≠] z]
      (fun w => -2*κ b w*X b w * if bar b = c then 1 else 0) := by
  refine extend (wronskian_germ p q) ?_ ?_
  · exact (((MeromorphicAt.const (-2:ℂ) z).mul hk).mul hx).mul (MeromorphicAt.const _ _)
  · filter_upwards [h] with w hw using fun hw' => entry (hw hw') hw' x b c

variable [Fintype C] {D : ℂ → ℂ}

def Scattering (V : Potential ι) (bar : Equiv.Perm C) (e : C → ι → ℂ)
    (w D : ℂ) (X : C → ℂ) : Prop :=
  ∃ (k : ι → ℂ) (κ : C → ℂ) (u v f g : C → Wave ι) (x : ℝ),
    Ends C V w k ∧ Hirota V w κ X bar e u v ∧ (∀ b, 0 < (κ b).re) ∧ Frame V w κ e f g ∧
      D = (table f g x).det / (free κ bar).det

theorem determinant_germ (hd : MeromorphicAt D z) (hx : ∀ b, MeromorphicAt (X b) z)
    (h : ∀ᶠ w in 𝓝[≠] z, w.im ≠ 0 → Scattering V bar e w (D w) (fun b => X b w)) :
    D =ᶠ[𝓝[≠] z] (fun w => ∏ b, X b w) := by
  apply product_germ hd hx
  filter_upwards [h] with w hw
  intro nw
  obtain ⟨k,r,u,v,f,g,t,d,a,p,j,idn⟩ := hw nw
  exact jost_pais d a nw p j t idn

theorem determinant_order (hd : MeromorphicAt D z) (hx : ∀ b, MeromorphicAt (X b) z)
    (h : ∀ᶠ w in 𝓝[≠] z, w.im ≠ 0 → Scattering V bar e w (D w) (fun b => X b w)) :
    meromorphicOrderAt D z = ∑ b, meromorphicOrderAt (X b) z :=
  (meromorphicOrderAt_congr (determinant_germ hd hx h)).trans
    (meromorphicOrderAt_fun_prod (f := X) (fun b _ => hx b))

end Toda.Jost
