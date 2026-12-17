module

public import TodaFluctuation.JostSpan
public import TodaFluctuation.JostTriangular
public import TodaFluctuation.JostDet

/-! Recover the Wronskian determinant from arbitrary solutions with
matching incoming heads. Only the limiting values of the heads enter. -/
@[expose] public section
noncomputable section
namespace Toda.Jost
open Filter Topology Complex Toda.Spectrum
open Toda.Wronskian (Wave Solves Potential)

variable {C ι : Type*} [Fintype C] [Fintype ι] {V : Potential ι} {z : ℂ}
  {κ : C → ℂ} {e : C → ι → ℂ} {f g U F : C → Wave ι}

def Outgoing (f : C → Wave ι) (κ : C → ℂ) (e : C → ι → ℂ) : Prop :=
  ∀ c i, Tendsto (fun x : ℝ => exp (κ c*x) * (f c).f i x) atTop (𝓝 (e c i))

omit [Fintype C] [Fintype ι] in
theorem incoming_mirror (h : Outgoing f κ e) : Incoming (fun c => mirror (f c)) κ e := by
  intro c i
  simpa only [Function.comp_def, mirror, ofReal_neg, mul_neg, neg_mul] using
    (h c i).comp tendsto_neg_atBot_atTop

omit [Fintype C] [Fintype ι] in
theorem mirror_heads (h : Incoming f κ e) :
    Heads (fun c => (mirror (f c)).f) (-κ) e := by
  intro c i
  simpa only [Function.comp_def, mirror, ofReal_neg, mul_neg, neg_mul, Pi.neg_apply, neg_neg] using
    (h c i).comp tendsto_neg_atTop_atBot

omit [Fintype ι] in
theorem unmirror {A : Matrix C C ℂ}
    (p : ∀ b, (mirror (U b)).f = ∑ c, A b c • (mirror (f c)).f) :
    ∀ b, (U b).f = ∑ c, A b c • (f c).f := by
  intro b
  funext i x
  simpa only [Finset.sum_apply,Pi.smul_apply,mirror,neg_neg] using
    congrFun (congrFun (p b) i) (-x)

theorem incoming_frame (pV : Domain.Potential V) (bound : LeftBound V z (Fintype.card C))
    (hk : ∀ c, 0 < (κ c).re) (he : LinearIndependent ℂ e)
    (hf : ∀ c, Solves V z (f c)) (hu : ∀ c, Solves V z (U c))
    (p : Incoming f κ e) (q : Incoming U κ e) :
    ∃ A : Matrix C C ℂ, UnitTri (-κ) A ∧ ∀ b, (U b).f = ∑ c, A b c • (f c).f := by
  classical
  have s (b) := spans pV bound hk he hf hu p q b
  suffices t : ∀ b, (mirror (U b)).f ∈ Submodule.span ℂ
      (Set.range fun c => (mirror (f c)).f) by
    obtain ⟨A,r,v⟩ := triangular he (mirror_heads p) (mirror_heads q) t
    exact ⟨A,r,unmirror v⟩
  intro b
  obtain ⟨a,ha⟩ := (Submodule.mem_span_range_iff_exists_fun ℂ).mp (s b)
  refine (Submodule.mem_span_range_iff_exists_fun ℂ).mpr ⟨a,?_⟩
  funext i x
  simpa only [Finset.sum_apply,Pi.smul_apply,mirror] using
    congrFun (congrFun ha i) (-x)

omit [Fintype ι] in
theorem mirror_potential (p : Domain.Potential V) : Domain.Potential (fun x => V (-x)) := by
  refine ⟨fun i j => (p.cont i j).comp continuous_neg,fun i j => ?_,fun i j => ?_⟩
  · obtain ⟨a,t⟩ := p.right i j
    exact ⟨a,t.comp tendsto_neg_atBot_atTop⟩
  · obtain ⟨a,t⟩ := p.left i j
    exact ⟨a,t.comp tendsto_neg_atTop_atBot⟩

theorem same_det [DecidableEq C] (pV : Domain.Potential V)
    (l : LeftBound V z (Fintype.card C))
    (r : LeftBound (fun x => V (-x)) z (Fintype.card C))
    (hk : ∀ c, 0 < (κ c).re) (he : LinearIndependent ℂ e)
    (hf : ∀ c, Solves V z (f c)) (hg : ∀ c, Solves V z (g c))
    (hu : ∀ c, Solves V z (U c)) (hv : ∀ c, Solves V z (F c))
    (p : Incoming f κ e) (q : Outgoing g κ e)
    (a : Incoming U κ e) (b : Outgoing F κ e) (x : ℝ) :
    (table f g x).det = (table U F x).det := by
  obtain ⟨A,ha,ea⟩ := incoming_frame pV l hk he hf hu p a
  obtain ⟨B,hb,eb⟩ := incoming_frame (mirror_potential pV) r hk he
    (fun c => solves_mirror (hg c)) (fun c => solves_mirror (hv c))
    (incoming_mirror q) (incoming_mirror b)
  rw [change hf hg hu hv A B ea (unmirror eb), Matrix.det_mul, Matrix.det_mul,
    Matrix.det_transpose, det_triangular ha,det_triangular hb,one_mul,mul_one]

theorem dimension {k : ι → ℂ}
    (card : Fintype.card ι ≤ Fintype.card C) (pV : Domain.Potential V)
    (l : Control.Exponential V z k) (hk : ∀ i, 0 ≤ (k i).re) :
    LeftBound V z (Fintype.card C) := by
  intro K adm
  obtain ⟨fin,d⟩ := Control.incoming_bound pV l hk K adm
  exact ⟨fin,d.trans ((Fintype.card_le_of_injective Subtype.val Subtype.val_injective).trans card)⟩

end Toda.Jost
