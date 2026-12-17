module

public import TodaWell.Scalar
public import TodaChannel.Net

@[expose] public section
noncomputable section
namespace Toda.Well
open Filter Topology Complex MeasureTheory Set Toda.Channel

variable {a c t M : ℝ} {z b : ℂ}

open Toda.Heat (WaveL2)
open Toda.Generation (CZero)

abbrev Flow := ℝ → WaveL2 →L[ℂ] WaveL2

def translate (c : ℝ) (U : Flow) : Flow := fun t => exp (-(c:ℂ)*t) • U t

theorem translate_deriv {U : Flow} (u : U 0 = 1) (c : ℝ) {x y : WaveL2}
    (h : HasDerivWithinAt (fun t => U t x) y (Ici 0) 0) :
    HasDerivWithinAt (fun t => translate c U t x) (y - (c:ℂ) • x) (Ici 0) 0 := by
  have d : HasDerivAt (fun t : ℝ => exp (-(c:ℂ)*t)) (-(c:ℂ)) 0 := by
    simpa using (((hasDerivAt_id' (0:ℝ)).ofReal_comp).const_mul (-(c:ℂ))).cexp
  have g := d.hasDerivWithinAt.smul h
  simp only [ofReal_zero,mul_zero,exp_zero,one_smul,u,one_apply_eq_self,neg_smul,
    ← sub_eq_add_neg] at g
  exact g

theorem translate_zero {U : Flow} (u : U 0 = 1) (c : ℝ) : translate c U 0 = 1 := by
  simp [translate,u]

theorem translate_graph (V : ℝ → ℝ) (c : ℝ) (x y : WaveL2) :
    scalarGraph (fun r => V r + c) x y ↔ scalarGraph V x (y - (c:ℂ) • x) := by
  constructor
  · rintro ⟨f,g,h,p,q,w⟩
    refine ⟨f,g,h,p,q,?_⟩
    filter_upwards [q,w,Lp.coeFn_sub y ((c:ℂ) • x),Lp.coeFn_smul (c:ℂ) x] with r e d s m
    rw [d,s,Pi.sub_apply,m,Pi.smul_apply,smul_eq_mul,e,ofReal_add]
    ring
  · rintro ⟨f,g,h,p,q,w⟩
    refine ⟨f,g,h,p,q,?_⟩
    filter_upwards [q,w,Lp.coeFn_sub y ((c:ℂ) • x),Lp.coeFn_smul (c:ℂ) x] with r e d s m
    rw [d,s,Pi.sub_apply,m,Pi.smul_apply,smul_eq_mul,e,ofReal_add]
    ring

theorem translate_flow {U : Flow} {V : ℝ → ℝ} (u : CZero (scalarGraph V) U) (c : ℝ) :
    CZero (scalarGraph (fun r => V r + c)) (translate c U) := by
  refine ⟨translate_zero u.zero c,?_,?_,?_⟩
  · intro t s ht hs
    ext x : 1
    simp only [translate,u.law t s ht hs,ofReal_add,mul_add,exp_add,
      smul_apply,mul_apply_eq_comp,map_smul,smul_smul]
    rw [mul_comm]
  · intro x
    exact (show Continuous (fun t : ℝ => exp (-(c:ℂ)*t)) by fun_prop).continuousOn.smul (u.strong x)
  · intro x y
    rw [translate_graph,u.graph]
    constructor
    · intro h
      have e := translate_deriv u.zero c h
      rw [neg_sub,sub_right_comm,sub_self,zero_sub] at e
      exact e
    · intro h
      have e := translate_deriv (translate_zero u.zero c) (-c) h
      have v : translate (-c) (translate c U) = U := by
        funext t
        simp only [translate,smul_smul,← exp_add,ofReal_neg,neg_neg,neg_mul,add_neg_cancel,
          exp_zero,one_smul]
      rw [v,ofReal_neg,neg_smul,sub_neg_eq_add,add_comm] at e
      rw [neg_sub,sub_eq_add_neg]
      exact e

end Toda.Well
