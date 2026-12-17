module

public import TodaDet.OdeTail

/-! The Volterra integral is a boundary difference of the two moments. -/
@[expose] public section
noncomputable section
namespace Toda.OdeDet
open Complex Filter Set MeasureTheory Topology

variable {k : ℝ} {u v f : ℝ → ℂ} {l r : ℂ}

def lower (k : ℝ) (x y : ℝ) :=
  Pais.green (k:ℂ) x y - exp ((k:ℂ)*x) * (exp (-(k:ℂ)*y)/(2*(k:ℂ)))

theorem lower_eval (k : ℝ) (f : ℝ → ℂ) {x y : ℝ} (h : y ≤ x) :
    lower k x y * f y =
      exp (-(k:ℂ)*x)/(2*(k:ℂ)) * scale (-k) f y -
      exp ((k:ℂ)*x)/(2*(k:ℂ)) * scale k f y := by
  have g : Pais.green (k:ℂ) x y = Pais.green (k:ℂ) y x := by
    rw [Pais.green,Pais.green,abs_sub_comm x y]
  rw [lower,g,Pais.split_green _ _ _ h,scale,scale,ofReal_neg,neg_neg]
  ring

theorem lower_int (hk : 0 < k) (hf : Integrable (scale k f)) (x : ℝ) :
    (∫ y, lower k x y * f y) =
      exp (-(k:ℂ)*x)/(2*(k:ℂ)) * (∫ y in Iic x, scale (-k) f y) -
      exp ((k:ℂ)*x)/(2*(k:ℂ)) * (∫ y in Iic x, scale k f y) := by
  have z (y : ℝ) (hy : y ∉ Iic x) : lower k x y * f y = 0 := by
    rw [lower,Pais.split_green _ _ _ (le_of_not_ge hy),sub_self,zero_mul]
  have a : Integrable (scale (-k) f) (volume.restrict (Iic x)) := reverse_int hk hf x
  have b : Integrable (scale k f) (volume.restrict (Iic x)) := hf.integrableOn
  rw [← setIntegral_eq_integral_of_forall_compl_eq_zero z,
    ← integral_const_mul,← integral_const_mul,← integral_sub (a.const_mul _) (b.const_mul _)]
  exact setIntegral_congr_fun measurableSet_Iic fun y hy => lower_eval k f hy

theorem volterra (hk : 0 < k) (du : ∀ x, HasDerivAt u (v x) x)
    (dv : ∀ x, HasDerivAt v ((k:ℂ)^2*u x + f x) x)
    (hf : Integrable (scale k f)) (hl : Tendsto (scale k u) atBot (𝓝 l)) (x : ℝ) :
    u x + (∫ y, lower k x y * f y) = exp ((k:ℂ)*x) * l := by
  have a : IntegrableOn (scale k f) (Iic x) := hf.integrableOn
  have e := integral_Iic_of_hasDerivAt_of_tendsto' (fun y _ => moment_deriv du dv y) a
    (moment_lim (Or.inl rfl) du dv hf hl)
  have n : (k:ℂ) ≠ 0 := ofReal_ne_zero.mpr hk.ne'
  rw [lower_int hk hf,reverse_eval hk du dv hf hl,e,moment,moment,ofReal_neg,neg_neg,
    neg_mul,exp_neg]
  field_simp
  ring

end Toda.OdeDet
