import Wave
import PositivePair
open Filter Topology ContinuousLinearMap MeasureTheory ProbabilityTheory
open scoped ENNReal InnerProductSpace ComplexConjugate
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {D J : Type} [Fintype D] [Fintype J]

namespace Factor

def bar (m : Factor D) : Factor D :=
  ⟨fun x => conj (m.f x),Complex.continuous_conj.comp m.cont,fun x => by simpa using m.bound x⟩

def pair (m : Factor D) (ν : Measure (Field D)) [IsProbabilityMeasure ν] :
    Pair (stdGaussian (Field D)) (Slice ν) where
  u := m.wave ν
  v := m.bar.wave ν
  um := (m.wave_cont ν).aestronglyMeasurable
  vm := (m.bar.wave_cont ν).aestronglyMeasurable
  ub := m.wave_bound ν
  vb := m.bar.wave_bound ν

theorem k_cont (m : Factor D) (ν : Measure (Field D)) [IsProbabilityMeasure ν] :
    Continuous (fun w : Field D × Field D => (m.pair ν).k w.1 w.2) :=
  Complex.continuous_re.comp (((m.bar.wave_cont ν).comp continuous_fst).inner
    ((m.wave_cont ν).comp continuous_snd))

end Factor

theorem vertex_neg (p x : Field D) : vertex (-p) x = conj (vertex p x) := by
  rw [← vertex_parity]; simp [vertex,inner_neg_left,inner_neg_right]

theorem vertex_diff (p q x : Field D) : vertex (q-p) x = vertex q x * conj (vertex p x) := by
  rw [sub_eq_add_neg,vertex_add,vertex_neg]

def half {b : J → ℝ} (hb : ∀ j, 0 ≤ b j) (q : J → Field D) : Factor D where
  f := weight (fun j => b j/2) q
  cont := by unfold weight vertex; fun_prop
  bound := bounded_weight (fun j => div_nonneg (hb j) (by norm_num)) q

theorem kinetic (m : Factor D) (x y : Field D) :
    (∫ p, m.plane p x * conj (m.bar.plane p y) ∂stdGaussian (Field D)) =
      m.f x * (Real.exp (-‖x-y‖^2/2):ℂ) * m.f y := by
  have he (p : Field D) : m.plane p x * conj (m.bar.plane p y) =
      m.f x * vertex (x-y) p * m.f y := by
    simp only [Factor.plane,Factor.bar,map_mul,starRingEnd_self_apply,vertex_diff]
    rw [show vertex x p = vertex p x by unfold vertex; rw [real_inner_comm],
        show vertex y p = vertex p y by unfold vertex; rw [real_inner_comm]]
    ring
  simp_rw [he]
  rw [integral_mul_const,integral_const_mul]
  have hh : (∫ p, vertex (x-y) p ∂stdGaussian (Field D)) = (Real.exp (-‖x-y‖^2/2):ℂ) := by
    change charFun (stdGaussian (Field D)) (x-y) = _
    rw [charFun_stdGaussian,Complex.ofReal_exp]; push_cast; rfl
  rw [hh]

variable [DecidableEq D] {b : J → ℝ} {C : Matrix D D ℝ}

theorem overlap (hC : C.PosSemidef) (hb : ∀ j, 0 ≤ b j) (q : J → Field D) (p t : Field D) :
    inner ℂ ((half hb q).bar.wave (free C) p) ((half hb q).wave (free C) t) =
      (gas C b q (t-p) : ℂ) := by
  rw [L2.inner_def,← coulomb_gas hC hb]
  apply integral_congr_ae
  filter_upwards [(half hb q).bar.ae_wave (free C) p,(half hb q).ae_wave (free C) t]
    with x hp ht
  rw [hp,ht,RCLike.inner_apply,vertex_diff]
  simp only [Factor.plane,Factor.bar,half,map_mul,starRingEnd_self_apply]
  rw [← half_product b q x]
  ring

theorem positive_overlap (hC : C.PosSemidef) (hb : ∀ j, 0 ≤ b j) (q : J → Field D) :
    ((half hb q).pair (free C)).positive := by
  intro p t
  change (inner ℂ ((half hb q).bar.wave (free C) p) ((half hb q).wave (free C) t)).im = 0 ∧
    0 < (inner ℂ ((half hb q).bar.wave (free C) p) ((half hb q).wave (free C) t)).re
  rw [overlap hC hb,Complex.ofReal_im,Complex.ofReal_re]
  exact ⟨rfl,gas_pos hC hb q _⟩

end Toda.Transfer
