import SlabOrders
import OrderHamiltonian
open Toda.NN Toda.OS Toda.Transfer Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (m : Mesh 1 L) (g : GasData J R 0)

def slabCoeff (u v : Field (Index m.W R)) (k n : ℕ) :=
  (n.factorial:ℝ)⁻¹ * ((2:ℝ)⁻¹ ^ n * ordered m g u v n (blank k))

theorem slabCoeff_nonneg (u v : Field (Index m.W R)) (k n : ℕ) :
    0 ≤ slabCoeff m g u v k n := by
  exact mul_nonneg (by positivity) (mul_nonneg (by positivity) (ordered_nonneg _ _ _ _ _ _))

theorem slab_term (u v : Field (Index m.W R)) (k n : ℕ) :
    halfTerm (fun z => evaluation m u v (discStep m (enlarge g (by norm_num : (0:ℝ) ≤ 2)) z ^ k)) n
      = (slabCoeff m g u v k n:ℂ) := by
  simp_rw [← blank_step m g k]
  simp only [halfTerm,jet_eq,jet_zero,slabCoeff]
  simp only [smul_eq_mul,Complex.ofReal_mul,Complex.ofReal_inv,Complex.ofReal_natCast,
    Complex.ofReal_pow,Complex.ofReal_ofNat]

theorem on_slice (u v : Field (Index m.W R)) (A : States m.W R →L[ℂ] States m.W R) :
    inner ℂ (test u) (lifted (inj m.W R) (proj m.W R) A (test v)) = evaluation m u v A := by
  change inner ℂ (inj m.W R (state m.W u))
    (inj m.W R (A (proj m.W R (inj m.W R (state m.W v))))) = _
  rw [left]
  exact (inclusion m.W R).inner_map_map _ _

namespace Schedule
variable (b : Schedule L) {W : ℕ}

def gasOrder (t : ℝ) (u v : Field (Index W R)) (n i : ℕ) : ℝ :=
  if h : W ≤ b.w i then
    slabCoeff ((b.rows R).m i) g (fill (widen h R) u) (fill (widen h R) v)
      (sample b.t t i) n
  else 0

theorem gasOrder_nonneg (t : ℝ) (u v : Field (Index W R)) (n i : ℕ) :
    0 ≤ b.gasOrder g t u v n i := by
  rw [gasOrder]
  split
  · exact slabCoeff_nonneg _ _ _ _ _ _
  · exact le_rfl

theorem probe_order (t : ℝ) (u v : Field (Index W R)) (n : ℕ) :
    ∀ᶠ i in atTop, halfTerm ((b.rows R).probe g t (test v) (test u) i) n =
      (b.gasOrder g t u v n i:ℂ) := by
  filter_upwards [b.wide W] with i hi
  rw [gasOrder,dite_eq_left hi,← test_widen hi u,← test_widen hi v]
  let a := (b.rows R).m i
  let U : Field (Index a.W R) := fill (widen hi R) u
  let V : Field (Index a.W R) := fill (widen hi R) v
  refine Eq.trans (congrArg (fun f => halfTerm f n) ?_) (slab_term a g U V (sample b.t t i) n)
  funext z
  exact on_slice a U V _

def GasLimits : Prop :=
  ∀ᶠ n in atTop, ∀ W, ∀ (u v : Field (Index W R)), ∀ l : ℕ, 0 < l →
    ∃ c, Tendsto (b.gasOrder g (dt n) u v l) atTop (𝓝 c)

theorem positive_of_gas (h : b.GasLimits g) : b.PositiveOrders g := by
  filter_upwards [h] with n hn W u v l hl
  obtain ⟨c,hc⟩ := hn W u v l hl
  exact ⟨_,hc.ofReal.congr' ((b.probe_order g (dt n) u v l).mono fun _ he => he.symm)⟩

end Schedule
end Toda.Cylinder.Sine
