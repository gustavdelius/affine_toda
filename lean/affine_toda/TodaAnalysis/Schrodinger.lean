module

public import TodaAnalysis.SobolevGreen

/-! Domain of a matrix Schrödinger expression on classical representatives. -/
@[expose] public section
noncomputable section
namespace Toda.Domain
open Filter MeasureTheory Topology Set

theorem bounded {u : ℝ → ℂ} {a b : ℂ} (cu : Continuous u)
    (l : Tendsto u atBot (𝓝 a)) (r : Tendsto u atTop (𝓝 b)) :
    ∃ C : ℝ, ∀ x, ‖u x‖ ≤ C := by
  obtain ⟨x,hx⟩ := eventually_atBot.mp (l.norm.eventually
    (gt_mem_nhds (show ‖a‖ < ‖a‖ + 1 by linarith)))
  obtain ⟨y,hy⟩ := eventually_atTop.mp (r.norm.eventually
    (gt_mem_nhds (show ‖b‖ < ‖b‖ + 1 by linarith)))
  obtain ⟨M,hM⟩ := (isCompact_Icc (a := x) (b := y)).exists_bound_of_continuousOn cu.continuousOn
  refine ⟨max (max (‖a‖+1) (‖b‖+1)) M, fun t => ?_⟩
  rcases le_total t x with h|h
  · exact le_max_of_le_left (le_max_of_le_left (le_of_lt (hx t h)))
  rcases le_total y t with g|g
  · exact le_max_of_le_left (le_max_of_le_right (le_of_lt (hy t g)))
  exact le_max_of_le_right (hM t ⟨h,g⟩)

variable {ι : Type*} [Fintype ι]

abbrev FieldVec (ι : Type*) := ι → ℝ → ℂ
def L2 (f : FieldVec ι) := ∀ i, MemLp (f i) 2 volume
def domain (f : FieldVec ι) := ∀ i, H2 (f i) (deriv (f i)) (deriv (deriv (f i)))

structure Potential (V : ℝ → ι → ι → ℂ) : Prop where
  cont : ∀ i j, Continuous (fun x => V x i j)
  left : ∀ i j, ∃ a, Tendsto (fun x => V x i j) atBot (𝓝 a)
  right : ∀ i j, ∃ b, Tendsto (fun x => V x i j) atTop (𝓝 b)

variable {V : ℝ → ι → ι → ℂ}

def applyV (V : ℝ → ι → ι → ℂ) (f : FieldVec ι) (i : ι) (x : ℝ) :=
  ∑ j, V x i j * f j x

def op (V : ℝ → ι → ι → ℂ) (z : ℂ) (f : FieldVec ι) (i : ι) (x : ℝ) :=
  applyV V f i x - z * f i x - deriv (deriv (f i)) x

theorem potential_L2 (h : Potential V) {f : FieldVec ι} (hf : L2 f)
    (cf : ∀ i, Continuous (f i)) : L2 (applyV V f) := by
  intro i
  refine memLp_finsetSum Finset.univ (f := fun j x => V x i j * f j x) ?_
  intro j _
  obtain ⟨C,hC⟩ := bounded (h.cont i j) (h.left i j).choose_spec (h.right i j).choose_spec
  refine (hf j).of_le_mul (c := C) ((h.cont i j).mul (cf j)).aestronglyMeasurable ?_
  exact Eventually.of_forall fun x => by
    rw [norm_mul]
    exact mul_le_mul_of_nonneg_right (hC x) (norm_nonneg _)

/-- Square integrability of u and (A−z)u suffices for a C² representative. -/
theorem graph_domain (h : Potential V) (z : ℂ) {f : FieldVec ι}
    (df : ∀ i x, DifferentiableAt ℝ (f i) x)
    (dg : ∀ i x, DifferentiableAt ℝ (deriv (f i)) x)
    (ch : ∀ i, Continuous (deriv (deriv (f i))))
    (hf : L2 f) (ht : L2 (op V z f)) : domain f := by
  have hv := potential_L2 h hf (fun i => Differentiable.continuous (df i))
  intro i
  apply sobolev (fun x => (df i x).hasDerivAt) (fun x => (dg i x).hasDerivAt) (ch i) (hf i)
  have eq : deriv (deriv (f i)) =
      (applyV V f i - (fun x => z * f i x)) - op V z f i := by
    funext x
    simp [op]
  rw [eq]
  exact ((hv i).sub ((hf i).const_mul z)).sub (ht i)

end Toda.Domain
