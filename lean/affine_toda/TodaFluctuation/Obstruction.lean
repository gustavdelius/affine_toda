module

public import TodaFluctuation.MassBound
public import TodaFluctuation.NoTail
public import TodaFluctuation.CyclicIndependent
public import TodaFluctuation.FoldLeft
public import TodaFluctuation.Equations
public import TodaProof.WeakRoots

/-! No left-admissible homogeneous correction can remove the threshold
tail. This argument takes place in the entire cyclic ambient space. -/
@[expose] public section
noncomputable section
namespace Toda.Pair
open Toda.Probe Toda.Domain Toda.Spectrum Toda.Control Toda.Folded
open Filter Topology MeasureTheory
variable {n a : ℕ} [NeZero (2*n)] {m : ℝ} {ξ : ℂ}

theorem no_correction (ha : 0 < a) (h : a < n) (hm : 0 < m)
    (reg : Regular n a ξ (mass m n a))
    {u : Profile (2*n)} (hu : u ∈ twice _) (hs : u ∈ square _ leftMeasure)
    (eqn : op (V m (bg n a ξ (mass m n a))) ((mass m n (n-a):ℂ)^2) u = 0) :
    ¬ L2 (modeTangent a ξ (mass m n a) + u) := by
  let k (i : Closed (Toda.Pair.rate m n a)) := (Toda.Pair.rate m n a i.val).re
  have pos (i : Closed (Toda.Pair.rate m n a)) : 0 < k i := i.property
  have e (i : Closed (Toda.Pair.rate m n a)) :=
    closed_solution ha h hm reg i.val (pos i) (real_dispersion i)
  have nz (i) := (e i).1
  have le (i) := (e i).2.1
  choose v sol left forms using fun i => (e i).2.2
  obtain ⟨pot,bnd⟩ := estimate ha h hm reg
  have he := Cyclic.independent Subtype.val_injective nz
  obtain ⟨w,hw⟩ := Jost.spans_left (κ := fun i => (k i:ℂ)) (f := fun i => column (v i))
    pot bnd (fun i => pos i) he sol left hu hs eqn
  have hp := positive ha h.le hm
  have hd := D_ne ha h ξ
  intro l
  rw [hw] at l
  exact no_sum hp hd (C (n := n) a ξ) k v pos le forms 1
    (modeTangent_right hp hd 1) (modeTail_ne ha h hp ξ) w (l 1)

theorem twice_of_rhs {ι : Type*} [Fintype ι] {U : ℝ → ι → ι → ℂ} {z : ℂ}
    {u v : FieldVec ι} (pot : Potential U)
    (sm : ∀ i, Smooth (u i)) (c : ∀ i, Continuous (v i)) (eqn : op U z u = v) :
    u ∈ twice ι := by
  intro i
  refine ⟨(sm i).1,(sm i).2,?_⟩
  have e : deriv (deriv (u i)) = fun x => applyV U u i x - z * u i x - v i x := by
    funext x
    rw [← eqn, op, sub_sub_cancel]
  rw [e]
  exact ((continuous_finsetSum _ fun j _ => (pot.cont i j).mul (sm j).1.continuous).sub
    (continuous_const.mul (sm i).1.continuous)).sub (c i)

theorem no_lift (ha : 0 < a) (h : a < n) (hm : 0 < m)
    (reg : Regular n a ξ (mass m n a))
    {u : Profile (2*n)} (hu : u ∈ twice _) (l : L2 u) :
    op (V m (bg n a ξ (mass m n a))) ((mass m n (n-a):ℂ)^2) u ≠
      modeHead a ξ (mass m n a) := by
  intro eqn
  let g := modeTangent (n := n) a ξ (mass m n a)
  obtain ⟨_,eg,sf,sg⟩ := equations ha h hm reg
  have hg : g ∈ twice _ := twice_of_rhs (estimate ha h hm reg).1 sg
    (fun i => (sf i).1.continuous) eg
  have l₁ : u ∈ square _ leftMeasure := fun i => (l i).restrict _
  have l₂ : g ∈ square _ leftMeasure := modeTangent_left_L2 (positive ha h.le hm) reg
  obtain ⟨T,hT⟩ := extension (V m (bg n a ξ (mass m n a))) ((mass m n (n-a):ℂ)^2)
  have hg' := (twice _).sub_mem hu hg
  have sub : T (u-g) = 0 := by
    rw [map_sub, hT u hu, hT g hg, eqn, eg, sub_self]
  have bad := no_correction ha h hm reg hg' ((square _ leftMeasure).sub_mem l₁ l₂)
    ((hT _ hg').symm.trans sub)
  exact bad (by change L2 (g + (u-g)); rwa [add_comm, sub_add_cancel])

end Toda.Pair
