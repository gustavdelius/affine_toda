import SlabCriterion
open Filter Topology Toda.NN Toda.NN.Grid Toda.OS Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Cylinder.Sine.Schedule
local instance : Fact (0 < (1:ℝ)) := ⟨zero_lt_one⟩
variable {L : ℝ} {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  (b c : Schedule L) (g : GasData J R 0)

def interleave : Schedule L where
  t i := if i%2 = 0 then b.t (i/2) else c.t (i/2)
  w i := if i%2 = 0 then b.w (i/2) else c.w (i/2)
  length := b.length
  space i := by split <;> [exact b.space _;exact c.space _]
  grow := by
    apply tendsto_atTop.2
    intro n
    obtain ⟨i,hi⟩ := eventually_atTop.1 (tendsto_atTop.1 b.grow n)
    obtain ⟨j,hj⟩ := eventually_atTop.1 (tendsto_atTop.1 c.grow n)
    filter_upwards [eventually_ge_atTop (2*(i+j))] with k hk
    split
    · exact hi _ (by omega)
    · exact hj _ (by omega)

def onMesh (t w : ℕ) (h : ((w:ℝ)+2)*dt t = L) :=
  lifted (inj w R) (proj w R) (normalizedStep
    (Grid.square (dt_pos t) (by unfold dt; field_simp : ((t:ℝ)+1)*dt t = 1) h) g)

theorem step_eq (i j : ℕ) (ht : b.t i = c.t j) (hw : b.w i = c.w j) :
    (b.rows R).step g i = (c.rows R).step g j := by
  change onMesh g _ _ (b.space i) = onMesh g _ _ (c.space j)
  have he (t w t' w' : ℕ) (p : ((w:ℝ)+2)*dt t = L) (q : ((w':ℝ)+2)*dt t' = L)
      (h : t = t') (k : w = w') : onMesh g t w p = onMesh g t' w' q := by
    subst t' w'
    rfl
  exact he _ _ _ _ _ _ ht hw

theorem grid_compare {U V : ℝ → H R →L[ℂ] H R}
    (hb : GridLimit ((b.rows R).step g) b.t U)
    (hc : GridLimit ((c.rows R).step g) c.t V)
    (f : ℕ → ℕ) (hf : Tendsto f atTop atTop)
    (ht : ∀ i, b.t i = c.t (f i)) (hw : ∀ i, b.w i = c.w (f i))
    {t : ℝ} (hp : 0 ≤ t) : U t = V t := by
  apply ContinuousLinearMap.ext
  intro x
  refine tendsto_nhds_unique (hb.at_time hp x) ?_
  refine ((hc.at_time hp x).comp hf).congr' ?_
  refine Eventually.of_forall fun i => ?_
  simp only [Function.comp_apply,ticks,ht,b.step_eq c g i (f i) (ht i) (hw i)]

theorem grid_unique (hq : ∀ j, ‖g.charge j‖^2 < 4*Real.pi)
    (hd : (b.interleave c).SlabDensities g)
    {U V : ℝ → H R →L[ℂ] H R} (hb : GridLimit ((b.rows R).step g) b.t U)
    (hc : GridLimit ((c.rows R).step g) c.t V) {t : ℝ} (hp : 0 ≤ t) : U t = V t := by
  obtain ⟨Z,hZ⟩ := (b.interleave c).grid_of_densities g hq hd
  have hf (k : ℕ) : Tendsto (fun i : ℕ => 2*i+k) atTop atTop := by
    apply tendsto_atTop.2
    intro n
    filter_upwards [eventually_ge_atTop n] with i hi
    omega
  refine (b.grid_compare _ g hb hZ _ (hf 0) ?_ ?_ hp).trans
    (c.grid_compare _ g hc hZ _ (hf 1) ?_ ?_ hp).symm
  all_goals
    intro i
    simp only [interleave]
    split <;> first | omega | congr 1; omega

end Toda.Cylinder.Sine.Schedule
