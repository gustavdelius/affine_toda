import ShellPack
open Real Finset Filter Topology Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster.Shell
variable {T W n k q N : ℕ} {P L a : ℝ}

theorem metric (ha : 0 < a) (u v : Site T W) :
    |(u.2.val:ℝ) - v.2.val| * a ≤ periodicDist a u v ∧
    periodicDist a u v ≤ (|(u.1.val:ℝ) - v.1.val| + |(u.2.val:ℝ) - v.2.val|) * a := by
  have ht : dist (timeCoord a u.1) (timeCoord a v.1) ≤ |(u.1.val:ℝ)-v.1.val| * a := by
    rw [timeCoord,timeCoord,dist_eq_norm,← AddCircle.coe_sub,← sub_mul]
    refine (QuotientAddGroup.norm_mk_le_norm (m := ((u.1.val:ℝ)-v.1.val)*a)).trans_eq ?_
    rw [Real.norm_eq_abs,abs_mul,abs_of_pos ha]
  rw [periodicDist,WithLp.prod_dist_eq_of_L2]
  let t := dist (timeCoord a u.1) (timeCoord a v.1)
  let z := |(u.2.val:ℝ) - v.2.val| * a
  change z ≤ √(t^2 + dist (((u.2.val:ℝ)+1)*a) (((v.2.val:ℝ)+1)*a)^2) ∧
    √(t^2 + dist (((u.2.val:ℝ)+1)*a) (((v.2.val:ℝ)+1)*a)^2) ≤ _
  rw [Real.dist_eq,← sub_mul,add_sub_add_right_eq_sub,abs_mul,abs_of_pos ha,add_mul]
  have ht' : 0 ≤ t := dist_nonneg
  have hz : 0 ≤ z := by unfold z; positivity
  constructor
  · exact (Real.sqrt_sq hz).symm.le.trans (sqrt_le_sqrt (le_add_of_nonneg_left (sq_nonneg t)))
  refine le_trans ?_ (add_le_add_left ht z)
  change √(t^2+z^2) ≤ t+z
  exact sqrt_le_iff.mpr ⟨by positivity,by nlinarith⟩

def spanFactor (n : ℕ) : ℝ := 1 + (n+1 : ℝ)*2

theorem separation (ha : 0 < a) (ht : 2*q ≤ T+1) (hw : 4*q ≤ W+1) (hk : 0 < k)
    (hq : (n+1)*(2*k) ≤ q) (p : Code n q k) (i j : Fin (n+1)) (hij : i ≠ j) :
    let u := sites ht hw hk hq p
    k*a ≤ max (periodicDist a (u i) (u j)) a ∧
    max (periodicDist a (u i) (u j)) a ≤ spanFactor n * (k*a) := by
  intro u
  have hi := fit hk hq p i
  have hj := fit hk hq p j
  have hx : |(x p i:ℝ) - x p j| ≤ k := by
    have h1 := off_lt hk p i
    have h2 := off_lt hk p j
    rw [abs_sub_le_iff]
    constructor <;> rw [sub_le_iff_le_add] <;> norm_cast <;> unfold x <;> omega
  have hy : |(y p i:ℝ) - y p j| ≤ ((n:ℝ)+1)*(2*k) := by
    rw [abs_sub_le_iff]
    have lower (l : Fin (n+1)) : q + p.1.2.val ≤ y p l := by unfold y; omega
    have li := lower i
    have lj := lower j
    constructor <;> rw [sub_le_iff_le_add] <;> norm_cast <;> omega
  have hy' : (k:ℝ) ≤ |(y p i:ℝ) - y p j| := by
    rcases lt_or_gt_of_ne hij with h|h
    · rw [abs_sub_comm]
      exact le_trans ((le_sub_iff_add_le').mpr (by exact_mod_cast gap hk p h)) (le_abs_self _)
    exact le_trans ((le_sub_iff_add_le').mpr (by exact_mod_cast gap hk p h)) (le_abs_self _)
  obtain ⟨h1,h2⟩ := metric ha (u i) (u j)
  refine ⟨((mul_le_mul_of_nonneg_right hy' ha.le).trans h1).trans (le_max_left _ _),
    max_le (h2.trans ((mul_le_mul_of_nonneg_right (add_le_add hx hy) ha.le).trans_eq ?_)) ?_⟩
  · unfold spanFactor; ring
  have h : (1:ℝ) ≤ k := by exact_mod_cast (show 1 ≤ k from hk)
  exact le_trans (le_mul_of_one_le_left ha.le h)
    (le_mul_of_one_le_left (by positivity) (by unfold spanFactor; exact le_add_of_nonneg_right (by positivity)))

theorem clearance_bound (ha : 0 < a) (ht : 2*q ≤ T+1) (hw : 4*q ≤ W+1) (hk : 0 < k)
    (hq : (n+1)*(2*k) ≤ q) (p : Code n q k) (i : Fin (n+1)) :
    q*a ≤ wall a (sites ht hw hk hq p i) := by
  have h := fit hk hq p i
  apply mul_le_mul_of_nonneg_right _ ha.le
  change (q:ℝ) ≤ min ((y p i:ℝ)+1) ((W:ℝ)+2-((y p i:ℝ)+1))
  apply le_min
  · exact_mod_cast (show q ≤ y p i+1 by omega)
  rw [le_sub_iff_add_le]
  exact_mod_cast (show q+(y p i+1) ≤ W+2 by omega)

end Toda.Cluster.Shell
