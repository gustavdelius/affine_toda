import RadiusBounds
import Blocks
open Filter Topology MeasureTheory Toda.NN Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]

theorem free_radius_pos (m : Mesh P L) (R : Type) [Fintype R] [DecidableEq R] :
    0 < (spectralRadius ℂ (freeRow m R)).toReal := by
  let G := (freeHalf _).pair (rowLaw m.W R)
  have hc : G.positive := bare_positive (field_pos R 0 m.W).posSemidef
  obtain ⟨s,hp,hs,_⟩ := Pair.vacuum hc ((freeHalf _).k_cont _) zero_lt_one
  change spectralRadius ℂ (freeRow m R) = _ at hs
  rwa [hs,ENNReal.toReal_ofReal hp.le]

def vacuumScale (m : Mesh P L) (g : GasData J R 0) :=
  Real.exp (rowMass m g) / (spectralRadius ℂ (freeRow m R)).toReal

theorem vacuumScale_pos (m : Mesh P L) (g : GasData J R 0) : 0 < vacuumScale m g :=
  div_pos (Real.exp_pos _) (free_radius_pos m R)

theorem vacuumScale_lower (m : Mesh P L) (g : GasData J R 0) :
    1 ≤ vacuumScale m g * (spectralRadius ℂ (rowStep m g)).toReal := by
  have h := comparison_free m g
  rw [Real.exp_neg,inv_mul_le_iff₀ (Real.exp_pos _)] at h
  rw [vacuumScale,div_mul_eq_mul_div,one_le_div (free_radius_pos m R)]
  exact h

theorem vacuumScale_control (m : Mesh P L) (g : GasData J R 0) :
    freeShare m R * ‖(vacuumScale m g : ℂ) • rowStep m g‖^(m.T+1) ≤
      latticeXi m (balancedGas g) Fin.elim0 := by
  rw [norm_smul,Complex.norm_real,Real.norm_eq_abs,abs_of_pos (vacuumScale_pos m g),
    mul_pow,← mul_assoc]
  refine le_trans (le_of_eq ?_) (norm_gas m g)
  rw [freeShare,vacuumScale,div_pow,← Real.exp_nat_mul,scaleFactor,mass_time]
  have hp := (free_radius_pos m R).ne'
  have ht := (freeTrace_spec m R).1.ne'
  field_simp

/-- An embedding and projection, together with the reference mesh and
the number of steps minus one. -/
structure Window (P L : ℝ) [Fact (0 < P)] (R H : Type) [Fintype R] [DecidableEq R]
    [NormedAddCommGroup H] [InnerProductSpace ℂ H] where
  m : Mesh P L
  k : ℕ
  e : Slice (rowLaw m.W R) →L[ℂ] H
  p : H →L[ℂ] Slice (rowLaw m.W R)
  left : ∀ x, p (e x) = x

def Window.cutoff (w : Window P L R H) (g : GasData J R 0) : Cutoff R J H where
  width := w.m.W
  mesh := w.m.a
  mesh_pos := w.m.pos
  steps := w.k
  weight := fun _ => 1
  fugacity := fun i => w.m.fugacity g (0,i)
  charges := g.charge
  hw := fun _ => zero_le_one
  hz := fun i => wick_nonneg _ _ (fun _ => g.nonneg) (0,i)
  scalar := vacuumScale w.m g ^ (w.k+1)
  positive := pow_pos (vacuumScale_pos w.m g) _
  embed := w.e
  project := w.p
  left_inv := w.left

theorem Window.lower (w : Window P L R H) (g : GasData J R 0) :
    1 ≤ (w.cutoff g).radius := by
  have h := one_le_pow₀ (vacuumScale_lower w.m g) (n := w.k+1)
  rw [mul_pow] at h
  exact h

end Toda.OS
