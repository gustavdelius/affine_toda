import Collective
import GridVacuum
import WickBlocks
open Filter Topology Toda.NN Toda.Cylinder Toda.Transfer
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {A : ℕ → H →L[ℂ] H} {q : ℕ → ℕ} {U : ℝ → H →L[ℂ] H}

theorem GridLimit.norm_one (h : GridLimit A q U) {S : H →L[ℂ] H}
    (hi : Function.Involutive S)
    (hs : ∀ i x y, inner ℂ (A i x) (S y) = inner ℂ x (S (A i y)))
    (hc : Collective (fun i => A i ^ (q i+1))) :
    Tendsto (fun i => A i ^ (q i+1)) atTop (𝓝 (U 1)) := by
  refine collective_norm hc ?_ hi ?_ (h.reflects hs 1 zero_le_one)
  · intro x
    apply h.strong id (fun i => q i + 1) (fun _ => x) _ _ tendsto_id _ tendsto_const_nhds
    apply tendsto_const_nhds.congr'
    refine Eventually.of_forall fun i => ?_
    simp only [id_eq,Nat.cast_succ,dt,one_div,mul_inv_cancel₀ (by positivity : (q i:ℝ)+1 ≠ 0)]
  · intro i
    have hm (k : ℕ) (x y : H) : inner ℂ ((A i^k) x) (S y) =
        inner ℂ x (S ((A i^k) y)) := by
      induction k generalizing y with
      | zero => simp
      | succ k ih =>
        calc
          _ = inner ℂ (A i ((A i^k) x)) (S y) := by rw [pow_succ']; rfl
          _ = inner ℂ x (S ((A i^k) (A i y))) := (hs i _ _).trans (ih _)
          _ = _ := by rw [pow_succ]; rfl
    exact hm _

end Toda.Transfer

namespace Toda.OS
variable {P L : ℝ} [Fact (0 < P)] {J R : Type} [Fintype J] [Fintype R] [DecidableEq R]
  {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {U : ℝ → H →L[ℂ] H} {S : H →L[ℂ] H}

/-- Each elementary block has physical duration 1/(q i + 1).
It can itself contain several lattice rows. -/
theorem grid_wick [Nontrivial H] (w : ℕ → Window P L R H) (g : GasData J R 0) (q : ℕ → ℕ)
    (hd : ∀ i, (((w i).k:ℝ)+1) * (w i).m.a = dt (q i))
    (hs : ∀ x y, inner ℂ x (S y) = inner ℂ (S x) y) (hi : Function.Involutive S)
    (hp : ∀ i, ((w i).cutoff g).compatible S)
    (hl : GridLimit (fun i => ((w i).cutoff g).op) q U)
    (hc : Collective (fun i => ((w i).cutoff g).op ^ (q i+1))) :
    Evolution U ∧ Reflects U S ∧
    ∃ (E₀ : ℝ) (v : H), E₀ ≤ 0 ∧ ‖v‖ = 1 ∧
      Tendsto (fun i => ((w i).cutoff g).energy (dt (q i))) atTop (𝓝 E₀) ∧
      (v,(E₀:ℂ) • v) ∈ (hamiltonian U).graph ∧
      ∀ (E : ℂ) (x : H), x ≠ 0 → (x,E • x) ∈ (hamiltonian U).graph → E₀ ≤ E.re := by
  let b := fun i => (w i).cutoff g
  have hb (i : ℕ) := (b i).block_balance S hs (hp i)
  have hm (i : ℕ) : Leading (b i).op (b i).radius := by
    obtain ⟨hk,hr,he⟩ := (b i).spectral_data
    exact ⟨hr,(hk.hasEigenvalue_iff_mem_spectrum (Complex.ofReal_ne_zero.mpr hr.ne')).mpr he,
      (b i).block_max⟩
  obtain ⟨E,v,he,hv,ht,hg,hmin⟩ := hl.vacuum (fun i => (b i).spectral_data.1)
    hm (fun i => (w i).lower g) (hl.norm_one hi hb hc)
  refine ⟨hl.evolution,hl.reflects hb,E,v,he,hv,ht.congr' (Eventually.of_forall fun i => ?_),hg,hmin⟩
  change -((q i:ℝ)+1) * Real.log (b i).radius = (b i).energy _
  rw [(b i).energy_eq (hd i),dt,one_div,div_inv_eq_mul]
  ring

end Toda.OS
