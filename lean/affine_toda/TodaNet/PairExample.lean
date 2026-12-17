module

public import TodaNet.PairCount
public import TodaFluctuation.CyclicProduct

/-! Test cases for the net count. The nonreal part of the sheet has no
surviving zeros. At the positive a₄ collision the total order vanishes. -/
@[expose] public section
noncomputable section
namespace Toda.PairNet
open Toda.CyclicLimit Toda.Classical Complex
variable {h : ℕ} [NeZero h] {m : ℝ} {a : ZMod h} {z : ℂ} {i : Particle h}

omit [NeZero h] in
theorem nonreal_sheet (h : ℕ) (m : ℝ) (hz : z.im ≠ 0) : z ∈ sheet h m := by
  refine Set.mem_iInter.mpr fun i => ?_
  change (particleMass m i.val : ℂ)^2 - z ∈ slitPlane
  refine mem_slitPlane_iff.mpr (Or.inr ?_)
  rw [← ofReal_pow,sub_im,ofReal_im,zero_sub]
  exact neg_ne_zero.mpr hz

theorem nonreal_zero (m : ℝ) (a : ZMod h) (hz : z.im ≠ 0) :
    ∑ i : Particle h, order m a z i = 0 := by
  refine Finset.sum_eq_zero fun j _ => ?_
  have ne : ¬zero m a z j := by
    intro w
    exact hz ((congrArg im (energy_of_rate (i := j) w)).trans (ofReal_im _))
  simp [order,ne]

theorem a4_sheet (hm : 0 < m) : ↑(5/4*m^2:ℝ) ∈ sheet 5 m := by
  refine Set.mem_iInter.mpr fun i => ?_
  change (particleMass m i.val : ℂ)^2 - ↑(5/4*m^2:ℝ) ∈ slitPlane
  rw [← ofReal_pow,← ofReal_sub,ofReal_mem_slitPlane]
  obtain ⟨u,v⟩ := Cyclic.a4_threshold m hm i.val i.property
  exact sub_pos.mpr (u.trans_le v)

theorem a4_zero (hm : 0 < m) :
    ∑ i : Particle 5, order m 1 (↑(5/4*m^2:ℝ)) i = 0 := by
  let b : Particle 5 := ⟨1,by decide⟩
  let c : Particle 5 := ⟨2,by decide⟩
  let d : Particle 5 := ⟨3,by decide⟩
  let e : Particle 5 := ⟨4,by decide⟩
  have all : Finset.univ = ({b,c,d,e} : Finset (Particle 5)) := by
    ext i
    simp only [Finset.mem_univ, true_iff, Finset.mem_insert, Finset.mem_singleton]
    have q : ∀ s : ZMod 5, s ≠ 0 → s = 1 ∨ s = 2 ∨ s = 3 ∨ s = 4 := by decide
    rcases q i.val i.property with u|u|u|u
    · exact Or.inl (Subtype.ext u)
    · exact Or.inr (Or.inl (Subtype.ext u))
    · exact Or.inr (Or.inr (Or.inl (Subtype.ext u)))
    · exact Or.inr (Or.inr (Or.inr (Subtype.ext u)))
  have eq : (fun w => ∏ i : Particle 5, Regular.X m 1 i.val w) =
      Cyclic.energyFactor m (1 : ZMod 5) 1 * Cyclic.energyFactor m (1 : ZMod 5) 2 *
      Cyclic.energyFactor m (1 : ZMod 5) 3 * Cyclic.energyFactor m (1 : ZMod 5) 4 := by
    funext w
    rw [all, Finset.prod_insert (show b ∉ ({c,d,e} : Finset (Particle 5)) by dsimp only [b,c,d,e]; decide),
      Finset.prod_insert (show c ∉ ({d,e} : Finset (Particle 5)) by dsimp only [c,d,e]; decide),
      Finset.prod_insert (show d ∉ ({e} : Finset (Particle 5)) by dsimp only [d,e]; decide),Finset.prod_singleton]
    simp only [x_eq,Pi.mul_apply,mul_assoc,b,c,d,e]
  have v := product_order hm (show (1 : ZMod 5) ≠ 0 by decide) (a4_sheet hm)
  rw [eq,Cyclic.a4_product m hm,← WithTop.coe_natCast,← WithTop.coe_zero,WithTop.coe_inj] at v
  exact_mod_cast v

end Toda.PairNet
