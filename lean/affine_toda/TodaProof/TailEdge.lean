module

public import TodaProof.Tail
public import TodaAnalysis.Domain

/-! The first excluded Taylor coefficient has a nonzero growing part.
The scalar factor is common to the spatial components of one channel. -/
@[expose] public section
noncomputable section
namespace Toda.Asymptotic
open Filter Topology MeasureTheory Complex Toda.Domain

variable {z : ℂ} {ι : Type*}

theorem left_mem {p : ℕ} {q : ℝ → Taylor} (d : Tails z p q) (j : ℕ) :
    MemLp (fun x => (q x).coeff j) 2 leftMeasure :=
  coefficient_mem d.R1 d.expansion d.represents_left j

theorem edge_growth {p : ℕ} {q : ι → ℝ → Taylor} {X : ℂ → ℂ}
    (d : ∀ i, Tails z p (q i)) (dX : ∀ i, (d i).X = X)
    (hx : AnalyticAt ℂ X z) (ho : analyticOrderAt X z = p) :
    ∃ b : ℂ, b ≠ 0 ∧ ∀ i, MemLp (fun x => χ q p i x - b * (d i).G x z) 2 rightMeasure := by
  obtain ⟨g,ga,gn,ge⟩ := hx.analyticOrderAt_eq_natCast.mp ho
  refine ⟨g z, gn, fun i => ?_⟩
  let r := fun x => (d i).u x - (d i).X • (d i).G x
  have ar (x : ℝ) : AnalyticAt ℂ (r x) z :=
    ((d i).expansion x).analyticAt.sub ((d i).factor.smul ((d i).growing x))
  let s := fun x => (ar x).choose
  have hs (x : ℝ) : HasFPowerSeriesAt (r x) (s x) z := (ar x).choose_spec
  have l := coefficient_mem (d i).R2 hs (d i).represents_right p
  have eq (x : ℝ) : χ q p i x - g z * (d i).G x z = (s x).coeff p := by
    obtain ⟨t,ht,_,hd⟩ := Toda.Jordan.initial_zeros (ga.smul ((d i).growing x)) p
    have e := ((d i).expansion x).eq_formalMultilinearSeries_of_eventually ((hs x).add ht) (by
      filter_upwards [ge] with a ha
      change (d i).u x a = (d i).u x a - (d i).X a * (d i).G x a + (a-z)^p * (g a * (d i).G x a)
      rw [dX, ha, smul_eq_mul, mul_assoc, sub_add_cancel])
    rw [χ, e]
    change (s x).coeff p + t.coeff p - _ = _
    change t.coeff p = g z * (d i).G x z at hd
    rw [hd, add_sub_cancel_right]
  simpa only [eq] using l

variable {C : Type*} [Fintype C] [Fintype ι] {κ : C → ℂ} {e : C → ι → ℂ}
  {p : C → ℕ} {q : C → ι → ℝ → Taylor} {X : C → ℂ → ℂ}

theorem edge_independent (d : ∀ c i, Tails z (p c) (q c i))
    (dX : ∀ c i, (d c i).X = X c) (hx : ∀ c, AnalyticAt ℂ (X c) z)
    (ho : ∀ c, analyticOrderAt (X c) z = p c)
    (he : LinearIndependent ℂ e)
    (h : ∀ c i, Tendsto (fun x : ℝ => exp (-(κ c)*x) * (d c i).G x z) atTop (𝓝 (e c i)))
    (hk : ∀ c, 0 < (κ c).re) (a : C → ℂ)
    (l : ∀ i, MemLp ((∑ c, a c • χ (q c) (p c)) i) 2 rightMeasure) :
    ∀ c, a c = 0 := by
  let G := fun c i (x : ℝ) => (d c i).G x z
  choose b hb hr using fun c => edge_growth (d c) (dX c) (hx c) (ho c)
  have mem (i : ι) : MemLp ((∑ c, (a c * b c) • G c) i) 2 rightMeasure := by
    let v := fun c x => a c * (χ (q c) (p c) i x - b c * G c i x)
    have hv : MemLp (fun x => ∑ c, v c x) 2 rightMeasure :=
      memLp_finsetSum Finset.univ (f := v) (fun c _ => (hr c i).const_mul _)
    have eq : (∑ c, (a c * b c) • G c) i =
        (∑ c, a c • χ (q c) (p c)) i - (fun x => ∑ c, v c x) := by
      funext x
      simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Pi.sub_apply, v, mul_sub,
        Finset.sum_sub_distrib, sub_sub_cancel, mul_assoc]
    rw [eq]
    exact (l i).sub hv
  exact fun c => (mul_eq_zero.mp
    (right_independent (f := G) he h hk (fun j => a j * b j) mem c)).resolve_right (hb c)

end Toda.Asymptotic
