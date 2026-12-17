import TimeClusters
open Filter Topology
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer

variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
  {A : ℕ → H →L[ℂ] H} {q : ℕ → ℕ}

def SampleLimit (A : ℕ → H →L[ℂ] H) (q : ℕ → ℕ) (t : ℝ) (x y : H) :=
  ∀ f k : ℕ → ℕ, Tendsto f atTop atTop → (∀ j, 0 < k j) →
    Tendsto (fun j => (k j:ℝ)*dt (q (f j))) atTop (𝓝 t) →
    Tendsto (fun j => (A (f j)^k j) x) atTop (𝓝 y)

namespace TightRows
variable (b : TightRows A q)
include b

theorem reindex {g : ℕ → ℕ} (hg : Tendsto g atTop atTop) : TightRows (A ∘ g) (q ∘ g) := by
  obtain ⟨C,hC⟩ := b.bound
  refine ⟨b.grow.comp hg,?_,⟨C,fun i => hC (g i)⟩,?_⟩
  · exact fun f k x v hf => b.zero (g ∘ f) k x v (hg.comp hf)
  · exact fun f k t hf => b.smooth (g ∘ f) k t (hg.comp hf)

theorem point_limit {t : ℝ} (ht : 0 < t) (x : H) (p : ℕ → PositiveRat)
    (hp : ∀ n, ((p n).val:ℝ) < t) (hl : Tendsto (fun n => ((p n).val:ℝ)) atTop (𝓝 t))
    {d z : ℕ → H} (hd : Tendsto d atTop (𝓝 x))
    (hz : ∀ n, Tendsto (fun j => (A j ^ sample q (p n).val j) (d n)) atTop (𝓝 (z n))) :
    ∃ y, SampleLimit A q t x y := by
  have h := sample_time b.grow ht
  obtain ⟨K,hK,hb⟩ := (b.smooth id (sample q t) t tendsto_id
    (fun _ => Nat.succ_pos _) ht h).orbit x
  obtain ⟨y,_,g,hg,hy⟩ := hK.tendsto_subseq (x := fun j => (A j ^ sample q t j) x) hb
  have hs : Tendsto z atTop (𝓝 y) := b.identify (k := sample q t ∘ g) hg.tendsto_atTop hp hl hd
    (fun n => (hz n).comp hg.tendsto_atTop) (h.comp hg.tendsto_atTop) hy
  refine ⟨y,fun f k hf hk hu => ?_⟩
  obtain ⟨D,hD,hv⟩ := (b.smooth f k t hf hk ht hu).orbit x
  refine tendsto_of_subseq_tendsto fun a ha => ?_
  obtain ⟨w,_,r,hr,hw⟩ := hD.tendsto_subseq (x := fun j => (A (f (a j)) ^ k (a j)) x)
    (fun j => hv (a j))
  have he := ha.comp hr.tendsto_atTop
  have hi : Tendsto z atTop (𝓝 w) := b.identify (k := k ∘ a ∘ r) (hf.comp he) hp hl hd
    (fun n => (hz n).comp (hf.comp he)) (hu.comp he) hw
  rw [tendsto_nhds_unique hs hi]
  exact ⟨r,hw⟩

theorem operator_limit {t : ℝ} (ht : 0 < t) (h : ∀ x, ∃ y, SampleLimit A q t x y) :
    ∃ U : H →L[ℂ] H, ∀ x, SampleLimit A q t x (U x) := by
  choose T hT using h
  have hs := sample_time b.grow ht
  have hl (x) : Tendsto (fun i => (A i ^ sample q t i) x) atTop (𝓝 (T x)) :=
    hT x id _ tendsto_id (fun _ => Nat.succ_pos _) hs
  let D : H →ₗ[ℂ] H :=
    { toFun := T
      map_add' := fun x y => tendsto_nhds_unique (hl (x+y)) (by
        simpa only [map_add] using (hl x).add (hl y))
      map_smul' := fun c x => tendsto_nhds_unique (hl (c • x)) (by
        simpa only [map_smul,RingHom.id_apply] using (hl x).const_smul c) }
  obtain ⟨C,hC⟩ := b.bound
  have hn (x) : ‖D x‖ ≤ Real.exp (C*t) * ‖x‖ := by
    refine le_of_tendsto_of_tendsto (hl x).norm
      (((Real.continuous_exp.tendsto _).comp (hs.const_mul C)).mul_const ‖x‖)
      (Eventually.of_forall fun i => ?_)
    exact ((A i ^ sample q t i).le_opNorm x).trans
      (mul_le_mul_of_nonneg_right (hC _ _) (norm_nonneg _))
  exact ⟨D.mkContinuous _ hn,hT⟩

theorem extract {D : Type} [Countable D] (v : D → H)
    (hd : ∀ x : H, ∃ d : ℕ → D, Tendsto (v ∘ d) atTop (𝓝 x)) :
    ∃ g : ℕ → ℕ, StrictMono g ∧ ∃ U : ℝ → H →L[ℂ] H, U 0 = 1 ∧
      ∀ t : ℝ, 0 < t → ∀ x, SampleLimit (A ∘ g) (q ∘ g) t x (U t x) := by
  classical
  obtain ⟨g,hg,h⟩ := sample_subsequence (q := q) (A := A) v (fun t ht =>
    b.smooth id _ t tendsto_id (fun _ => Nat.succ_pos _) ht (sample_time b.grow ht))
  have hb := b.reindex hg.tendsto_atTop
  have he (t : ℝ) : ∃ U : H →L[ℂ] H, (t = 0 → U = 1) ∧
      (0 < t → ∀ x, SampleLimit (A ∘ g) (q ∘ g) t x (U x)) := by
    by_cases ht : 0 < t
    · have hv (x : H) : ∃ y, SampleLimit (A ∘ g) (q ∘ g) t x y := by
        obtain ⟨d,hd'⟩ := hd x
        obtain ⟨p,hp,hl⟩ := below t ht
        choose z hz using fun n => h (p n) (d n)
        exact hb.point_limit ht x p hp hl hd' (z := z) hz
      obtain ⟨U,hU⟩ := hb.operator_limit ht hv
      exact ⟨U,fun h0 => False.elim (ht.ne' h0),fun _ => hU⟩
    exact ⟨1,fun _ => rfl,fun h' => False.elim (ht h')⟩
  choose U hu hv using he
  exact ⟨g,hg,U,hu 0 rfl,hv⟩

end TightRows
end Toda.Transfer
