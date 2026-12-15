module

public import TodaResolvent.RieszFinite
public import TodaResolvent.Trace

/-! From convergence in a trace norm to the infinite-dimensional logarithmic derivative. -/
@[expose] public section
noncomputable section
namespace Toda.Riesz

open Filter Topology
variable {E T : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]
  [NormedAddCommGroup T] [NormedSpace ℂ T]

def embed {ι : Type*} [Fintype ι] (u : ι → E) (f : ι → E →L[ℂ] ℂ)
    (Q : Matrix ι ι ℂ) : E →L[ℂ] E :=
  ∑ j, ∑ k, Q j k • (f k).smulRight (u j)

theorem embedded_trace {ι : Type*} [Fintype ι] [DecidableEq ι]
    (M : Toda.Trace.Model T E) (u : ι → E) (f : ι → E →L[ℂ] ℂ)
    (dual : ∀ j k, f j (u k) = if j = k then 1 else 0)
    (Q : Matrix ι ι ℂ) {a : T} (op : M.op a = embed u f Q) :
    M.tr a = Q.trace := by
  choose C e t using fun j k => M.rankOne (u j) (f k)
  have r (j k) : M.op (C j k) = (f k).smulRight (u j) :=
    ContinuousLinearMap.ext (e j k)
  have eq : a = ∑ j, ∑ k, Q j k • C j k := by
    apply M.injective
    simp only [op, embed, map_sum, map_smul, r]
  rw [eq]
  simp [map_sum, t, dual, Matrix.trace, Matrix.diag_apply]

theorem log_trace {β : Type*} {J H : β → Type*} [∀ i, Fintype (J i)]
    [∀ i, DecidableEq (J i)] [∀ i, Fintype (H i)] [∀ i, DecidableEq (H i)]
    {l : Filter β} [l.NeBot]
    (A : ∀ i, Matrix (H i) (H i) ℂ) (L : ∀ i, Matrix (J i) (H i) ℂ)
    (B : ∀ i, Matrix (H i) (J i) ℂ) {U : Set ℂ} {d : ℂ → ℂ} {w : ℂ}
    (hu : IsOpen U) (hw : w ∈ U) (hn : d w ≠ 0)
    (ha : ∀ᶠ i in l, ∀ z ∈ U, (free (A i) z).det ≠ 0)
    (hd : TendstoLocallyUniformlyOn (fun i => perturb (A i) (L i) (B i)) d l U)
    (M : Toda.Trace.Model T E) (u : ∀ i, H i → E) (f : ∀ i, H i → E →L[ℂ] ℂ)
    (approx : β → T) {D : T} (dual : ∀ i j k, f i j (u i k) = if j = k then 1 else 0)
    (op : ∀ᶠ i in l, M.op (approx i) = embed (u i) (f i)
      ((free (A i) w)⁻¹ - (free (A i + B i * L i) w)⁻¹))
    (lim : Tendsto approx l (𝓝 D)) : logDeriv d w = M.tr D := by
  apply tendsto_nhds_unique (finite_limit A L B hu hw hn ha hd)
  apply (M.tr.continuous.continuousAt.tendsto.comp lim).congr'
  filter_upwards [op] with i hi
  exact embedded_trace M (u i) (f i) (dual i) _ hi

end Toda.Riesz
