module

public import TodaResolvent.PaisBasis
public import TodaResolvent.RieszWeak
public import TodaResolvent.RieszConvergence
public import TodaResolvent.TraceCount
public import TodaFluctuation.JostContinuation

/-! Net order of the transmission product on a weak Schrödinger graph.
Two approximations share the same scalar limit. The Green meshes supply the
Wronskian normalization. The matrix resolvents supply the logarithmic derivative.
The charge permutation acts on the right frame. -/
@[expose] public section
noncomputable section
namespace Toda.Isolated
open Filter Topology Toda.Riesz Toda.WeakDomain Toda.Wronskian

variable {ι : Type*} [Fintype ι] [DecidableEq ι] {C : Type*} [Fintype C] [DecidableEq C]
  {V : Potential ι} {bar : Equiv.Perm C} {e : C → ι → ℂ} {z : ℂ}
  {X : C → ℂ → ℂ} {d : ℂ → ℂ}

def Sampled (V : Potential ι) (bar : Equiv.Perm C) (e : C → ι → ℂ)
    (w D : ℂ) (X : C → ℂ) : Prop :=
  ∃ (k : ι → ℂ) (κ : C → ℂ) (u v f g : C → Wave ι),
    Jost.Ends C V w k ∧ Jost.Hirota V w κ X bar e u v ∧ (∀ b, 0 < (κ b).re) ∧
    Jost.Frame V w κ e f g ∧ Pais.Charged κ bar e f g D

theorem product (hd : MeromorphicAt d z) (hx : ∀ i, MeromorphicAt (X i) z)
    (h : ∀ᶠ w in 𝓝[≠] z, w.im ≠ 0 → Sampled V bar e w (d w) (fun b => X b w)) :
    d =ᶠ[𝓝[≠] z] (fun w => ∏ b, X b w) := by
  apply Jost.determinant_germ (V := V) (bar := bar) (e := e) hd hx
  filter_upwards [h] with w hw
  intro nw
  obtain ⟨k,κ,u,v,f,g,t,r,p,j,q⟩ := hw nw
  exact ⟨k,κ,u,v,f,g,0,t,r,p,j,Pais.jost_pais_charge p r.charge t.card.symm q⟩

variable {T : Type*} [NormedAddCommGroup T] [NormedSpace ℂ T] [CompleteSpace T]
  {R R₀ : ℂ → State ι →L[ℂ] State ι} {D : ℂ → T}
  {J H : ℕ → Type*} [∀ i, Fintype (J i)] [∀ i, DecidableEq (J i)]
  [∀ i, Fintype (H i)] [∀ i, DecidableEq (H i)] {U : Set ℂ}

theorem net_count (M : Trace.Model T (State ι))
    (res : Resolves (Graph V z) R z) (an : AnalyticAt ℂ R₀ z) (mer : MeromorphicAt R z)
    (cont : ∀ᶠ w in 𝓝[≠] z, ContinuousAt D w)
    (delta : ∀ᶠ w in 𝓝[≠] z, M.op (D w) = R₀ w - R w)
    (A : ∀ i, Matrix (H i) (H i) ℂ) (L : ∀ i, Matrix (J i) (H i) ℂ)
    (B : ∀ i, Matrix (H i) (J i) ℂ) (hu : IsOpen U) (hz : z ∈ U)
    (ha : ∀ᶠ i in atTop, ∀ w ∈ U, (free (A i) w).det ≠ 0)
    (hd : TendstoLocallyUniformlyOn (fun i => perturb (A i) (L i) (B i)) d atTop U)
    (u : ∀ i, H i → State ι) (f : ∀ i, H i → State ι →L[ℂ] ℂ)
    (dual : ∀ i j k, f i j (u i k) = if j = k then 1 else 0)
    (approx : ℂ → ℕ → T)
    (op : ∀ᶠ w in 𝓝[≠] z, ∀ᶠ i in atTop, M.op (approx w i) = embed (u i) (f i)
      ((free (A i) w)⁻¹ - (free (A i + B i * L i) w)⁻¹))
    (lim : ∀ᶠ w in 𝓝[≠] z, Tendsto (approx w) atTop (𝓝 (D w)))
    (nz : ∀ᶠ w in 𝓝[≠] z, d w ≠ 0) (hx : ∀ i, MeromorphicAt (X i) z)
    (h : ∀ᶠ w in 𝓝[≠] z, w.im ≠ 0 → Sampled V bar e w (d w) (fun b => X b w)) :
    ∀ᶠ r in 𝓝[>] (0:ℝ), Set.range (projection R z r) = rootSpace V z ∧
      FiniteDimensional ℂ (space R z r) ∧
      (Module.finrank ℂ (space R z r) : WithTop ℤ) = ∑ i, meromorphicOrderAt (X i) z := by
  have md : MeromorphicAt d z := by
    have ad : DifferentiableOn ℂ d U := by
      refine hd.differentiableOn ?_ hu
      filter_upwards [ha] with i hi
      intro w hw
      exact (((affine_det (A i + B i * L i) w).div (affine_det (A i) w) (hi w hw)).congr_of_eventuallyEq
        (ratio_near (A i) (L i) (B i) (hi w hw))).differentiableWithinAt
    exact (ad.analyticOnNhd hu z hz).meromorphicAt
  have tr : ∀ᶠ w in 𝓝[≠] z, M.tr (D w) = logDeriv d w := by
    filter_upwards [op,lim,nz,mem_nhdsWithin_of_mem_nhds (hu.mem_nhds hz)] with w ew lw nw hw
    exact (log_trace A L B hu hw nw ha hd M u f (approx w) dual ew lw).symm
  filter_upwards [Trace.count X M res an mer cont delta tr md nz hx (product md hx h),
    weak_spectral res mer] with r count sp
  exact ⟨sp.2.1,count.2⟩

end Toda.Isolated
