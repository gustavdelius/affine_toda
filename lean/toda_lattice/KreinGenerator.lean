import DualGraph
open Filter Topology Set Toda.Cylinder
set_option autoImplicit false
noncomputable section
namespace Toda.Transfer
variable {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
  {U : ℝ → H →L[ℂ] H} {S : H →L[ℂ] H}

theorem dense_domain (h : Evolution U) (hs : Reflects U S) (hi : Function.Involutive S) :
    (hamiltonian U).domain.topologicalClosure = ⊤ := by
  rw [Submodule.topologicalClosure_eq_top_iff,Submodule.eq_bot_iff]
  intro x hx
  have hp : (0,S x) ∈ (hamiltonian U).graph := by
    apply (krein_graph h hs hi _ _).mpr
    intro y z hy
    rw [map_zero,inner_zero_right,hi,hx y (LinearPMap.mem_domain_of_mem_graph hy)]
  have he := (hamiltonian U).graph_fst_eq_zero_snd hp rfl
  exact hi.injective (he.trans (map_zero S).symm)

theorem closed_generator (h : Evolution U) (hs : Reflects U S) (hi : Function.Involutive S) :
    (hamiltonian U).IsClosed := by
  apply isClosed_of_closure_subset
  rintro ⟨y,z⟩ hy
  apply (krein_graph h hs hi y z).mpr
  intro x w hx
  have hc : IsClosed {p : H × H | inner ℂ w (S p.1) = inner ℂ x (S p.2)} :=
    isClosed_eq (by fun_prop) (by fun_prop)
  exact closure_minimal (s := ((hamiltonian U).graph : Set (H × H)))
    (fun _ hp => graph_symmetry hs hp x w hx) hc hy

variable {R J : Type} [Fintype R] [DecidableEq R] [Fintype J]

theorem reflects_limit (h : Evolution U) (a : Approximation R J U)
    (hs : ∀ x y, inner ℂ x (S y) = inner ℂ (S x) y) (hi : Function.Involutive S)
    (hp : ∀ n i, (a.b n i).compatible S) : Reflects U S := by
  have hb (n : ℕ) := krein_form S _ hi
    (Cutoff.limit_adjoint (a.b n) S hs hi (hp n) (a.limit n))
  have hm (n k : ℕ) (x y : H) : inner ℂ ((U (dt n)^k) x) (S y) =
      inner ℂ x (S ((U (dt n)^k) y)) := by
    induction k generalizing y with
    | zero => simp
    | succ k ih =>
      calc
        _ = inner ℂ (U (dt n) ((U (dt n)^k) x)) (S y) := by rw [pow_succ']; rfl
        _ = inner ℂ x (S ((U (dt n)^k) (U (dt n) y))) := (hb n _ _).trans (ih _)
        _ = _ := by rw [pow_succ]; rfl
  intro t ht x y
  let k := fun n : ℕ => ⌊t*((n:ℝ)+1)⌋₊
  let s := fun n => (k n:ℝ) * dt n
  have hl (v : H) := h.joint s (fun _ => v) t v
    (fun n => mul_nonneg (Nat.cast_nonneg _) (dt_pos n).le) (mesh_approx t ht) tendsto_const_nhds
  refine tendsto_nhds_unique_of_eventuallyEq ((hl x).inner tendsto_const_nhds)
    (tendsto_const_nhds.inner (S.continuous.continuousAt.tendsto.comp (hl y)))
    (Eventually.of_forall fun n => ?_)
  change inner ℂ (U (s n) x) (S y) = inner ℂ x (S (U (s n) y))
  unfold s
  rw [iterate_time h,hm]

end Toda.Transfer
