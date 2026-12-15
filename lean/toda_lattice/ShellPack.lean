import Minimum
open Real Finset Filter Topology Toda.NN Toda.NN.Grid Toda.Cylinder Toda.Cylinder.Mode
open scoped RealInnerProductSpace
set_option autoImplicit false
noncomputable section
namespace Toda.Cluster.Shell
variable {T W n k q N : ℕ} {P L a : ℝ}

/-- A freely translated cluster. Label zero is the anchor. Each further
label has its own k by k square with a gap of k to the next square. -/
abbrev Code (n q k : ℕ) := (Fin q × Fin q) × (Fin n → Fin k × Fin k)

def off (p : Code n q k) : Fin (n+1) → ℕ × ℕ :=
  Fin.cons (0,0) (fun i => ((p.2 i).1.val,(p.2 i).2.val))

def x (p : Code n q k) (i : Fin (n+1)) := p.1.1.val + (off p i).1
def y (p : Code n q k) (i : Fin (n+1)) := q + p.1.2.val + i.val*(2*k) + (off p i).2

theorem off_lt (hk : 0 < k) (p : Code n q k) (i : Fin (n+1)) :
    (off p i).1 < k ∧ (off p i).2 < k := by
  cases i using Fin.cases with
  | zero => simpa [off] using hk
  | succ j => simp [off]

theorem fit (hk : 0 < k) (hq : (n+1)*(2*k) ≤ q) (p : Code n q k) (i : Fin (n+1)) :
    x p i < 2*q ∧ q ≤ y p i ∧ y p i < 3*q ∧
    y p i ≤ q + p.1.2.val + (n+1)*(2*k) := by
  have h := Nat.mul_le_mul_right (2*k) (show i.val ≤ n by omega)
  have := off_lt hk p i
  rw [Nat.succ_mul n] at hq ⊢
  unfold x y
  omega

theorem gap (hk : 0 < k) (p : Code n q k) {i j : Fin (n+1)} (h : i < j) :
    y p i + k ≤ y p j := by
  have hm := Nat.mul_le_mul_right (2*k) (show i.val+1 ≤ j.val from h)
  rw [Nat.succ_mul] at hm
  have := off_lt hk p i
  unfold y
  omega

def sites (ht : 2*q ≤ T+1) (hw : 4*q ≤ W+1) (hk : 0 < k)
    (hq : (n+1)*(2*k) ≤ q) (p : Code n q k) (i : Fin (n+1)) : Site T W :=
  (⟨x p i,(fit hk hq p i).1.trans_le ht⟩,⟨y p i,by have := fit hk hq p i; omega⟩)

theorem code_injective (ht : 2*q ≤ T+1) (hw : 4*q ≤ W+1) (hk : 0 < k)
    (hq : (n+1)*(2*k) ≤ q) : Function.Injective (sites ht hw hk hq) := by
  rintro ⟨⟨a,b⟩,p⟩ ⟨⟨c,d⟩,r⟩ he
  have h (i : Fin (n+1)) := congrArg (fun u : Site T W => (u.1.val,u.2.val)) (congrFun he i)
  have h0 := h 0
  simp [sites,x,y,off] at h0
  have hac := Fin.ext h0.1
  have hbd := Fin.ext h0.2
  subst c; subst d
  congr 1
  funext i
  have hi := h i.succ
  simp [sites,x,y,off] at hi
  exact Prod.ext (Fin.ext hi.1) (Fin.ext hi.2)

theorem size_read (hn : 1 ≤ n) (hk : 0 < k) (p : Code n q k) :
    y p 0 + 2*k ≤ y p ⟨1,by omega⟩ ∧ y p ⟨1,by omega⟩ < y p 0 + 3*k := by
  have h := off_lt hk p ⟨1,by omega⟩
  simp only [y,Fin.val_zero,Nat.zero_mul,Nat.one_mul,off,Fin.cons_zero] at *
  omega

abbrev Family (n q N : ℕ) := Σ l : Fin N, Code n q (2^l.val)

def pack (ht : 2*q ≤ T+1) (hw : 4*q ≤ W+1) (hq : ∀ l : Fin N, (n+1)*(2*2^l.val) ≤ q)
    (p : Family n q N) := sites ht hw (by positivity) (hq p.1) p.2

theorem pack_injective (hn : 1 ≤ n) (ht : 2*q ≤ T+1) (hw : 4*q ≤ W+1)
    (hq : ∀ l : Fin N, (n+1)*(2*2^l.val) ≤ q) : Function.Injective (pack ht hw hq) := by
  rintro ⟨i,p⟩ ⟨j,r⟩ he
  have h (l : Fin (n+1)) : y p l = y r l :=
    congrArg (fun u : Site T W => u.2.val) (congrFun he l)
  have hp := size_read hn (by positivity) p
  have hr := size_read hn (by positivity) r
  have hh := h 0
  have hh' := h ⟨1,by omega⟩
  have hpow (a b : Fin N) (hab : a < b) : 2^a.val * 2 ≤ (2:ℕ)^b.val := by
    rw [← pow_succ]
    exact Nat.pow_le_pow_right (by decide) hab
  rcases lt_trichotomy i j with e|rfl|e
  · have := hpow i j e
    omega
  · have hpr : p = r := code_injective ht hw (by positivity) (hq i) he
    rw [hpr]
  · have := hpow j i e
    omega

end Toda.Cluster.Shell
