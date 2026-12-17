# Lee–Yang scattering in Lean

The definitions use complex rapidity $z$, complex defect parameter $b$ and $d=i\pi/6$. The formalization proves the functional identities for the explicit amplitudes in Parts I, VII and VIII, including both orientations of transmission. It also proves the finite-product crossing and duality formulas of Part IV.

The references below use the Quarto identifiers of the book.

## Read the proofs

Import `LeeYang` and open `Toda.LeeYang`. Start with [Regular.lean](LeeYang/Regular.lean) for ordinary pointwise statements. The `Reflection` structure states exactly which amplitudes must be continuous for each equation. For instance `(reflection b).bootstrap` needs continuity of $K_b$ at $z,z\pm i\pi/3$ and of $S$ at $2z$. It imposes no conditions on auxiliary blocks.

The proofs first establish equalities for all $z$ in a sufficiently small punctured neighbourhood of **every** complex $p$, written `∀ᶠ z in 𝓝[≠] p, …`. The neighbourhood may depend on $p$ and $b$. This formulation covers coincident zeros and poles. Lean's raw quotient takes value zero at a zero denominator. In particular, $B_0(0)$ as defined by the quotient is zero, while the meromorphic identity is $B_0=1$. The lemma `at_regular` recovers a pointwise equality at any common continuity point. Where no cancellation assumption is needed, the theorem is pointwise from the outset.

### Correspondence with the book

| Book reference | Declarations and scope |
|---|---|
| `eq-blocks` | [Blocks.lean](LeeYang/Blocks.lean) defines $B_x(z)=\sinh((z+xd)/2)/\sinh((z-xd)/2)$. `shift` proves the paired shift identity. `param_neg`, `rapidity_neg`, `period`, `block_crossing`, `block_zero`, `block_six` and `double_block` give the algebra used below. `block_off` proves the needed local nonvanishing. |
| `eq-fx-block` and `eq-lee-yang-smatrix` | [Bulk.lean](LeeYang/Bulk.lean) defines $S=f_{2/3}$ directly from the sinh and sine quotient. `S_blocks` proves $S=-B_2B_4$. `S_unitarity`, `S_crossing` and `S_bootstrap` prove the three bulk equations. [Transmission.lean](LeeYang/Transmission.lean) adds `S_hermitian` and `S_phase`. |
| `eq-ly-reflection` and `prp-ly-reflection` | [Boundary.lean](LeeYang/Boundary.lean) defines `KId` and `K` by their block products. `KId_unitarity`, `KId_crossing` and `KId_bootstrap` treat the identity boundary. `K_unitarity`, `K_crossing` and `K_bootstrap` prove the dressed equations for every complex $b$. `K_zero` and `K_minus_two` give the two specializations. `reflection` and `identity_reflection` combine the pointwise conclusions. |
| Overall sign in `prp-ly-reflection` | `sign_preserves_first_two` gives unitarity and crossing after sign reversal. `wrong_sign` proves failure of the bootstrap on deleted neighbourhoods. `negative_not_reflection` proves failure even with the regularity conditions imposed. |
| `eq-ly-transmission` and `prp-ly-transmission` | `T` and `Tbar` are the two shifts of $S$ by $\mp(3-b)d$. `T_unitarity`, `T_crossing` and `T_bootstrap` have counterparts for `Tbar`. `fusion` proves $\bar T_b K_{\mathbb 1} T_b=K_b$ directly from the block products. `T_period` and `orientation` prove the parameter symmetries. |
| Phase and pole clauses | `transmission_phase` gives modulus one for real rapidities when $\operatorname{Re} b=3+6n$ for any integer $n$, the union of the two stated lines modulo 12. `Tbar_pole` proves meromorphic order $-1$ at $(b+1)d$. |
| `eq-defect-bootstrap` | `excited` proves $S(z+(b+1)d)T_b(z)=T_{b+2}(z)$ and $S(z-(b+1)d)\bar T_b(z)=\bar T_{b+2}(z)$. These are the signs for a pole of the reverse amplitude. |
| Pole counting | [Orders.lean](LeeYang/Orders.lean) gives `block_order`, `bulk_order` and `boundary_order`. `bulk_poles` proves simple poles at $i\pi/3$ and $2i\pi/3$. |
| `eq-b-of-beta`, `eq-blocks` and `eq-an-smatrix` | [Particle.lean](LeeYang/Particle.lean), namespace `Toda.LeeYang.Particle`. `block_formula` rescales the block to $h$. `coupling_dual`, `brace_dual`, `unitarity`, `duality` and `crossing` treat the explicit product. The product uses $\min(a,b)$ terms with step two. `chain_symmetric` and `padded` justify extending the sequence before reversing it. Crossing assumes $h>0$ and $b\le h$, which include the physical species range. |

The results concern the stated scalar functions. They do not identify the physical boundary condition, derive the scattering ansatz from a quantum field theory, establish a bound state's existence from its pole, or verify historical attributions. No book status label has been changed.
