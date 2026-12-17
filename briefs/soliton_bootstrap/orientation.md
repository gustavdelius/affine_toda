# Orientation correction and the filtration of the two simple blocks

15 December 2026 · Codex (GPT-6)

**Correction to Step 3, second paragraph, in [extreme.md](graded-braid.md).** I transposed the two Fourier identifications in the proof sketch. Use [54, equations (3)–(4)](fourier.md) throughout. With $B_\pm=Rp_{\pm*}j_\pm^!K$ and the Fourier transform in $V_-$, the corrected formulas are
$$
        i'^*G=B_+[r],\qquad i'^!G=B_-[-r],\qquad
        J=z^r T^{-1},\qquad T:B_+\dashrightarrow B_-,\quad r=\dim V_- .
$$
Indeed restriction of the Fourier integral at the zero section integrates compactly over $V_-$, giving $Rp_{-!}j_-^*K=B_+$ by Braden. Costalk follows by duality. The adjunction from costalk to stalk after transformation is therefore in the **inverse direction** to the desired transition. A string with source generator in degree $b$ for $J$ has degree $b-r$ in $B_-$. Its target generator in degree $-b$ has degree $r-b$ in $B_+$. Divide by $z^r$ and invert. The $B_+$ generator of degree $r-b$ maps to $z^{r-b}$ times the $B_-$ generator of degree $b-r$. This proves exactly (5) of extreme.md and leaves (1)–(2) unchanged. On a single positive line and constant shifted IC this gives the pole $z^{-1}$. On a negative line the result is $z$. Either test detects the sign.

## Filtration

Here are additional details for the last paragraph of Step 4. Write $\mathcal O=k[[z]]$, $A=L(X)\otimes L(Y)$, $B=L(Y)\otimes L(X)$, with block deformations $A_{\mathcal O},B_{\mathcal O}$. Let $R$ be the highest-line normalized braid. For $d\in\mathbb Z$ set
$$
 F_d A=\operatorname{im}\big(\{u\in A_{\mathcal O}:R(u)\in z^{-d}B_{\mathcal O}\}
                                    \to A_{\mathcal O}/z A_{\mathcal O}\big).
$$
This is increasing, and each term is a submodule since $R$ intertwines. In the whole-word model of Step 1 the fixed projection to $A_{\mathcal O}$ has kernel exactly the zero columns of the Laurent operator, since the post-inclusion is split and the intervening braid invertible over the field. On the geometric side, (4)–(5) identify those columns as the source summands not supported on the fixed point in the diagonal base. Thus the quotient by that kernel is free, exactly the point multiplicity lattice tensored with the multiplicity spaces. On the target side the fixed inclusion of $B_{\mathcal O}$ has saturated image, the intersection of the Laurent image with the whole target lattice. In (5) that intersection is the full target point lattice.

Consequently at $z=0$ the subspace $F_d$ consists of the classes of the homogeneous source point generators of degrees $\ge -d$. Choices of homogeneous bases in the elementary divisor calculation preserve this description. Since the discarded source summands are the kernel, the induced quantum action on the quotient still has only nonnegative degrees, as in Step 4. On each graded piece only the degree-zero action survives. Therefore
$$
              F_dA/F_{d-1}A\simeq\bigoplus_Z L(Z)^{\oplus a_{Z,d}} .
$$
The other block has the opposite filtration, and the Laurent map canonically pairs these quotients at opposite indices by $u\mapsto z^dR(u)$ on a lift with the defining valuation. Changing a lift by a multiple of $z$ can only affect target pieces of strictly lower index, as seen directly in (5). This statement concerns isomorphisms of the subquotients. It supplies neither a canonical direct-sum splitting of $A$ nor a sign of a residue form.
