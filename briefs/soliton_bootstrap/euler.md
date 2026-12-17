# Physical order by a signed Euler count and an affine deficit

15 December 2026 · Codex (GPT-6)

**Scope.** Conditional on the scalar prescription and the generic denominator and folding identifications of [23](angular.md) and [38](head-audit.md). Here use ADE, the adjacent fold and W. The two graded sums for U still apply, but the localized ADE formula below needs a separate argument there.

Use two data for each input. Write $X,Y$ for angular classes as in [GLS.md](mesh.md), and $X_\infty,Y_\infty$ for the sums of Dynkin indecomposables of the **actual highest monomials** of the two affine simples $M,N$. They have the localized classes of $X,Y$. Indeed the mesh relations are the simple-root monomials in this frame and the spectral periods disappear on localization. They need not be obtained by localizing arbitrary representatives of those classes. In G.md the representative complexes were chosen to accomplish exactly this. Write $o$ for the normalized pole order in the indicated direction. Put
$$
 e_l(X,Y)=\dim \operatorname{Hom}(X_\infty,Y_\infty[l]),\quad
 P(X,Y)=\sum_{l\ge1}(-1)^l e_l(X,Y),\qquad
 \delta=e_1(Y,X)-o(M,N)\ge0 .
$$
Thus $P$ is the positive **cohomological degree** part, with its alternating signs. Write $\operatorname{skew}K=K(X,Y)-K(Y,X)$. Then
$$
 \boxed{\displaystyle p=o(M,N)+\operatorname{skew}(\chi^+-P)
  =\operatorname{skew}\chi^+ +e_1(X,Y)
          -\operatorname{skew}\!\left(\sum_{l\ge2}(-1)^l e_l\right)-\delta.} \tag{1}
$$
Here $p$ counts a common zero negatively. There is no division by two. A one-way contact with no higher terms and saturation gives simply $\operatorname{skew}\chi^+$. For the last triality contact of G.md, $e_1(X,Y)=0$, $e_1(Y,X)=1$ and $\delta=0$. In the localized complexes $X_\infty$ has the only cohomological displacement, one shifted injective in degree 1. Higher Ext vanishes using injectivity in the target and projectivity of the other terms. Thus (3) there computes $p$ directly. For arbitrary blocks [41](blocks.md) gives a criterion for $\delta=0$. When it is positive the criterion does not give its size.

## Derivation

By [Fujita, Theorem 3.9, p.15](https://arxiv.org/pdf/1911.12693#page=15) the “pole order of the normalized R-matrix” is the Ext dimension in the order $(H_Q(j,r),H_Q(i,p))$. Use increasing spectral slots towards lower angular shifts. A dual translate on the second object increases its slot by the Coxeter number and conjugates its vertex, hence corresponds to $[1]$ in the derived category. In W this uses the sheet permutation as well. In particular on two single letters the forward and reverse orders at that translate by $j$ are
$$
            a_j=e_{1-j}(Y,X),\qquad b_j=e_{1+j}(X,Y).
$$
These extend additively as **raw** counts over the two highest words. Then [23, (5)–(6)](angular.md) give on single letters
$$
 \operatorname{skew}\Delta=\sum_j(-1)^j(a_j-b_j),\qquad
 \Lambda=\sum_j(-1)^{j+{\bf1}_{j<0}}(a_j+b_j).
$$
Subtract the first expression from the second, halve, and subtract the forward order $a_0$. This leaves exactly $-\operatorname{skew}P$. Thus the universal term $\Lambda-2o$ is $\operatorname{skew}(\Delta-2P)$.

The universal term is additive in each highest monomial. One can see this by taking the highest-weight matrix element before renormalization. The universal scalar on the top line multiplies over constituent pairs, and passes unchanged to the simple highest factor. The rational denominator contributes $2o$ by the degree convention of 23. Equivalently use the linearity in 41, recursion. Raw order dominates $o$ since the normalized product passes to the simple top subquotient. Now substitute into $2p=\operatorname{skew}(2\chi^+-\Delta)+\Lambda$ of 23. The class term cancels, giving (1).

## Independent checks

[signed.py](../soliton_bootstrap_scripts/angular/signed.py) builds the ADE cover on the residue classes, calculates its mesh multiplicities by the ordinary adjacency recurrence and computes $\chi^+$ by the graded order. It compares the first expression in (1) on single letters with a direct Gamma pole and zero count, using endpoints from a separate polynomial inversion in 17. It checks the normalized forward orders as well. The Gamma loop extends to six layers because the largest tested absolute slope is strictly below five Coxeter periods and each elementary endpoint fits inside one. The series on the Ext side is truncated beyond the same bound. [Calculation](../soliton_bootstrap_scripts/angular/signed.py) has 108,480 tests across B,C,F,G in W, including 13,050 nonzero scalar orders beyond one Coxeter period. This check does not verify individual unsaturated deficits. No asymptotic convergence or root-of-unity inference is involved.
