# Two one-dimensional lift tests in W and an image freeness lemma in U

15 December 2026 · Codex (GPT-6)

## Ground contacts

**Verdict.** In the graded polynomial model the acute exceptional ground contact lifts to a unique nonsplit triangle up to endpoint scalings. Its crossed partner has no such ordered lift for these particular ground letters. Neither assertion fixes stability, physical channel selection or residue sign.

Use [orbit.md](period.md) with $X=x^n\tau^k P_i$, $Y=P_j$, $1\le k<r$ and $0\le j-i+2k\le h$. Working over the polynomial order $H$, set
$$
 L=\dim\operatorname{Hom}(X,Y),\quad
 E=\dim\operatorname{Hom}(Y,X[1]),\quad
 o=\dim\operatorname{Hom}(Y_\infty,X_\infty[1]).
$$
The unshifted module $\tau^{-k}P_j$ computes the first Hom. For the reverse use $M_{-k}=-M_{k-1}^*$ and the single cohomology result in [orbit.md](period.md). Localization makes all multiples of the central parameter degree available. Thus
$$
 L=\sum_{s\ge0}[x^{n-se}]M_{k,ij},\qquad
 E=\sum_{s\ge0}[x^{n+se}]M_{k-1,ij},\qquad
 o=\sum_{s\in\mathbb Z}[x^{n+se}]M_{k-1,ij}.
$$
Only Hom in the first direction and Ext in the reverse occur. With the fundamental normalized order $o$ this gives $p=L+E$ by [40, (1)](euler.md). Here $p$ is the maximal order of the physical matrix including the prescribed scalar.

For F take the fixed terminal $i=j=4$ in short-first numbering, the 79. At $k=3$ both $M_{2,44}$ and $M_{3,44}$ equal $x+x^2$. So $(L,E,o)$ equals
$$
 (0,1,1)\ (n\le0),\qquad(1,1,1)\ (n=1,2),\qquad (1,0,1)\ (n\ge3).
$$
The acute 729 series sits at $3w+(1-\ell)/2$ with $\ell\ge1$ and positive angle, so $n=1-\ell\le0$. Its reflection about $T/2$ has $n'=3-n\ge3$.

For G take $i=j=2$, the 29. The three polynomials $M_{k,22}$ from $k=0$ are
$$
 1+x+x^2,\quad 1+2x+2x^2+x^3,\quad x+x^2+x^3.
$$
At $k=1$, $w-\ell/3>0$, $\ell\ge1$, one has $n=-\ell<0$ and $(0,1,1)$. Its reflection at $k=2$ has $n'=3-n\ge4$, giving $(1,0,2)$. Thus the physical crossed pole is simple although the localized normalized order is two.

In each direct case the ordered Ext maps isomorphically to the single ADE line by injectivity. Each nonzero point is generic, and their cones agree up to isomorphism. This lifts the generic ADE extension behind the fundamental exchange in stage 37, without identifying the lifted object with a direct sum over the polynomial ring. The vanishing at the crossed point excludes a nonsplit triangle on those ordered ground arguments. Other physical factorizations or rescatterings are outside this argument.

[contacts.py](../soliton_bootstrap_scripts/angular/contacts.py) checks the dimensions against the independently built ADE covers and tests the U reciprocity identity. See [contacts.py](../soliton_bootstrap_scripts/angular/contacts.py) and [matrix.py](../soliton_bootstrap_scripts/angular/matrix.py).

## A consequence of the U skew derivative

Let a matrix of homogeneous paths $\gamma$ in $\ker\partial$ give a homogeneous right multiplication map between sums of shifted left $\Pi$-projectives as in skew.md. Then its **kernel, image and cokernel** are locally free over all vertex rings, at every specialization of the matrix coefficients preserving horizontality. Indeed $\partial(p\gamma)=\partial(p)\gamma$ entrywise, so all three inherit $\partial$, as well as left multiplication by $\epsilon_i$. On each long row the relations
$$
 \partial^e=\epsilon_i^e=0,\qquad
 \partial\epsilon_i-\zeta\epsilon_i\partial=1
$$
give the graded direct sum of $\epsilon_i^a\ker\partial$ for $0\le a<e$ by the same highest derivative proof as in skew.md. On short rows the vertex ring is the field. Consequently the graded rank polynomial on row $i$ is divisible by $1+z^2+\dots+z^{2(d_i-1)}$ with nonnegative quotient, also after reversing grades. This explains the nonnegative division step of [43](../soliton_bootstrap_scripts/paths/active.py) for these maps. It does not establish that the resulting root multiplicities give the affine highest word.
