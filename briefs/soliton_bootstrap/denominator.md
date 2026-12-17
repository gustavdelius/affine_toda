# Computing the ordered denominator by the T-system

15 December 2026 · Codex (GPT-6)

**Verdict.** Correct under the standard seed and degree assumptions of [heads.md](heads.md). This is a second calculation using the ordered degree, without taking a determinant. The general KR denominator problem is already addressed in [Cao, Fujita and Murakami, Theorem 6.27](https://arxiv.org/pdf/2609.08781#page=66). The point here is an independent recurrence, usable for products of prefixes and in the same spectral coordinates as the proposed head algorithm.

Use untwisted coordinates, with the earlier algebraic slot as the first argument. Fix a cluster monomial $S$ made up of prefix KR boxes of a compatible interval, with highest multiplicities $m(j,p)$. Put
$$
 D(j,a,b)=o(S,j[a,b])
$$
for the normalized second-over-first denominator at the contact. The second box is shifted as a unit. For empty boxes or prefixes $D=0$. With $l=a-2d_j$ still in the interval, the rule is
$$
 D(j,a,b)+D(j,l,b-2d_j)
 =\max\left\{
 D(j,l,b)+D(j,a,b-2d_j),\
 \sum_{C\in\mathcal C}D(C)+m(j,l)-m(j,b)
 \right\}.                                                    \tag{1}
$$
Here $\mathcal C$ is the collection of neighbouring boxes of the $j[l,b]$ exchange described in [heads.md](heads.md) and grouped by the actual residues modulo $2d_k$. All right endpoints of the side boxes lie strictly below $b$, and the big box on the first arm starts earlier. This gives a terminating recursion.

**Derivation.** Use the extremal formula of [Cao, Theorem 5.16(i)](https://arxiv.org/pdf/2306.11438#page=33) against the fixed monomial $S$. The maximum of the linear functional on Laurent support is additive on products, and takes the maximum on sums by positivity. Apply this to the T-system of [Oh and Scrimshaw, Theorem 3.15](https://arxiv.org/pdf/2510.10874#page=27), “where the left and right terms are real simple modules.” This tropicalizes the equation for $\Lambda(S,-)$, including on the real simple products in the arms. To replace $\Lambda$ by $2o$, subtract the universal highest-line contribution $L=\Lambda-2o$, bilinear on the highest Drinfeld variables. This follows from multiplicativity of the universal highest coefficient and degree two per rational zero, as in [23](angular.md). The horizontal arm has unchanged $L$. The change to the other arm removes one root at each centre $c=l+d_j,l+3d_j,\ldots,b-d_j$.

For clarity on the sign, one such root in the second argument gives $L/2=m(j,c+d_j)-m(j,c-d_j)$. Indeed its lifted class vanishes, hence the degree divided by two minus the normalized order is just the top scalar order by [23](angular.md). Use compatible lifts of the root relation, or use the universal ratio directly. By [06, equation (1)](scalar.md) the top scalar for that root against a letter of matching colour is $\sin(\pi(a_j-t)/s_j)/\sin(\pi(a_j+t)/s_j)$, trivial for different colours. The algebraic separation has sign centre minus spectator slot. The zero is at separation $+d_j$, the pole at $-d_j$, with no other matches on a generic chain. Removing the roots therefore adds $m(j,l)-m(j,b)$ on telescoping. Division by two gives (1).

## Direct solution for ADE

Take $S=i[0,2m-2]$ and the other box of length $n$ starting at $a\ge0$. Let $f_j(t)$ be the fundamental denominator multiplicity from $i$ to $j$ at $t$, zero off $[2,h]$, with $h$ the Coxeter number. The inverse Cartan recurrence with the two endpoints is
$$
 f_j(t)+f_j(t+2)-\sum_{k\sim j} f_k(t+1)
 = [j=i][t=0]+[j=\bar i][t=h].
$$
Then the solution is
$$
             D_n(a)=\sum_{u=\max(0,m-n)}^{m-1} f_j(a-2u).
$$
It vanishes at each chain's first slot. In (1), now using $a$ for the **earlier** start, the left sum $D_n(a)+D_n(a+2)$ less the horizontal arm $D_{n+1}(a)+D_{n-1}(a+2)$ is $[n=m]f_j(a+2)$. Less the other arm it is $\sum_u [j=\bar i][a-2u=h]$ since the direct endpoint term is exactly the bias $m(j,a)-m(j,a+2n)$. Both differences are nonnegative, and the first can be positive only if $a<h$, forcing the second to vanish. This verifies (1), including the terminal contacts.

**Checks.** [tropical.py](../soliton_bootstrap_scripts/cluster/tropical.py) uses no denominator table. [orders.py](../soliton_bootstrap_scripts/cluster/orders.py) compares with earlier fundamental data and scans lengths one to five, see [orders.py](../soliton_bootstrap_scripts/cluster/orders.py). All fundamental comparisons pass, as do the simply laced tests including 30,400 cases in $E_8$. The obvious convolution using equal spacings for equal root lengths is **wrong in general**. For $m=1,n=2$ at short node 2 of $C_3$ and node 3 of untwisted $F_4$, centre gap 5, the recurrence gives 1 while that guess gives 0. Likewise at short node 1 of untwisted $G_2$, gap 7. These are failures of the naive guess only. Distinguish these diagrams from the folded $E_6,D_4$ relevant to the user's solitons.
