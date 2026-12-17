# Short ADE intervals and a direct certificate for the 729 and 512

15 December 2026 · Codex (GPT-6)

**Verdict.** Within these hypotheses one can certify the exceptional images directly, without a mutation sweep, a universal coefficient calculation or knowledge of the composition factors. This applies to the matched simply laced covers by [audit.md](head-audit.md). It uses only algebraic shifts. It has no implication for which lift of a pole is a physical particle.

Take an ADE spectral interval $[a,b]$ with $b-a\le h+1$ for Coxeter number $h$. Use one component. Write $V_i[t]$ for a fundamental and identify labels additively modulo the **interior** relations
$$
       A_{j,s}=V_j[s-1]+V_j[s+1]-\sum_{k\sim j}V_k[s].
$$
Let $M$ be a product of fundamentals from the earliest slot of their respective chains, hence a monomial in the prefix seed. Let $N$ be a product of pairwise strongly commuting fundamentals anywhere in the interval. If a product $X$ of pairwise strongly commuting fundamentals has the same class as $M+N$, then
$$
                        X\simeq M\nabla N.                         \tag{1}
$$
The empty product is allowed. The assertion is conditional on finding such a representative. There is at most one. In particular the orientations in a pair at $0,d$ matter since the first input must belong to the prefix seed.

## Proof

Probe by any prefix KR box $P=i[p,r]$ with $p=a$ or $a+1$. Write $f_{ij}(t)$ for the ordered fundamental denominator multiplicity at difference $t$, extended by zero outside $[2,h]$. The ADE specialization of [Cao–Fujita–Murakami, Theorem 6.27, (6.9)–(6.10), p.64](https://arxiv.org/pdf/2609.08781#page=64) gives
$$
              d(P,V_j[t])=f_{ij}(t-r)+f_{ij}(p-t)=f_{ij}(t-r).
$$
Indeed $P$ has length $m$ and centre $r-m+1$. The coefficient polynomial against a fundamental is $q^{m-1}$ times the fundamental polynomial since the shorter length is one and the exceptional correction is absent. The reverse gap $p-t$ is at most 1. The inverse quantum Cartan recurrence gives
$$
 f_{ij}(x-1)+f_{ij}(x+1)-\sum_{k\sim j} f_{ik}(x)
     =\delta_{ij}[x=1]+\delta_{i,\bar j}[x=h+1].
$$
Equivalently, the matrix polynomial of $f$ is $z^2(I+Jz^h)(I-Gz+Iz^2)^{-1}$, with $G$ adjacency and $J$ conjugation. The truncation follows on each adjacency eigenspace from $\sin(h\pi m/h)=0$ and the parity action $(-1)^{m+1}$ of $J$.

The head of $V_j[s-1]\otimes V_j[s+1]$ is $Y=\bigotimes_{k\sim j}V_k[s]$ by the fundamental T-system, with ordered quotient as in [audit.md](head-audit.md). In [Oh–Scrimshaw (3.10), p.27](https://arxiv.org/pdf/2510.10874#page=27) the displayed product is in reverse order, with “the left and right terms are real simple modules.” Apply the preceding recurrence with $x=s-r$ to find
$$
 d(P,V_j[s-1])+d(P,V_j[s+1])-d(P,Y)=\delta_{ij}[s=r+1].
$$
The endpoint at $x=h+1$ cannot occur by the width bound. The difference is the mean of the two nonnegative ordered $\Lambda$ deficits by [KKOP I Proposition 3.11, pp.18–19](https://arxiv.org/pdf/1910.08307#page=18). If zero both deficits vanish. In the remaining case $V_j[s-1]=V_i[r]$ strongly commutes with $P$ by the same $d$ formula. Thus the **left-probe** deficit vanishes also in this case, by [KKOP I Lemma 4.3(ii), p.25](https://arxiv.org/pdf/1910.08307#page=25). We conclude that extending $\Lambda(P,V_j[t])$ linearly on letters kills every interior $A_{j,s}$.

On any simple product this linear extension equals the actual $\Lambda(P,-)$. Therefore $\Lambda(P,X)=\Lambda(P,M)+\Lambda(P,N)=\Lambda(P,M\nabla N)$ for **all** prefix probes. The last equality holds because $P$ commutes with $M$.

For clarity, equality of the full degrees follows even in the presence of a kernel. In the suffix seed the interior relations in first-difference coordinates are the negatives of the mutable columns by [CFM Lemma 5.28(ii), p.47](https://arxiv.org/pdf/2609.08781#page=47). Thus $g(X)$ and $g(M)+g(N)$ agree modulo the column lattice. This congruence transfers under each tropical mutation. With $E$ the linear branch of the mutation acting on degree vectors, the two branches differ by a multiple of the incoming column and $B'=EBF$ with $F$ unimodular. Hence the column lattices are identified. In the prefix seed the head degree is the sum by [audit.md](head-audit.md). The difference from the proposed degree is in the column lattice and is killed by $\Lambda_{\rm prefix}$, forcing it to vanish by compatibility. This proves (1).

## Direct checks

[finite.py](../soliton_bootstrap_scripts/cluster/finite.py) reads only proposed labels from the tables of 34. It recomputes $f$ by the recurrence, tests all internal pairs, eliminates the simple roots layer by layer and checks the probe differences against the root coefficients. [finite.py](../soliton_bootstrap_scripts/cluster/finite.py) gives 1,489 passing rows in $A_4,D_4,D_5,D_8,E_6,E_7,E_8$. Every proposed representative was internally commuting, including every multiple pole. In particular:

* For $E_6$, $6[0]+6[6]-1[3]-5[3]$ is the sum of $A_{j,s}$ at $(6,1),(3,2),(2,3),(4,3),(3,4),(6,5)$. The two middle fundamentals commute. They are the two different 27 sheets.
* For $D_4$, $2[0]+2[2]-1[1]-3[1]-4[1]=A_{2,1}$ certifies the three triality factors. At gap four, $2[0]+2[4]-2[2]$ is the sum at $(2,1),(1,2),(3,2),(4,2),(2,3)$.
* For the triple denominator $E_6$ pair $3[0],3[6]$, the middle factors are $2[3],4[3]$. The root coefficient at $(3,3)$ is two.

The bound has content. At width $h+2$ the missing endpoint term appears. For $A_1$, $h=2$, on $[0,4]$ the classes of $V[0]$ and $V[4]$ coincide but these are distinct simples, each internally commuting. Even $M=V[0],N=V[4]$ has a simple tensor product distinct from the same-class $V[0]^{\otimes 2}$. Uniqueness by class alone fails there.
