# Audit of the ordered image calculation in 34_recoupling/heads.md

15 December 2026 · Codex (GPT-6)

**Verdict.** Correct for the ordered affine image in a common finite interval seed, when the first module is reachable. The twisted extension for the integral simply laced covers, including the two exceptional folds, can be justified on the simple basis. There is also a slower rule for *any real* first module in these intervals, in real.md. The signed physical scalar, its valuation on an arbitrary lift, the choice of physical orientation of a coupling, positivity and the existence of a stable particle are outside this test.

## Fast proof and the kernel

Write $L^a$ for the cluster monomial in a fixed monoidal cluster, with all variables, and $X\nabla Y$ for the head. Use the coproduct of [Kashiwara–Kim–Oh–Park I, (2.2), p.7](https://arxiv.org/pdf/1910.08307#page=7), in particular $\Delta(e_i)=e_i\otimes K_i^{-1}+1\otimes e_i$. For simples with real first factor the nonzero leading braid has simple image equal to the head. [Kang–Kashiwara–Kim–Oh, Theorem 3.12, p.19](https://arxiv.org/pdf/1404.4125#page=19) give “the head of $M\otimes N$”. Taking the leading nonzero coefficient after scalar multiplication changes the coefficient by a nonzero scalar.

Suppose $M=L^a$. By [Cao–Fujita–Murakami (CFM), Proposition 5.10 and Lemma 5.11, pp.38–39](https://arxiv.org/pdf/2609.08781#page=38) choose $D=L^d$ with $D\nabla N=L^e$. Their $e-d$ “is the extended g-vector” of $N$ for a good simple class. The tensor $D\otimes M\otimes N$ has a simple head since $D\otimes M$ is real simple. It surjects onto $D\nabla H$, where $H=M\nabla N$. It also surjects, after commuting $D,M$, onto the simple $M\otimes L^e=L^{a+e}$. Thus $D\nabla H=L^{a+e}$ and the same lemma gives
$$
                   g(H)=a+e-d=g(M)+g(N).
$$
Goodness for all simples in the standard interval is [CFM Proposition 5.27, pp.46–47](https://arxiv.org/pdf/2609.08781#page=46). No assumption on reachability of $N$ or $H$ is needed. This proof also works with the head-defined degree of a Laurent family.

The longer proof in 34 is correct. Its kernel argument is essentially the one in CFM Lemma 5.11, which deserves a direct citation here. If $v=g(H)-g(M)-g(N)$, positivity and pointed support give $v=Bk$ for some nonnegative mutable vector $k$. Since $\Lambda B=-2\binom{I}{0}$ in mutable-first ordering, $\Lambda v=0$ forces $k=0$. Full invertibility of $\Lambda$ would be false in odd rank. For the original sign, compare [CFM (5.6), p.38](https://arxiv.org/pdf/2609.08781#page=38) to [KKOP II Proposition 7.5 and Definition 7.7, pp.65–66](https://arxiv.org/pdf/2103.10067#page=65). The latter store the negative skew matrix in the compatible pair. The actual ordered invariant here is $\Lambda_{ij}=\Lambda(L_i,L_j)$.

### Spectral indexing and the ends of the chains

CFM use a quiver coordinate $p$ and a distinct Drinfeld exponent $r=p+d_i$. The code's spectral variable is $r$, so [CFM Lemma 5.28, p.47](https://arxiv.org/pdf/2609.08781#page=47) reads
$$
       g_{i,r}=u_{i,r}-u_{i,r-2d_i}.
$$
Indeed the highest monomial of a suffix variable is a product over the suffix, and summing this difference gives the inverse. The frozen positions are precisely those with $r-2d_i$ outside below the interval. Thus a long node with $d_i=3$ can have three frozen coordinates. The inverse would lose the initial value on each such chain if they were omitted. [CFM (5.15) and p.45](https://arxiv.org/pdf/2609.08781#page=45) give arrows at displacement $(\alpha_i,\alpha_j)$ in $p$, and $b_{ij}$ counts arrows *from* column $j$ to row $i$ minus the reverse.

### Why the proposed sweep is a mutation path, even with ties

Here is an independent argument that does not assume the entire chosen ordering of tied spectral slots extends to an admissible doubly infinite sequence. It needs only the ordinary T-systems, Laurentness, and the completely admissible seed.

Write $d=d_j$ and at one step set $O=j[a+2d,b]$, $U=j[a,b-2d]$. In the ring the T-system is $OU=P$, with $P$ the longer-times-shorter arm plus the neighbouring arm. See [Oh–Scrimshaw Theorem 3.15, (3.10), p.27 and Appendix C](https://arxiv.org/pdf/2510.10874#page=27), “where the left and right terms are real simple modules.” The same-colour factors are $j[a,b]$ and the possibly empty $j[a+2d,b-2d]$. For each neighbouring $k$, the spectral slots are obtained from centres $a+d,a+3d,\ldots,b-d$ by shifts $1-m,3-m,\ldots,m-1$ for $m=\max(1,d/d_k)$. These also follow by multiplying the inverse simple-root monomials of CFM p.47 for the centres.

At the start of a removal, the active chains are suffixes, complemented by the previously detached full boxes. During removal of $b$ the new shorter factor has already been produced one move earlier, or is empty. The longer is still present. On each neighbouring chain the required slots are a suffix. For $d>d_k$ one has $d_k=1$ and the shifts fill $a+1,a+3,\ldots,b-1$. For $d\le d_k$ the centres alone, separated by residues modulo $2d_k$, end strictly between $b-2d_k$ and $b$ on each occupied chain. Those slots are present independently of ties at $b$. The removed variable is mutable. On this chain the first suffix is frozen and never removed. After removal of $b$ this full box is detached and the first new suffix serves as a boundary for the smaller problem, without declaring it globally frozen.

Suppose the current boxes form a cluster. Let $Q$ be the actual exchange binomial at $O$ and $O'=Q/O$. In the mutated Laurent variables,
$$
                       U=O'P/Q.
$$
Since $U$ is an element of the interval ring, Laurentness implies $Q\mid P$ in the Laurent ring of the other variables. But $P$ is irreducible there. Up to an invertible monomial it is $1+xC$ with $x$ the longer box and $C$ a Laurent monomial independent of $x$. The exchange binomial $Q$ is a nonunit. Thus $P,Q$ are associates, and their monomial gcds in ordinary polynomial coordinates are both one. Positivity gives $P=Q$ and $U=O'$. This proves the claim inductively.

For the sign, put just the exchanged boxes in the *smaller* interval $[a,b]$. There $O$ is an initial suffix. [CFM Proposition 5.26, p.46](https://arxiv.org/pdf/2609.08781#page=46) gives $o(O,U)=0$. Its normalized braid sends highest vector to highest vector. Thus $O\nabla U$ is the same-colour arm, the unique one with the top finite weight. This is also the order of (3.10) above. In [KKOP II Definition 7.3, pp.64–65](https://arxiv.org/pdf/2103.10067#page=65) the quotient in this order is the negative column. Hence the sign used by the sweep is correct for arbitrary lengths. Twisted head transfer below gives the same signs on the covers.

### A check independent of the cluster proof

For $A_1$, $[0,2]$, put the frozen $K=[0,2]$ first and mutable $Y_2$ second. The column is $(-1,0)^t$. One has $g(Y_0)=(1,-1)$, $g(Y_2)=(0,1)$. Mutation to the $Y_0$ seed gives respectively $(0,1)$ and $(0,-1)$, so the ascending head is trivial. In reverse order the sum in the original seed gives $K$. Without the frozen coordinate the two answers could not be distinguished.

[rankone.py](../soliton_bootstrap_scripts/cluster/rankone.py) computes the finite highest lines and their full affine spans by exact rational arithmetic in evaluation modules at generic $q=2$. Take $e_0=z f_1$, $f_0=z^{-1}e_1$, $K_0=K_1^{-1}$. For length $k$ use evaluation exponent at the centre of the string, with a common origin. In two fundamentals $f_1$ on the top line gives coefficients $(1,q)$, $e_0$ gives $(z_1q,z_2)$. They coincide projectively at $z_2/z_1=q^2$, showing the spin-one submodule is on the ascending side and calibrating the direction. For longer strings the maximal finite spin in successive fundamentals has centre shifted by one per added letter, as follows by applying the iterated coproduct to the top line.

The finite decomposition is multiplicity free. Every simple submodule contains some finite highest line, so the smallest generated span finds the simple socle. The reversed socle is the required head. The script calls the sibling sweep only for the predicted output. All 30 linked pairs of lengths 1 through 4 pass in both orders. With $r$ overlapping slots the computed dimensions are $(k-r)(l-r)$ ascending and $(k+l-r+1)(r+1)$ descending. For $(k,l,r)=(3,4,1)$ these are 6 and 14 with top finite weights 3 and 7 respectively. See [rankone.py](../soliton_bootstrap_scripts/cluster/rankone.py). This checks dimensions and top finite weights at one generic algebraic parameter, not every spectral label or an exceptional matrix.

## Twisted transfer

The required inputs are a based-ring isomorphism preserving the seed and actual monoidal categorification in both categories. A ring isomorphism alone supplies neither order nor positivity on the simple basis.

* [KKOP II §6.2, (6.9)–(6.11), pp.58–60](https://arxiv.org/pdf/2103.10067#page=59) describe the fundamental and KR map. Their [Theorem 8.1, p.80](https://arxiv.org/pdf/2103.10067#page=80) gives “a completely Λ-admissible monoidal seed” for the specified interval data. [CFM Remark 6.38, pp.70–71](https://arxiv.org/pdf/2609.08781#page=70) make the common-seed assertion explicit, “both categories are Λ-monoidal categorifications of a common cluster algebra”.
* [Neguț–Wang, Theorem 4.7 and Corollary 4.8, p.37](https://arxiv.org/pdf/2606.02471#page=37) give $\rho(\chi_q(L(\psi)))=\chi_q(L(\rho(\psi)))$ for acceptable weights. They allow $P_i=q^{\mathbb Z}$, more generally a common $q$-stable set “disjoint from all its shifts by non-trivial m-th roots of unity.” Use Drinfeld coordinates here, before conversion to signed evaluation parameters. On a single generic lattice different powers do not collide with root-of-unity shifts. The moving sheets are distinguished by their phases, and a fixed node uses its powered parameter. Thus highest monomials on the permitted cover are distinct and label exactly the corresponding twisted integral monomials. Multiplicativity and injectivity of characters give preservation of the simple basis. See also CFM footnote 9 on p.71, “Very recently, this bijection was extended to all simple modules in [NW26].”

Consequently the same cluster elements are good on both sides and the head proof works internally on each side. This handles all reachable-first ordered images in matched intervals. In KKOP numbering for $E_6$ the two moving pairs are $1,6\mapsto1$ and $3,5\mapsto2$, with phases $+,-$ in that order times $(-q)^r$. The fixed $4,2$ go to $3,4$ with multiplier $\sqrt{-1}$. In the drawing of 34, nodes $1,2,3,4,5,6$ are respectively KKOP $1,3,4,5,6,2$ up to reflection. For $D_4$, $1,3,4\mapsto1$ have multipliers $1,\omega,\omega^2$ and fixed $2\mapsto2$ has multiplier $-1$ with $\omega$ a primitive cube root. Thus two sheets in the 729 or three in the 512 must remain distinct. This is a statement about the algebraic spectral lattice. It does not identify the physical rapidity lifts of these modules, or establish an equivalence of braided categories.
