# Folding the deformed braid, with no bound on the interval

> Read with the [lattice audit and limits](transfer-audit.md). The transfer of normalised braids is a research input.

15 December 2026 · Codex (GPT-6)

**Proposed result for audit.** Work at generic quantum parameter and in the standard Drinfeld convention of [Neguț–Wang (NW), pp.2–3, 13, 22–25](https://arxiv.org/pdf/2606.02471#page=22). Use a finite ADE diagram, a diagram automorphism $\sigma$ of order $m$ and a primitive $m$th root $\xi$. Include the adjacent middle pair in the even A diagram. Take any ordered pair of finite-dimensional simple modules with highest labels in one integral component on the cover. Replace each by its matched simple of the twisted quantum loop algebra. Then the local highest-line normalized braid with **one common relative displacement** has identical elementary divisors, even with the affine constituents on each layer matched. Semisimplicity of a layer is preserved. This includes the entire leading image. There is no common-quiver-slice or real-module assumption. More precisely the argument below concerns the simultaneous lattices and compositions of normalized permutation operators of any labelled word of fundamentals. It does not construct a braided tensor equivalence on the entire categories.

Two routes to the key comparison are available. Sections 1, 3 and 4 can be read with the [independent mixed-algebra proof in 56](currents.md) in place of Section 2. Section 2 here proves the word comparison by a separate recursion on matrix elements with no same-sign relations and no invocation of the character-folding theorem. Section 3 gives the Cartan refinement in this presentation. This result can be audited independently of the geometric grading argument in stage 52.

## 1. Objects and integral cyclicity

Use $R=k[[t_1,\ldots,t_d]]$, $K=\operatorname{Frac} R$, with characteristic zero, $q$ formal generic and all necessary constants in $k$. Give every occurrence $l$ a distinct variable, even for repeated letters. Write $a_l=q^{p_l}\exp(t_l)$. The highest current tuple is
$$
       \psi_i(z)=\prod_{l:i_l=i}\frac{qz-q^{-1}a_l}{z-a_l},
       \qquad \bar\psi_i(z)=\prod_{k=0}^{m-1}\psi_{\sigma^k i}(\xi^k z).
                                                        \tag{1}
$$
The second formula uses all vertices as indices with covariance. Thus $i=\sigma^\ell i_0$ contributes a pole $a_l\xi^{-\ell}$ in the representative component $i_0$, with all stabilizer rotations. At a fixed vertex the parameter of the Drinfeld polynomial is powered. Descending means decreasing $p_l$, ties arbitrarily broken and labelled. Adjust coproduct convention on both sides together.

Here are details on the use of cyclicity. [Hernandez, Cyclicity and R-matrices, Theorem 2.4, p.7](https://arxiv.org/pdf/1710.05756#page=7) excludes $a_p/a_s\in\epsilon^\mathbb Z q^{-\mathbb N^*}$ for $s<p$, writing the tensor in reverse index order. His conclusion includes “Its image is simple”. In his notation $V_i(b)=L(Y_{i,b^{d_i}})$ and footnote 2 identifies the twisted variables with the $Z$ variables. In [Hernandez, Theorem 3.2 and §3.2, p.24](https://arxiv.org/pdf/0704.2838#page=24), put $u=z^{-1}$ and $Q_i=1$. With $P_i(u)=1-b^{m_i}u$, the ratio is
$$
   q^{m_i}\frac{1-(b/qz)^{m_i}}{1-(bq/z)^{m_i}},
$$
where $m_i$ is stabilizer size. Thus $b=q^{-1}a_l$ up to the indicated rotation. The valuation shift is common to all vertices. The ordered words on the closed fiber satisfy the cyclicity hypothesis including ties. These are shifted good fundamentals, see also the proof on p.17 of the latter paper.

For clarity, this implies regularity of each decreasing normalized swap. At a point of cyclicity a pole would give after clearing its least power a nonzero specialized map annihilating the generator, impossible. The forward pair denominator condition of [Kashiwara–Kim–Oh–Park, Theorem 1.2(iii), pp.12–13](https://arxiv.org/pdf/2003.03265#page=12) therefore holds. Part (c) says “Any non-zero submodule” of the reverse product contains the reversed top tensor. Part (e) identifies the image as head and socle. These are the standard compatible conventions in which the decreasing product is cyclic. This use of (c) can equivalently be replaced by rigid duality for the increasing word, since duality changes all the loop exponents by the same shift. Over $K$ both directions are cyclic for any order by independence of all the $t_l$, hence the products are absolutely simple by the same assertions. These criteria at algebraically generic parameters can also be applied over an embedded finitely generated coefficient field of the spectral values.

In either type write $v$ for the top vector and $\lambda$ for its coefficient functional, zero on all lower finite weights. The decreasing tensor lattice $D$ is spanned over $R$ by **negative** mode words on $v$. The dual of the increasing tensor lattice $I$ is spanned over $R$ by $\lambda$ on **positive** mode words. For the second assertion the common kernel of the full translates of $\lambda$ would be a submodule avoiding the top, hence zero on the closed fiber. Both assertions use triangular normal ordering, since the top is killed by positive modes and $\lambda$ annihilates negative modes on its right. Cartan modes at the top act by (1). Lift finite spanning sets by the local-ring determinant criterion. Identify all generic words of the same type by their normalized braids. They are unique on fixing $v$, and identify $\lambda$ as well. In this convention a normalized permutation is literally the identity on the ambient generic space taking one lattice into a possibly different one. The spaces of the two types have yet to be compared.

## 2. A two-sided comparison of integral Shapovalov matrices

Use the following rules from NW (51)–(53), (89), (93)–(95). Write
$$
 g_{ij}(x,y)=\frac{x-q^{d_{ij}}y}{q^{d_{ij}}x-y},
 \qquad \bar g_{ij}(x,y)=\prod_{k=0}^{m-1}g_{\sigma^k i,j}(\xi^k x,y)
$$
for the multiplier in moving the Cartan current $\Phi_i(x)$ through $f_j(y)$ to the right. Here $d$ is the symmetric ADE Cartan matrix. Its two expansions are at infinity and zero. Denote their difference by $J$. Both $e$ and $f$ are bilateral distributions, tested by Laurent monomials. The ordinary commutator has $\delta_{ij}\delta(x/y)J\Phi_i(x)/(q-q^{-1})$. The folded one has
$$
 \sum_{\sigma^k i=j}\delta(\xi^k x/y)
 \frac{J\bar\Phi_i(x)}{m_i(q_i-q_i^{-1})}.                       \tag{2}
$$
In (2) replacing the negative expansion on $j,y$ by the one on $i,x$ uses covariance on that delta. The precise nonzero $q_i$ normalization merely rescales one family of modes.

**Support and tests.** Let $P=\bigcup_l e^{t_l}q^\mathbb Z$. Use only the finite portion needed at each word length. In the folded case allow all $\xi^kP$. Matrix elements
$$
  B(\mathbf x,\mathbf y)=
  \lambda e_{i_1}(x_1)\cdots e_{i_s}(x_s)
           f_{j_1}(y_1)\cdots f_{j_n}(y_n)v
$$
have finite jet support there in each variable. Here is a direct proof which also gives the recursion used below. Commute the last $e_i(x)$ through the negative word. Each commutator removes one $f_j(y_b)$ and attaches the delta and scalar of (2) or its ordinary version. It multiplies the smaller pairing by the jump in $x$ of
$$
             \psi_i(x)\prod_{c>b}g_{i j_c}(x,y_c)                    \tag{3}
$$
or its folded version. The remaining term with $e$ on the far right vanishes. The empty pairing is 1 and an unbalanced pair is zero. The recursion is an identity of moments. At each prescribed Cartan mode, its expansion through a finite suffix has finitely many terms.

Inductively the smaller pairing is annihilated in each surviving $y_c$ by a monic split polynomial with unit roots in $P$ or the indicated rotations and with coefficients in $R$. One can therefore calculate (3) over a finite quotient in the $y_c$. Every possible pole in $x$ is a top pole or the result of a $q$-power and a permitted rotation of a $y_c$. To see the annihilator explicitly, if $Q(y_c)=0$, then $Q(q^d\xi^k x)$ is divisible by $q^d\xi^k x-y_c$ in this quotient. Multiply these polynomials for all denominator factors, including the top denominators. The resulting polynomial kills the jump, as the two expansions of any Laurent polynomial agree. The delta gives a corresponding annihilator in $y_b$. A common multiple works for the finite sum. This proves the support assertion without dividing by differences of nearby roots. It applies also to single-current matrix elements on the whole generic module by spanning with the two types of words and normal ordering. Alternatively, for $f$ place it at the left of a negative word, and for $e$ at the right of a positive one, and pair with spanning translated top functionals or vectors.

Take large enough products of these polynomials for all words under consideration. Lengths may be bounded in advance by the largest finite weight depth in either finite tensor product. The quotient in each variable is finite free over $R$. Test functions regular on its reduced support and their inverses when units act by ordinary multiplication, by completeness or Chinese remainder. Keep all roots with common reduction together. Separate the unrotated part of each folded distribution by the idempotent for the $P$ region. Covariance $\bar f_{\sigma i}(y)=\bar f_i(\xi^{-1}y)$ and the same rule for $\bar e$ imply that the projected currents indexed by **all covering vertices** span the original modes, and conversely. This holds integrally since distinct rotations have disjoint reductions. It also explains why a stabilizer does not cost a factor of the matrix rank. In the projected pairing only $k=0$ remains in (2).

**Factorization.** Set
$$
  u_{ij}=\bar g_{ij}/g_{ij},\qquad V_i=\bar\psi_i/\psi_i,\qquad
  h_{ij}(x,y)=1+u_{ij}(x,y),\qquad
  c_i=\frac{q-q^{-1}}{m_i(q_i-q_i^{-1})}.
$$
On unrotated supports $u,V$ are regular units. Pairing $k$ with $-k$ shows $u_{ij}(x,y)u_{ji}(y,x)=1$, hence $h_{ij}(x,y)/h_{ji}(y,x)=u_{ij}(x,y)$. For generic $q$, $h$ is also a unit. At reduced coordinates which are powers of $q$, its limit at $q=1$ is 2 since all extra rotation factors tend to 1. For a general disjoint set use the local choice of [56](currents.md).

Write $\bar B_P$ for the projected pairing. The identity is
$$
\boxed{\quad
 \bar B_P=
 \underbrace{\prod_a c_{i_a}V_{i_a}(x_a)
        \prod_{a<a'}h_{i_a i_{a'}}(x_a,x_{a'})^{-1}}_{H_E}
 \ \underbrace{\prod_{b<b'}h_{j_b j_{b'}}(y_b,y_{b'})}_{H_F}
 B. \quad}                                                        \tag{4}
$$
This is an equality of distributions with all derivatives included. For the induction, match $x=x_s=y_b$ in the last contraction. The change between the two versions of (3) on the projected jump is precisely
$V_i(x)\prod_{c>b}u_{i j_c}(x,y_c)$.
Indeed the omitted factors have no new poles in the chosen patch, and multiplication of a jump at a pole by a regular factor uses its entire jet. Algebraically subtract the two expansions and reduce on the patch after clearing the extra denominator, which is invertible there. This is valid over the finite quotient above even for nonreduced poles.

In each smaller ordinary pairing the remaining positive and negative labelled variables agree as multisets **on the distribution**, meaning that their symmetric polynomial actions agree. This follows by the same recursion since each removed pair has an exact equality delta and all other multipliers commute with scalar tests. Thus in the quotient of $H_E$ by the shorter $H_E$ the factors involving $x_s$ give $c_i V_i(x)$ times $\prod_{c\ne b}h_{j_c i}(y_c,x)^{-1}$. The quotient of $H_F$ by the shorter $H_F$ cancels these inverse factors for $c<b$ and contributes the numerator of $u$ for $c>b$. This is exactly the required change, including $c_i$ from (2). The induction proves (4). Projecting the individual contraction terms requires the larger annihilators just constructed, rather than a potentially smaller bound valid only after summing.

Consequently the map sending a projected folded negative word to its ordinary version multiplied by $H_F$ is a well-defined top-preserving generic isomorphism. To verify relations, test against every positive word and use (4) and the invertibility of $H_E$ on the full test module. This detects zero on both sides. The same argument with the inverse gives surjectivity. It takes $\bar D$ onto $D$ over $R$, and its dual identifies the increasing dual lattices by $H_E$. Therefore it takes $\bar I$ onto $I$ as well. This proof compares the actual bilinear forms, which is more than a dimension count on the quotients by their kernels.

## 3. Recovering the affine action

Here is the step from matrices to modules. With the isomorphism just obtained, the projected folded lowering current becomes $f_i(x)$ preceded on its input by multiplication by $\prod h_{ij}(x,y)$ over the lowering roots of that input, by the ratio of the two $H_F$ factors. The projected raising current becomes $e_i(x)$ followed on its output by $c_iV_i(x)\prod h_{ji}(y,x)^{-1}$, by the ratio of the $H_E$ factors. For the latter statement test with all positive words. The symmetric-variable equality in Section 2 identifies their root coordinates with those on the output. The folded Cartan becomes
$$
                   \bar\Phi_i(x)=\prod_k\Phi_{\sigma^k i}(\xi^k x),
                                                                    \tag{5}
$$
by the action on negative words. This is a statement of both expansions.

The multipliers and their inverses are expressible integrally by either Cartan algebra, as proved in [56, Sections on integral functions and recovery](currents.md). In brief, subtract the top logarithm in the positive Cartan expansion normalized to constant 1. Its degree $r>0$ vector on a negative word is $B(r)P(r)$ with $B(r)_{ij}=(q^{-rd_{ij}}-q^{rd_{ij}})/r$ and $P_j(r)=\sum_{a:j_a=j} y_a^r$. This matrix is invertible and equivariant. The same extraction from (5) gives $\sum_k\xi^{-kr}P_{\sigma^k i}(r)$ after applying $B(r)^{-1}$. Given any $a\ge0$, take a polynomial with zero constant term equal to $Y^a$ modulo the unrotated annihilator and zero modulo its other rotations. This recovers $P_i(a)$ over $R$. Newton's identities with the count projectors at $a=0$ now give every symmetric regular factor, including jets, since invariant lifts in the finite quotient can be averaged over permutations. In particular the two **images as $R$-algebras** in $\operatorname{End}_K$ are equal. This statement also holds on all simultaneous integral lattices and their subquotients after any specialization. For any matched simple constituent (5) on a highest vector gives exactly the folded highest label. The raising formula preserves being highest. No sheaf-theoretic identification of folded modules is needed.

## 4. All mixed words and arbitrary simple blocks

For a labelled order $w$, sort the decreasing word to $w$, then to its full labelled reverse. All swaps in these two parts are in the regular direction. Their normalized matrices lie over $R$ by the two-letter cyclicity argument. Each inverse can fail to be integral only at the prime $(t_i-t_j)$ for the corresponding occurrence pair. Indeed a rational matrix in the ratio alone has, near its reduced ratio, a denominator which is a unit times a power of that difference. This assertion needs **no comparison of denominator multiplicities**. Each height-one prime sees at most one labelled pair, and that pair crosses in at most one part. The other part is invertible there on both sides. Thus the two $w$ lattices coincide locally at that prime by comparison with the same endpoint, $D$ or $I$. They are finite free over a normal domain and coincide over $R$ by intersection. This is the lattice argument of [53](lattice.md) applied to two types, with no arrow hypothesis. Every normalized permutation now agrees as a rational map of these lattices, including its least denominator and primitive regularizations.

Form two blocks for arbitrary simples $M,N$, each initially decreasing. Reverse each internally and then interchange them. Specialize $t_l=0$ in the first block and $t_l=z$ in the second. The internal regular reversals have images the corresponding simples by Section 1. Cross permutations have denominators only at differences between blocks, which remain nonzero over $k((z))$. Hence all these maps specialize under the comparison. Over that field, naturality of the universal braid restricts the cross permutation to the two simple images. The top normalization fixes its scalar exactly. Equivalently the composite is the normalized simple braid between fixed split surjections and injections on the underlying free $k[[z]]$-modules. These splittings exist because a common shift transports a constant image. Its nonzero elementary divisors are precisely those of the simple braid, with signs unchanged. All standard filtrations by divisibility, their subquotients and the primitive leading image are identified as vector spaces with the same action algebras by Section 3. Thus their simple labels and any semisimplicity assertions transfer. The argument also identifies the maps made by integral permutations followed by restriction to images in a *fixed common word*. No claim of coherence across every possible presentation is necessary for these conclusions.

It follows that the binary grading proposal of 52–54, if confirmed on ADE, extends to the quantum twists on their matched integral lattices without a length cutoff, in particular $E_6^{(2)}$ and $D_4^{(3)}$ for the two exceptional Toda cases. The mode computation probes this beyond the previous range. This is a generic-parameter statement. At physical coupling the specialization must remain regular in the required gauges and one must separately check the scalar lift. Nothing here says that every leading label gives an additional stable soliton.
