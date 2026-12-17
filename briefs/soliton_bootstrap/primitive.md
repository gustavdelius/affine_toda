# The neutral divisor is the antisymmetric part of an Euler form

15 December 2026 · Codex (GPT-6)

**Result and conjecture.** There is a canonical integral bilinear form on the physical particle classes. Its skew part is the pole order, its transpose is a common spectral translation, and **on every simply laced component it is the Euler form of the tensor product of a Dynkin quiver with an oriented infinite path**. For the reduced cases one still gets exactly the same local category on a pair of columns at the distinguished short endpoint. In C the entire form on the width-one generator has a grid presentation with a signed periodic identification. The physical masses give a stability condition on finite charts. The first wall test proves that stability of a particular thin representation changes at exactly the loss of the ordinary diagram, even though the Laurent coefficient factorization continues to hold. This seems a credible route to selection, beyond counting poles or asking whether three classes add.

It remains **conjectural** to select asymptotic particles by stable objects. In particular this note constructs no category for all reduced charges, identifies no physical Hamiltonian on a category, and does not resolve the passage to charged images. There is a distinction between an identity of Euler matrices, a realization by representations, and a physical spectrum.

## 1. A form intrinsic to the amplitudes

Use the particle numerator and the meromorphic half on the neutral shift group. With $b=\min(s_i)/2$, $z=a+1/2$ and $s(t)=\sin(\pi t/(2T))$, this is
$$
 Y_{ij}(t)=\prod_{r\in (N_p)_{ij}}\frac{s(t-r+z+b)s(t+r+z-b)}
 {s(t+r+z+b)s(t-r+z-b)}.
$$
It is symmetric on the first generators. Extend multiplicatively to finite sums in both arguments, replacing $t$ by $t+x-y$ on $[x]i,[y]j$. This descends by the particle Cartan relation. The derived classes need not be invariant under reflection. For classes $U,V$ write
$$
 \chi(U,V)=-\operatorname{ord}_{0}Y_{UV},\qquad
 S_{UV}(t)=Y_{UV}(t)/Y_{VU}(-t).
$$
Zeros count positively in ord. Inspection of the sine factors gives the stronger identity $Y_{VU}(-t)=Y_{UV}(t-2z)$, including the constants. Therefore
$$\begin{aligned}
 \operatorname{pord}_0 S_{UV}&=\chi(U,V)-\chi(V,U),\\
 \chi(U,V)&=\chi(V,[2z]U),\qquad
 \chi([x]U,[x]V)=\chi(U,V).                                      \tag{1}
\end{aligned}$$
The second line is the numerical Serre identity. Pole orders elsewhere are obtained by translating one argument. At irrational $w$ the shift $2z$ has infinite order modulo $2T$ **provided $2z/T$ is irrational**. This holds in ADE and the adjacent fold. In the reduced families $T=Aw+B$ with $A\ne B$ also gives this property. Hence a divisor of finite support on the circle satisfying the first-difference equation is unique. In particular changing a factorization by an arbitrary even function generally destroys the Serre identity. Equation (1) chooses a distinguished factorization at the divisor level.

In the integral translation ring modulo $[2T]=1$ let a check mean negating all exponents. The coefficient at $x$ of the following signed polynomial is $\chi([x]i,j)$:
$$
       ([-z+b]-[-z-b])\big((N_p)_{ij}-(\check N_p)_{ij}\big).           \tag{2}
$$
It is important to do coefficient extraction *before* evaluating a signed half-period. For a class $U$ put $q(U)=\chi(U,U)$. Every elementary tower has $q=1$ by the diagonal calculation in 13. At a simple pole of $S_{UV}$ with $q(U)=q(V)=1$,
$$q(U+V)=1+2\chi(U,V).$$
Thus the order alone does not tell whether the candidate has square 1 in this convention. An extension with no forward Euler term and one backward extension gives 1. This is a necessary condition for an exceptional object in an ordinary Euler realization. It is not by itself a sufficient test. The stable and unstable examples below both have square 1.

## 2. Simply laced case

Write $C_0=0,\ C_1=I,\ C_{d+1}=GC_d-C_{d-1}$ with $G$ graph adjacency. Extend to all integers by recurrence. In ADE $C_h=0,C_{h-1}=J$ for Coxeter number $h$ and duality $J$, hence $C_{d+h}=-JC_d$. The first singlet numerator consists of $C_d$ at $da$ for $1\le d<h$. Its antisymmetrization is the signed continuation on $d\bmod 2h$. Here $z-b=a,\ z+b=a+1$. Thus
$$
 \chi([da+l]i,j)=(C_{d+1})_{ij}(\delta_{l,0}-\delta_{l,-1}) .
                                                                    \tag{3}
$$
This includes all integer vertical differences $l$ and all horizontal differences $d$. Distinct translation components without these differences are orthogonal. The horizontal parity is fixed in a connected component by the bipartition.

Choose colours $c_i=0,1$. At vertical index $n$ use signed generators $E_{i,n}=(-1)^{c_i}[c_i a+n]i$. Within a parity component they form a basis as $i,n$ vary. Indeed, from two staggered adjacent layers the mesh determines all layers forward and backward by integer operations, with no additional relation since the same evolution already satisfies the duality period. Equivalently (4) on every finite set of consecutive layers is unimodular, giving independence once generation is established. One obtains
$$
 \chi(E_{i,n},E_{j,m})=(\delta_{ij}-c_iG_{ij})(\delta_{nm}-\delta_{m,n+1}).       \tag{4}
$$
This is the product of the Euler matrices in the simple bases, for arrows from colour 1 to colour 0 and vertical arrows $n\to n+1$. For a finite chart take the tensor product of the two path algebras. Tensoring length-one projective resolutions of simples gives the length-two resolution, so the product is the actual Euler form, not just a symmetric Cartan matrix. On the adjacent fold one retains the loop in the recurrence (3). It is also obtained by adding the conjugate channel on the simply laced cover. A bipartite basis (4) should not be applied to a loop as if its two ends had different colours.

For context [Keller, p. 5](https://arxiv.org/pdf/1001.1531#page=5) uses a category “associated with the tensor product $kQ\otimes kQ'$ of the path algebras of the quivers $Q$ and $Q'$” for Y-system periodicity. That is a mathematical precedent for this choice of algebra. The claims about the specific Toda divisor and the on-shell geometry here use the above computation, not a quoted spectrum theorem.

## 3. A local representation for the reduced diagrams

At the distinguished short endpoint take $A=V_1$, $E=1/s_j$ for its neighbour. On two columns use the sites
$$
          e_{x,y}=[x w+y]A,\qquad x=0,1,\quad y\in\mathbb Z .
$$
The complete Euler form between these sites is that of the **commutative grid**. Arrows increase either coordinate by one. The signed difference polynomial, retaining horizontal degrees $-1,0,1$ and integral vertical coordinates, is
$$                  (1-[-w])(1-[-1]).                          \tag{5}$$
This also holds on a leaf in ADE with one neighbour, by $C_3(i,i)=0$. It concerns a chart, not the entire category of modules on the affine diagram.

Here are verification details. At a short endpoint the $N_p$ string converts (2) to $([-a]-[-a-1])(M_{VV}-\check M_{VV})$ by telescoping. The centre $a$ yields exactly (5). By the leaf expansion, the only other possible slope $3a$ consists of $3a+h/E$ for $1\le h<E$ in W, with nonintegral displacement, hence invisible on this chart. Later slopes are too large. Translation through $2T$ cannot bring any of them back since the largest absolute slope in (2) is at most that of $T$ and $T$ has slope at least 2 in $w$. All reductions use irrationality. In C the centres of $M_{11}$ are simply $a,T-a$, by the right continuant. Thus the complete first-generator polynomial there is
$$                  (1-[-w])(1-[-1])(1-[T]).                    \tag{6}$$
This identifies the local grid on any width strictly less than the slope of $T$ in $w$. Width here means the number of columns. Globally the signed wrap at $T$ matters. In U the signed identification is by $(n+1,1)$. In W it exchanges two half-integral vertical sheets by $(n,1/2)$. For W the rule (6) alone does not describe the first long singlet of half width.

The sites of a narrow chart are independent since (5) or the unwrapped version of (6) is triangular with unit diagonal on every finite rectangle. In this chart the horizontal pair of sites supplies the width-one neighbour $R=j_E$. The vertical interval of length $p$ is the elementary $V_p$. In C the width-one higher horizontal labels are obtained by increasing the number of columns. This explains the exact rectangles in (3) of edges for C.

## 4. What extra data a representation carries

On a grid over the complex numbers use one-dimensional spaces on a finite connected order-convex set $D$, zero elsewhere, and identity maps wherever an arrow has both ends in $D$. This is a representation because a comparable pair in $D$ has its whole rectangular interval in $D$. In the two-column shapes of the stability calculation and the mixed rectangles of edges, $D$ is contractible as a square complex. Its endomorphisms are constants by connectedness. In fact these representations are exceptional. The cochain complex computing self-Ext, by the tensor product of the two path resolutions, has one copy of the field per occupied vertex, arrow and square in degrees zero, one and two. A square is counted when its opposite source and target are occupied, which here includes the other two vertices as well. Identity arrows give the ordinary cellular differences. Contractibility therefore kills the positive cohomology. No assumption on the signs of physical residues enters this argument.

A cut into two pieces gives a subrepresentation precisely when the piece is closed under all outgoing arrows inside $D$. In particular two filtrations of the same object can encode different pole factorizations. Mass and rapidity supply the phases of a central charge $Z(e_{x,y})=m_A\exp(i\pi(x w+y)/T)$, up to common rotation. Stability on any chart inside an open half-plane is defined here by **larger** phase on every nonzero proper subobject. This fixes the orientation convention, equivalently use opposite arrows and the other convention. It is a testable additional condition. See stability for the comparison to the diagram criterion.

euler.py checks the order polynomial, the full meromorphic translated $Y$ identity and C projection through rank eight, the ADE matrices including E₈, and 320 grid joins. It checks 22,580 proper subobjects and instability on either side of 44 sampled windows. Output.
