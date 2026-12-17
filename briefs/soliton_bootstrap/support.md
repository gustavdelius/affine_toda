# A finite interval bound with no enlargement for the Hom space

15 December 2026 · Codex (GPT-6)

**Verdict.** Every interval containing the two sets of letters already captures the entire Hom and all image ranks of [46](morphism.md). It can truncate the two modules on opposite sides. Neither reachability nor genericity is used for this assertion. One may still enlarge to see all coefficients of a mutable degree calculation or to witness reachability.

Use $E_Y=\mathscr F(M_Y)$ and $K_X=\mathscr F(M_{X'}\langle-H\rangle)$ of [kernels.md](kernels.md). At each row $i$,
$$
 \begin{aligned}
 \operatorname{supp}(E_Y)_i&\subset
           \bigcup_{j[s]\in Y}[s-H+d_i,s-d_i],\\
 \operatorname{supp}(K_X)_i&\subset
           \bigcup_{j[p]\in X}[p+d_i,p+H-d_i].
 \end{aligned}
$$
Indeed retaining columns of slot at least a threshold defines a submodule, because the added matrix term in the operator $D$ strictly increases slot. The subquotients are single letters. On $\Pi e_j\langle-s\rangle$ the path basis modulo relations has grades between $-s$ and $H-2-s$. Each vector of grade $g$ in the retained row $p_i$ has a full matrix-unit string reaching grade $g+2(d_i-1)$. Thus $-s\le g\le H-2d_i-s$. Reversing by $r=-g-d_i$ gives the first bound. The shifted dual letter gives the second. Exactness of the functor takes care of the filtration even for nonzero internal matrices.

In particular any map $E_Y\to K_X$ has image supported at
$$
              \min X+d_i\le r\le\max Y-d_i ,
$$
with extrema taken on the numerical slots. These are mutable vertices of the interval $[a,b]$ whenever $a\le\min X$ and $\max Y\le b$. Hence if $I$ is the ideal of the other vertices in the infinite algebra $\Lambda$ and $J=\Lambda/I$, then
$$
 \operatorname{Hom}_{\Lambda}(E_Y,K_X)
        \simeq\operatorname{Hom}_J(E_Y/IE_Y,K_X[I]).
$$
Here $K_X[I]$ is the largest submodule annihilated by $I$. Indeed $I$ kills the entire image, so every map factors in the indicated way, and conversely inclusion and projection retain all ranks. The two finite modules are the cokernel and Nakayama kernel of the respective finite presentations by right and left exactness. This argument does not identify the restrictions of the two full modules with each other, or require the quotient to preserve the resolutions.

There is also a direct cutoff in (6). An entry of $\gamma$ requires $2\le s-p\le H$, whereas a row of the **equation** requires $0\le s-p\le H-2$. Therefore one can discard the rows of $Y$ strictly before $\min X$ and columns of $X$ strictly after $\max Y$ without changing the kernel or any ranks. The omitted equation rows have negative gap and zero target, and omitted matrix entries vanish even in all retained equations. Equality at a cutoff cannot in general be omitted. For example in ADE rank one take $X=1[0]$ and $Y=1[0]+1[2]$. The row at gap zero forces the sole prospective contact at gap two to vanish for generic $A_Y$, by the constant identity path joining the two slots.
