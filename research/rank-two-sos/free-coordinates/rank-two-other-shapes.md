# The Specht blocks absent from a low-rank frame

Let $F$ have $r$ rows, with frame columns $f_1,\ldots,f_5\in\mathbb R^r$, and set $A=F^{\mathsf T}F$. Let $R_\lambda$ be the action on the Specht module $S^\lambda$, with its invariant positive definite inner product. The weighted operator in Lavi's gap is
\[
M_\lambda(A)=\sum_{g\in S_5}\left(\prod_i a_{i,g(i)}\right)R_\lambda(g).
\]
If the diagram of $\lambda$ has more than $r$ rows, then $M_\lambda(F^{\mathsf T}F)=0$ identically in the entries of $F$.

To see this, let $V=(\mathbb R^r)^{\otimes5}$ carry the orthogonal permutation action $\rho$, and let $v=f_1\otimes\cdots\otimes f_5$. We have $\prod_i a_{i,g(i)}=\langle\rho(g)v,v\rangle$. For each $u\in S^\lambda$ the map
\[
T_u(w)=\sum_{g\in S_5}\langle\rho(g)v,w\rangle R_\lambda(g)u
\]
is equivariant. Indeed, replacing $w$ by $\rho(h)w$ and setting $g=hk$ gives $T_u(\rho(h)w)=R_\lambda(h)T_u(w)$. In particular $T_u(v)=M_\lambda(A)u$.

Every equivariant map $S^\lambda\to V$ vanishes. Choose a nonzero polytabloid $e$ for a tableau of shape $\lambda$, and take the subgroup permuting $r+1$ entries of its first column. That subgroup acts on $e$ by its sign, by the defining column alternation of a polytabloid. On $V$, the alternating sum over the same subgroup is zero. In every tensor basis word, two of the chosen $r+1$ positions carry the same one of the $r$ basis letters, and the transposition of those two positions pairs the opposite signed contributions. Therefore the equivariant image of $e$ is zero. The polytabloids span $S^\lambda$, and each is a permutation of the chosen polytabloid, so the map vanishes. Taking the adjoint with respect to the invariant inner products gives the same conclusion for every equivariant map $V\to S^\lambda$, in particular $T_u=0$.

The gap in these blocks is consequently $\operatorname{per}(A)\lVert x\rVert_\lambda^2$. For any subset of columns indexed by $I$, let $v_I$ be their tensor product and $E_I$ the orthogonal projection averaging the permutations of those factors. Then $\operatorname{per}(A[I])=|I|!\lVert E_Iv_I\rVert^2$. Both this norm square and the norm square on the representation are SOS. Hence the quartic candidate $P(A)=\sum_{|I|=4}\operatorname{per}(A[I])$ multiplied by this gap is SOS. In rank two this covers $(3,1,1)$, $(2,2,1)$, and $(2,1,1,1)$ with all frame and representation coordinates free. The rank-two blocks $(4,1)$ and $(3,2)$ remain to be checked in general.

The gap normalization and polytabloid construction are as in Section 2.1 of Lavi's source. [Source](https://hexagonmath.org/pdf/2612.07578v2)
