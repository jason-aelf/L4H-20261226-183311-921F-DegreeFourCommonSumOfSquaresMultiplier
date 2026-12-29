# From shape (3,2) to the two higher-row shapes

Let \(u_1,\ldots,u_4,v\) be arbitrary real planar columns and
let \(A(t)\) be the Gram matrix of
\((u_1,0),\ldots,(u_4,0),(v,t)\). Put \(A_0=A(0)\) and
\(B=A_0[1,2,3,4]\). If a principal product is SOS on this family
for shape \((3,2)\), the corresponding principal products are
SOS for \((3,1,1)\) and \((2,2,1)\). In particular this holds for
all five principal products, by the published shape \((3,2)\)
certificate for a retained fifth column, its relabelings, and
the branching argument for the product omitting column 5.
[Shape \((3,2)\) certificate](https://github.com/lean4human/L4H-20261226-183311-921F-DegreeFourCommonSumOfSquaresMultiplier/issues/2#issuecomment-8202768693)

For a real orthogonal representation \(W_\lambda\) with action
\(R_\lambda\), write
\[
M_\lambda(A)=\sum_{\sigma\in S_n}
 \left(\prod_i a_{i,\sigma(i)}\right)R_\lambda(\sigma).
\]
For any Gram matrix \(A\) of real columns, the polynomial
\(\langle w,M_\lambda(A)w\rangle\) is SOS in the frame and
representation coordinates. To see this, take the tensor
\(s=f_1\otimes\cdots\otimes f_n\) and denote by \(E\) the
orthogonal projector obtained by averaging the diagonal action of
\(S_n\) on the tensor space tensored with \(W_\lambda\).
The tensor inner product with its permuted copy is exactly the
Gram permutation monomial. Thus
\[
\langle w,M_\lambda(A)w\rangle
 = n!\langle s\otimes w,E(s\otimes w)\rangle
 = n!\|E(s\otimes w)\|^2 .
\]
This gives an SOS in any fixed orthonormal coordinates. The
usual permanent is the trivial-representation instance.

Since only \(a_{55}\) changes with \(t\), we have
\[
M_\lambda(A(t))=M_\lambda(A_0)
+t^2\!\!\sum_{\sigma\in S_4}
 \left(\prod_{i=1}^4 b_{i,\sigma(i)}\right)R_\lambda(\sigma).
\]
On the rank-two Gram matrix \(A_0\), the weighted operators for
\(\lambda=(3,1,1)\) and \((2,2,1)\) vanish by tensor alternation
in three positions. Both restrict to \(S_4\) with two orthogonal
summands. The partitions of the summands are
\[
 (3,1,1)\downarrow=(3,1)\oplus(2,1,1),\qquad
 (2,2,1)\downarrow=(2,2)\oplus(2,1,1).
\]
The corresponding decomposition of shape \((3,2)\) is
\((3,1)\oplus(2,2)\).

On the higher-row shape's \((2,1,1)\) summand, the remaining
weighted operator from \(B\) also vanishes by planar alternation.
The gap is the product of the permanent and a squared norm.
On the other summand, of shape \(\mu=(3,1)\) or \((2,2)\), use
a fixed isometric \(S_4\)-intertwiner into the copy of \(\mu\)
inside \(W_{(3,2)}\). For \(w\in W_\mu\) and \(w'\) its image,
the \(\operatorname{per}(A(t))\) terms and the \(t^2\)-weighted
operator terms agree. Therefore
\[
\Delta_\lambda(A(t),w)=
  \Delta_{(3,2)}(A(t),w')
  +\langle w', M_{(3,2)}(A_0)w'\rangle.
\]
The first term becomes SOS after multiplication by the principal
permanent by hypothesis. The second becomes SOS by the tensor
identity, the permanent SOS, and closure of SOS under
multiplication. The higher-row gap splits into the two summands
exactly, because its planar weighted operator vanishes and all
the changing permutation weights lie in \(S_4\). Adding the
two established SOS expressions proves the lift for any
principal product.

The final shape \((2,1,1,1)\) has a four-cell column. Tensor
alternation in four positions makes its weighted operator
identically zero on the three-row Gram family. Its gap is again
a permanent times a squared norm.
