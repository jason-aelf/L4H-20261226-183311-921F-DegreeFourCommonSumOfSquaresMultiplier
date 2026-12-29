# The quartic multiplier on two orthogonal block families

Let \(u_1,\ldots,u_4\in\mathbb R^2\) and \(t\in\mathbb R\) be free.
Take the five columns of a real three-row frame to be
\[
(u_1,0),\ldots,(u_4,0),\ (0,0,t).
\]
Their Gram matrix is \(A=B\oplus[t^2]\), with
\(B_{ij}=u_i\cdot u_j\). The quartic polynomial
\(P(A)=\sum_{|I|=4}\operatorname{per}(A[I])\) is a common SOS
multiplier for the five gaps in this parameterization. In particular
the family includes rank-three matrices when the first four columns
span the plane and \(t\ne0\). The same identity applies after any
fixed orthogonal change of the frame coordinates or a permutation
of the five columns and the corresponding representation coordinates.

## Reducing the five-point blocks

Write \(g_\lambda\) for the gap with the normalization
\(\operatorname{per}(A)\|w\|^2-\langle w,M_\lambda(A)w\rangle\),
where \(M_\lambda(A)\) is the matrix representation of the weighted
permutation sum. All permutations moving index 5 have zero weight.
The remaining weights are \(t^2\) times their weights for \(B\).
Restricting the representation to the permutations that fix index 5
and decomposing it orthogonally therefore writes the gap as \(t^2\)
times the sum of the order-four gaps on its components. The branching
rule removes one corner from the diagram and gives these components.

| Five-point shape | Four-point shapes |
|---|---|
| \((4,1)\) | \((4),(3,1)\) |
| \((3,2)\) | \((3,1),(2,2)\) |
| \((3,1,1)\) | \((3,1),(2,1,1)\) |
| \((2,2,1)\) | \((2,2),(2,1,1)\) |
| \((2,1,1,1)\) | \((2,1,1),(1^4)\) |

The \((4)\) gap vanishes. For \((2,1,1)\) and \((1^4)\), column
alternation in the diagram forces the weighted operator on a
two-row Gram matrix to vanish. Indeed it is obtained from the
permutation action on the fourfold tensor power of \(\mathbb R^2\),
where every alternation on three or more factor positions vanishes.
Their gaps are \(\operatorname{per}(B)\) times the norm squared of
their representation vectors. A real Gram permanent is itself SOS,
by the squared norm of the symmetrized tensor of its frame columns.

The multiplier on the block family is
\[
P(A)=\operatorname{per}(B)+t^2
\sum_{|J|=3}\operatorname{per}(B[J]).
\]
It remains to check \(\operatorname{per}(B[J])g_\mu(B,w)\) for
\(|J|=3,4\) and \(\mu=(3,1),(2,2)\). For size three, column
permutation reduces to \(J=\{1,2,3\}\). Multiplication by \(t^2\)
or \(t^4\), substitution of the linear representation coordinates
from the orthogonal decomposition, and summation preserve SOS.

## Four exact planar identities

The \((3,1)\) coordinates come from the four-point permutation
representation modulo constants. The \((2,2)\) coordinates come
from the action on the three perfect matchings of four points,
again modulo constants. The action on matchings induces a surjection
\(S_4\to S_3\). Hence the two-dimensional summand is irreducible and
is the \((2,2)\) Specht representation. The invariant metric in each
case is the one on the mean-zero representative. With the last
coordinate set to zero, squared coordinate differences compute twice
the associated gap, since subtracting the mean changes none of the
differences.

The certificate stores integer feature polynomials in
\(Z_i=u_{i1}+iu_{i2}\), their conjugates and the real representation
coordinates. It stores each rational positive definite Gram matrix
using an integer upper triangle and common denominator.
Writing \(G_J\) for the permutations stabilizing \(J\), the audited
identity is
\[
2^{|J|+5}\operatorname{per}(B[J])g_\mu(B,w)
=\frac{1}{|G_J|}\sum_{s\in G_J}\sum_b
(s f_b)^{\mathsf T}X_b\overline{s f_b}.
\]
The positive scalar on the left comes from replacing each Gram input
by twice the inner product and using the squared-difference form of
twice the gap. Squared moduli on the right turn into real sums of
squares by taking real and imaginary parts.

| Shape | Size of \(J\) | Gram block orders | Nonzero target coefficients |
|---|---:|---|---:|
| \((3,1)\) | 3 | 18, 6 | 318 |
| \((3,1)\) | 4 | 36, 27, 9 | 504 |
| \((2,2)\) | 3 | 11, 7, 2 | 149 |
| \((2,2)\) | 4 | 20, 17, 9, 2 | 247 |

Run `python3 audit_four.py` from this directory to re-expand the
identities and verify positive definiteness by exact integer
elimination. It uses only the Python standard library and the JSON
certificates. The general three-row frame, with all five columns
allowed to interact, remains open.

## A three-plus-two block family, including rank four

The quartic multiplier also works on \(A=B\oplus C\), where \(B\)
is the Gram matrix of three arbitrary planar columns and \(C\) is
the Gram matrix of two arbitrary real columns. Taking the two blocks
in orthogonal subspaces realizes this family, which can have rank four.

The only permutations with possibly nonzero weights preserve both
blocks. Let \(S_3\) act on the first block, and let the transposition
of the two other columns act by \(\epsilon\in\{+1,-1\}\) on its
orthogonal eigenspaces. Each eigenspace is invariant under \(S_3\).
Decompose each further into orthogonal \(S_3\) irreducibles. In one
such summand, of shape \(\nu\), the weighted operator equals
\(m_\epsilon(C)M_\nu(B)\), where
\[
m_+(C)=\operatorname{per}(C)=c_{11}c_{22}+c_{12}^2,
\qquad
m_-(C)=\det(C)=c_{11}c_{22}-c_{12}^2.
\]
The block gap is therefore
\[
m_\epsilon(C)g_\nu(B,w)
+\bigl(\operatorname{per}(C)-m_\epsilon(C)\bigr)
 \operatorname{per}(B)\lVert w\rVert^2.
\]
Both \(m_\epsilon(C)\) are SOS in the frame coordinates, by the
symmetrized tensor identity for the permanent and the Cauchy–Binet
identity for the Gram determinant. The difference is zero or
\(2c_{12}^2\). The principal four-by-four permanents are either
\(\operatorname{per}(B[J])\operatorname{per}(C)\) for a two-element
\(J\), or \(\operatorname{per}(B)c_{ii}\). Thus the extra checks
are the three-point standard gap times the two- or three-column
principal permanent. The trivial gap vanishes and the sign gap equals
\(\operatorname{per}(B)\lVert w\rVert^2\) by planar alternation.

The audit also verifies the two saved three-point certificates.
They use the same normalization and exact complex Gram expansion,
with the scalar \(2^{|J|+4}\) on the target. The block orders are
\(4\) for a two-column principal permanent and \(8,6\) for the
whole three-column permanent. The nonzero target coefficient counts
are \(39\) and \(57\), respectively. The two files are
`gram-21-2.json` and `gram-21-3.json`.

Together the two block families cover every block-diagonal real
Gram matrix of rank at most three with positive diagonal and at least
two nonempty blocks, up to permutation. To see this, choose a singleton
block if there is one. Its rank is one, so the other four columns have
Gram rank at most two. With no singleton, the only nontrivial partition
of five is three plus two. The two-column block has rank at least one,
so the three-column block has rank at most two.

Original notes, verification code and Gram data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
