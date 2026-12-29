# Exact SOS reduction for one fixed Gram column

Let the fifth column of the real two-row Gram factor be \(e_1\), with the
first four columns and the representation vector varying freely. Write
\(g_\lambda\) for the quadratic form defining the permanental gap in
representation \(\lambda\). We study a single product
\(p=\operatorname{per}(A[I])g_\lambda\) at a time, with a positive scaling
factor of 2 in the implemented squared-difference normalization. The four cases below
represent omission of either column 5 or a free column, by symmetry.

## Derivative restrictions

Take an orthogonal frame with each column assigned to one of two clusters,
whose column vectors are \(e_1\) and \(e_2\). The fifth column belongs to the
first cluster. The Gram permutation weight is 1 on the subgroup preserving
the clusters and 0 elsewhere, so the normalized representation operator is
the average over this subgroup. Its action on each cluster-invariant vector
is the identity, making the gap zero there.

For \((4,1)\), use the indicator of the second cluster in the permutation
representation modulo constants. In coordinates obtained by subtracting the
fifth coordinate, this gives the cluster membership bits of the four free
columns. For \((3,2)\), use the two-subset permutation representation and
its incidence kernel. Let the cluster sizes be \(n\) and \(k\). Assign
\(-k(k-1)\) to each pair in the first cluster, \(-n(n-1)\) to each pair in
the second, and \((k-1)(n-1)\) to each cross-cluster pair. The incident weights
at a vertex in the first cluster sum to
\(-(n-1)k(k-1)+k(k-1)(n-1)=0\), and at a vertex in the second they sum to
\(-(k-1)n(n-1)+n(k-1)(n-1)=0\). This vector lies in the incidence
kernel, is cluster-invariant, and is nonzero when both clusters have at least
two columns.

If \(p=\sum_j q_j^2\), then at a real zero \(a\) of \(p\) all \(q_j(a)=0\)
and \(H_p(a)=2\sum_j \nabla q_j(a)\nabla q_j(a)^{\mathsf T}\).
Thus for \(u\in\ker H_p(a)\), each \(D_uq_j(a)=0\). The original half
multidegrees of the square factors follow by separately scaling each free
column and the representation vector. In each scaling, the coefficient of
the highest or lowest power in a sum of squares is itself a sum of squares,
so every factor has the same prescribed degree for that scaling. Reflection
of the second row preserves \(p\), so averaging a Gram form with its
reflection makes the two parities independent. `exact_faces.py` applies the
value and first derivative equations to each half-multidegree basis using
rational row reduction. An SOS exists precisely when one exists on the
resulting feature spaces, since every original SOS can be expressed using
these spaces after reflection averaging.

## Stabilizer averaging

The stabilizer of the chosen omitted column acts on each derivative feature
space. `exact_symmetry.py` checks invariance at every group element and uses
character inner products to compute the irreducible multiplicities. All
irreducibles in these groups have real endomorphism algebra \(\mathbb R\),
so the averaged SOS search uses one PSD block per multiplicity space.

| Shape | Omitted column | Reflection blocks before reduction | Derivative feature dimensions | Stabilizer | First parity multiplicity blocks | Second parity multiplicity blocks |
|---|---|---|---|---|---|---|
| \((4,1)\) | Fixed | 164, 160 | 149, 115 | \(S_4\) | 12, 25, 11, 13, 1 | 11, 18, 9, 10, 2 |
| \((4,1)\) | Free | 108, 108 | 77, 79 | \(S_3\) | 19, 25, 8 | 19, 26, 8 |
| \((3,2)\) | Fixed | 205, 200 | 195, 170 | \(S_4\) | 9, 27, 20, 20, 5 | 8, 23, 16, 19, 4 |
| \((3,2)\) | Free | 135, 135 | 113, 117 | \(S_3\) | 20, 39, 15 | 21, 40, 16 |

The first parity has even second-row degree when the fixed column is omitted,
and the second parity has even second-row degree when a free column is omitted.
The irreducible order is \((4),(3,1),(2,2),(2,1,1),(1^4)\) for \(S_4\)
and \((3),(2,1),(1^3)\) for \(S_3\).

The Gram certificates below include explicit features, so the verification does not use the basis discovery scripts.

## Constructing the Gram equations

For each irreducible character \(\chi\), first apply its unnormalized
character projection \(\sum_{s\in G}\chi(s)\rho(s)\) to the derivative
feature space. Then average over a subgroup \(H\) with a one-dimensional
fixed subspace in that irreducible, using the sign character of \(H\) in
the \((2,1,1)\) case. The subgroups for the standard representations
\((2,1)\) and \((3,1)\) are \(S_2\) and \(S_3\), respectively. For
\((2,2)\) take \(S_2\), and for \((2,1,1)\) take \(S_3\) with the sign
weight. For one-dimensional irreducibles use the trivial subgroup.
The rank-one property is checked by the character trace of the subgroup
projection. Selecting a basis of the projected vectors by exact row
reduction gives polynomials \(f_1,\ldots,f_m\), one dimension per
irreducible copy. Group averaging of their Gram form with symmetric
PSD matrix \(X\) produces
\[
\frac1{|G|}\sum_{s\in G}\sum_{i,j} X_{ij}(\rho(s)f_i)(\rho(s)f_j).
\]
For the exact verifier, multiply the identity by \(|G|\) and compare the
integer coefficients directly. The arbitrary positive scaling of each
basis vector only changes the Gram matrix by congruence. This construction
spans the invariant Gram forms in each isotypic component, since averaging
a rank-one projection on an irreducible gives a positive scalar multiple
of the irreducible identity.

## Exact certificates

| Gap shape | Omitted column | Exact coefficient rank | Number of Gram blocks | Gram denominator |
|---|---|---:|---:|---:|
| \((4,1)\) | Fixed | 188 | 10 | 301989888 |
| \((4,1)\) | Free | 340 | 6 | 24461180928 |
| \((3,2)\) | Fixed | 245 | 10 | 7247757312 |
| \((3,2)\) | Free | 499 | 6 | 97844723712 |

Each Gram block is positive definite and the coefficient identities hold
exactly. Run `python3 audit_one_fixed.py` for all four certificates. The
audit uses the integer feature lists embedded in their JSON files, expands
the target directly from the gap definition, substitutes every stabilizer
element into the expanded Gram polynomial, and checks positive definiteness
by rational elimination. It requires only the standard library and the
sparse arithmetic and coordinate embedding from the previous
`free-coordinates/independent-audit.py`.

Column permutation takes the free omitted index 3 to each of the other
free indices, with the corresponding permutation of the representation
coordinates. Thus all five principal terms give SOS products with both
gaps on the fixed section. The other three gap shapes have at least three
rows and reduce in rank two to the permanent times the squared norm of
the representation vector, by the alternation on a height-three tableau column in the tensor
representation. The permanent of a real Gram matrix is SOS, as the squared
norm of the symmetrized column tensor with a positive scalar normalization.
This also applies to each principal permanent. Hence the quartic sum
works for all five gap shapes on the fixed section.

## Lifting the rank-two result

Write \(c\) for the fifth column and use the linear row transform
\[
T_c(x)=(c\cdot x,\det(c,x)).
\]
It satisfies \(T_c^\mathsf TT_c=\|c\|^2I\) and \(T_c(c)=\|c\|^2e_1\).
For a chosen principal permanent times a gap, the total Gram-matrix
degree is 9. The fifth column has degree \(2d\) in the Gram factor, with
\(d=1\) when it is omitted and \(d=2\) otherwise. By homogeneity the
fixed-section polynomial evaluated at the transformed free columns equals
\(\|c\|^{2(9-2d)}\) times the original polynomial. This is a polynomial
identity, since it holds wherever \(c\ne0\) and both sides are polynomials.
Consequently each fixed-section SOS gives a full-variable SOS after
multiplication by \(a_{55}^7\) or \(a_{55}^5\), respectively. Multiply the
second type by the square \((a_{55})^2\) before adding the five principal
terms. Permuting columns and adding then gives the symmetric common
multiplier
\[
P(A)\sum_{i=1}^5 a_{ii}^7.
\]
A lower-degree lift follows by fixing a retained column for every
principal term. For each pair \((I,i)\) with \(i\in I\), permute the
free-omission certificate so that column \(i\) is fixed, and apply the
lift with exponent 5. Summing gives the symmetric degree-nine common
multiplier
\[
M_9(A)=\sum_{|I|=4}\operatorname{per}(A[I])\sum_{i\in I}a_{ii}^{5}.
\]
For all five gap shapes the identity holds on every real two-row Gram
factor, including rank zero and rank one. The fixed-section certificate
does not establish that the quartic multiplier itself works as an SOS
in all Gram-factor coordinates.
