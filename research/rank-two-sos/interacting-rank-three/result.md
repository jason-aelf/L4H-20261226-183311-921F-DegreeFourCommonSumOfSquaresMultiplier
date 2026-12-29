# The quartic SOS multiplier on three orthogonal axes and two free columns

For
\[
F=(s_1e_1,s_2e_2,s_3e_3,x,y),\qquad
s_1,s_2,s_3\in\mathbb R,\quad x,y\in\mathbb R^3,
\]
write \(A=F^{\mathsf T}F\). The polynomial
\(P(A)=\sum_{|I|=4}\operatorname{per}(A[I])\) multiplies
all five order-five Specht gaps into real polynomial sums of
squares in these nine frame variables and all representation
coordinates. The assertion extends to any fixed orthogonal
change of the three axes and any column relabeling. The family
includes rank-three matrices with connected Gram graphs.
For example, \(s_i=1\), \(x=(1,1,1)\) and \(y=(1,2,3)\).

## Reduction to eight identities

Set \(s_1=s_2=s_3=1\). Scaling a column by \(s\) scales
each full Gram permutation monomial by \(s^2\). It also
scales each principal Gram permutation monomial retaining
that column by \(s^2\). Thus restoring the scalars in a
principal product multiplies the section product by the
square of \(\prod_i s_i^{d_i}\), where \(d_i=2\) when fixed
column \(i\) is retained and \(d_i=1\) otherwise. This
polynomial identity holds for zero scalars as well.

Simultaneously permuting axes and their fixed column labels
covers all three omissions of a fixed column. Swapping
the two free columns covers both omissions of a free column.
The corresponding linear substitutions on the Specht input
coordinates preserve SOS. Therefore a certificate for each
type suffices for all five principal products by addition.
The weighted operator of shape \((2,1,1,1)\) vanishes for
every three-row Gram factor, by alternation in four tensor
positions. Its gap is the permanent times a squared norm.
Gram permanents are themselves SOS by the squared norm of
the symmetrized tensor, which completes this shape.

For \((4,1)\), use the point permutation representation
modulo constants. For \((3,2)\), use the incidence kernel
in the two-subset permutation representation, with the
induced Euclidean metric. For \((3,1,1)\), use the second
exterior power of the standard representation, with the
metric in the orthonormal basis \(e_a\wedge e_b\), \(a<b\).
Its coordinates are the divergence-free skew-symmetric
pair arrays. The six coordinates indexed by \(a<b<5\)
determine the other four. For \((2,2,1)\), use the
\((3,2)\) realization tensored with the sign representation,
since the diagrams are conjugate. Under a permutation this
action has its additional scalar sign. The exterior-power
and conjugate-diagram identifications are the usual Specht
hook and sign-twist identities. An invariant metric on an
irreducible Specht module is unique up to positive scale,
so these realizations preserve the SOS claims. [Lavi, Section 2.1](https://hexagonmath.org/pdf/2612.07578v2)

## Exact certificates

The certificate identity for each of the eight sections is
\[
2\operatorname{per}(A[I])\Delta_\lambda(A,w)
=\sum_b f_b^{\mathsf T}X_b f_b .
\]
Here \(f_b\) are explicit rational polynomials, and each
\(X_b\) is a rational positive definite matrix. The factor
two comes from the difference-of-coordinates expression
for the gap. The audit independently reconstructs the gap
from the quadratic form of the weighted permutation action,
multiplies by the principal permanent and compares all
coefficients. Positive definiteness is checked by exact
rational elimination. All eight checks use only the
Python standard library.

| Shape | Omitted column | Gram block orders | Nonzero target coefficients |
|---|---|---|---:|
| \((4,1)\) | Axis | 27, 20, 20, 20 | 330 |
| \((4,1)\) | Free | 8, 8, 8, 6 | 126 |
| \((3,2)\) | Axis | 39, 31, 31, 31 | 937 |
| \((3,2)\) | Free | 12, 12, 12, 12 | 399 |
| \((3,1,1)\) | Axis | 63, 44, 44, 44 | 1,134 |
| \((3,1,1)\) | Free | 23, 23, 23, 18 | 486 |
| \((2,2,1)\) | Axis | 48, 37, 37, 37 | 943 |
| \((2,2,1)\) | Free | 19, 19, 19, 15 | 403 |

Certificate filenames use zero-based omitted indices 0
(axis) and 4 (free). Run `python3 audit_triple.py` from this
directory. The discovery split uses row parity and exact
derivative constraints at orthogonal cluster frames. It
then uses numerical Gram searches and exact rational
corrections. The direct audit reads the final feature
lists and does not require those search steps.

The parameterization assumes three mutually perpendicular
frame columns. The unrestricted three-row and general-rank
quartic questions remain open. The file `bridge.md` proves a
separate principal-product identity in the family with four
arbitrary planar columns and an unrestricted fifth column.

Original notes, verification code and Gram data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
