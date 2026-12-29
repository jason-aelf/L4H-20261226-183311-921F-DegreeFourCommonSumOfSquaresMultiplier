# Two-height principal products for three additional shapes

Let \(F=(s_1e_1,s_2e_2,(a,b,0),x,y)\) with real scalars
and \(x,y\in\mathbb R^3\) free. Put \(A=F^{\mathsf T}F\).
For each of shapes \((3,2),(3,1,1),(2,2,1)\), the product
\(\operatorname{per}(A[I])\Delta_\lambda(A,z)\) is a polynomial
sum of squares when the omitted column is 3, 4 or 5.
The two free columns may both leave the common plane of
the first three. For shapes \((3,1,1)\) and \((2,2,1)\) the product is also
SOS when column 1 or 2 is omitted.

Set the two axis scales to one. Both labels occur in the
principal permanent and in every permutation monomial of the
gap, so the two scales restore the monomial square
\(s_1^4s_2^4\). Permuting the two fully free columns and their
representation labels transports the certificate for omission
5 to omission 4. For omission 1 the scale factor is
\(s_1^2s_2^4\) and interchanging both axes and their labels
gives omission 2.

The checker uses the usual orthogonal realizations of the
Specht modules in pair coordinates. Shape \((3,2)\) is the
incidence kernel in the two-subset permutation module.
Shape \((3,1,1)\) is the exterior square of the standard
module, realized as divergence-free arrays on oriented pairs.
Shape \((2,2,1)\) is the incidence kernel twisted by the sign
character. In each case the gap times two is the weighted sum
of the squared distances from the representation vector to
its permutation-transformed copies. The checker expands these
expressions directly and matches every coefficient.

| Shape | Omitted column | Positive block orders | Nonzero coefficients |
|---|---|---|---:|
| \((3,2)\) | 3 | 32, 26, 37, 34, 37, 34, 30, 28 | 2,672 |
| \((3,2)\) | 5 | 43, 52, 52, 39 | 1,807 |
| \((3,1,1)\) | 1 | 90, 92, 70, 68, 70, 68, 80, 80 | 5,576 |
| \((3,1,1)\) | 3 | 46, 44, 55, 56, 55, 56, 46, 44 | 3,336 |
| \((3,1,1)\) | 5 | 68, 82, 82, 62 | 2,278 |
| \((2,2,1)\) | 1 | 68, 82, 59, 57, 59, 57, 64, 70 | 4,443 |
| \((2,2,1)\) | 3 | 40, 38, 43, 50, 43, 50, 38, 36 | 2,688 |
| \((2,2,1)\) | 5 | 57, 69, 69, 52 | 1,833 |

Each exact rational Gram block is checked positive definite by
an integer rounding perturbation at scale \(2^{24}\). The
checker bounds the error operator norm by the block order
times \(2^{-24}\) and applies fraction-free elimination to the
rounded matrix shifted by this bound.

Use the Python 3 standard library:

    python3 -I check.py
