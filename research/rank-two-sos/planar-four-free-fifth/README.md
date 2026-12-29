# A common quartic multiplier with one out-of-plane column

Let \(A\) be the Gram matrix of
\[
((u_1,0),(u_2,0),(u_3,0),(u_4,0),(v,t)),
\qquad u_1,\ldots,u_4,v\in\mathbb R^2,\quad t\in\mathbb R.
\]
Then \(P(A)=\sum_{|I|=4}\operatorname{per}(A[I])\) is a common
polynomial sum-of-squares multiplier for the five order-five
Specht gaps on this family. The identities are polynomial in
all eleven frame parameters and all representation coordinates
of each shape. Each of the five principal products is SOS
separately.

For an omission among indices 1 through 4, reduce by relabeling
to \(I=\{1,2,3,5\}\). The standard shape follows from the complete
height identity in the standard directory. Shape \((3,2)\)
uses the crossed coefficient certificate in the shape32 directory, with the planar constant
and the four-point branching term at degree four in the height.
Both are exact coefficient identities with purely rational
Gram certificates. The branch-lift.md note proves the
higher shapes \((3,1,1)\) and \((2,2,1)\) directly from the
shape \((3,2)\) identity. Shape \((2,1,1,1)\) is the permanent
times a squared norm on any three-row Gram frame by tensor
alternation.

For an omission of column 5, let \(B=A[1,2,3,4]\) and let
\(A_0\) be the matrix at height zero. The product has the
explicit expansion
\[
\operatorname{per}(B)\Delta_\lambda(A,w)
=\operatorname{per}(B)\Delta_\lambda(A_0,w)
+t^2\operatorname{per}(B)\sum_\mu\Delta_\mu(B,w_\mu).
\]
Only \(a_{55}\) changes from \(A_0\) to \(A\), by \(t^2\); its
permutation monomials are exactly those fixing index 5. Thus
the second term restricts to the orthogonal \(S_4\)
branching components. Its only nontensor summands require the
whole four-column permanent times the planar \((3,1)\) and
\((2,2)\) gaps. The first term is a five-column planar principal
product. Fixed orthogonal row changes and column relabeling
preserve the identities.
[Planar principal certificates](https://github.com/lean4human/L4H-20261226-183311-921F-DegreeFourCommonSumOfSquaresMultiplier/issues/2#issuecomment-8201741009) · [Four-column certificates](https://github.com/lean4human/L4H-20261226-183311-921F-DegreeFourCommonSumOfSquaresMultiplier/issues/2#issuecomment-8201931391)

The family includes connected rank-three Gram matrices. For
example, use \(u_i=(1,i-1)\), \(v=(1,4)\), and \(t=1\). All
off-diagonal Gram entries are positive. Every rank-three Gram
matrix with four frame columns in a common plane belongs to
this family after a fixed row change and relabeling. Unrestricted
three-row frames can have every four-column subframe spanning
three dimensions, and the original unrestricted multiplier
question remains open.

For the retained standard principal product, the coefficient
at \(t^2\) alone is not SOS. Its complete certificate uses
coupled even powers of \(t\).
[Standard crossed coefficient obstruction](https://github.com/lean4human/L4H-20261226-183311-921F-DegreeFourCommonSumOfSquaresMultiplier/issues/2#issuecomment-8202645162)

## Replay

Run with Python 3 from this directory:

    python3 -I standard/check.py
    python3 -I shape32/check.py

## Lean verification of the height expansion

`HeightExpansion.lean` verifies the Gram diagonal perturbation, the
restriction to permutations fixing the lifted column, and the
constant, quadratic and fourth-power terms in the product of two
weighted permutation sums. It uses Lean 4.35.0 and Mathlib
`56a005855ea17e0b0958f73ec801ae140b0a1679`.
The representation branching arguments are in the proof notes.
The rational Gram identities are checked by the Python replays above.
