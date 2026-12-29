# Exact SO(2) reduction for the unrestricted rank-two quartic candidate

Write the five real two-row Gram columns as \(x_i=(u_i,v_i)\), let
\(P(A)=\sum_{|I|=4}\operatorname{per}(A[I])\), and let \(g_\lambda\)
be the quadratic form defining the representation gap. Only the
\((4,1)\) and \((3,2)\) shapes need inspection because rank-two alternation
makes each other gap the permanent times a squared norm.

## Separating the five principal summands

The geometric degree of \(P(A)g_\lambda\) is 18 and the degree in the
representation coordinates is 2. In any polynomial SOS decomposition,
every square factor therefore has geometric degree 9 and is linear in
the representation coordinates. To see this, independently scale either
group of variables by a real indeterminate. At the highest and lowest
occurring powers the coefficient contributed by the SOS is itself a sum
of squares of the extreme parts, so it can vanish identically only when
every such part vanishes. The same argument scaling each column separately
bounds its degrees in each factor between 1 and 2. Each allowed factor
monomial thus has degree 1 in exactly one column and degree 2 in the others.

The target is invariant under independently negating the five columns.
Average the SOS over these 32 sign changes, removing cross-products of
factor monomials whose unique degree-one columns differ. The result is a
sum of five SOS polynomials, each supported in the multidegree of the
corresponding principal term. Distinct multidegrees are linearly
independent. Thus the quartic sum times the gap is SOS precisely when each
principal term times the gap is SOS. Column permutation, acting also on the
representation coordinates, reduces this to the term omitting column 5.

## Complex rotation frequencies

Set \(Z_i=u_i+iv_i\) and \(\bar Z_i=u_i-iv_i\), treated as independent
formal variables related by conjugation on the real domain. The half
multidegree in the five columns is \((2,2,2,2,1)\). A monomial with total
\(Z\)-degree \(s\) has rotation weight \(2s-9\). Averaging over simultaneous
row rotations decomposes an SOS into Hermitian Gram blocks, one for each
positive weight \(1,3,5,7,9\). More explicitly, a real factor splits into
complex Fourier components \(q_w\) and the average of its square is
\(2\sum_{w>0}|q_w|^2\). The row reflection \(v_i\mapsto-v_i\) conjugates
the complex variables, so averaging reduces each Hermitian matrix to its
real symmetric part. Conversely a real symmetric PSD Gram form at a
positive weight gives a real SOS by writing every squared modulus as the
sum of squares of its real and imaginary parts.

For a full multidegree monomial of weight \(w\), fixing column 5 to
\((1,0)\) removes its fifth-column factor. The removed power of \(Z_5\)
is uniquely determined by \(w\) and the other four powers. For the
target, the same uniqueness holds at weight zero and full column degrees
\((4,4,4,4,2)\). This makes the coefficient comparison on the section
injective among the completely lifted invariant polynomials. The code
translates its real section coefficients to complex coefficients by
\(u_i=(Z_i+\bar Z_i)/2\) and \(v_i=(Z_i-\bar Z_i)/(2i)\).
It multiplies by \(2^{16}\) to keep integral target coefficients.

## Exact derivative constraints and stabilizer averaging

At the orthogonal equality frames of the fixed section, every real SOS
factor vanishes and its gradient annihilates the kernel of the target
Hessian. For a complex weight component the same constraints apply to
both its real and its imaginary parts because each squared modulus is
itself a sum of two real squares. The fixed-section derivative equations
are applied after exact expansion of the allowed weight monomials. The
necessary derivative restrictions preserve the existence of an SOS.
Averaging each remaining Gram matrix over the permutations of the
four retained columns then gives small PSD matrices indexed by the
irreducible multiplicities.

The supplied audit reconstructs the full polynomial identity and checks every rational Gram block.

## Verified standard-block certificate

For \((4,1)\) the allowed feature dimensions at weights \(1,3,5,7,9\)
are \(80,44,7,0,0\). Permutation averaging leaves 13 PSD blocks of sizes
\[
(4,11,7,9,2),\quad (2,6,4,5,1),\quad (1,1,1)
\]
at the first three weights. The 205 Gram variables satisfy an exact
coefficient system of rank 56. The saved Gram matrices are positive
definite, and the full identities replay using exact arithmetic.

Run `python3 audit_frequency.py frequency-gram-41.json` from this directory.
The audit reads explicit integer feature polynomials and checks the
coefficient identity directly in all five complex Gram columns. The audit uses only the Python standard library. It does not invoke the
fixed-section constructor or the numerical optimization.

For \((3,2)\) the allowed feature dimensions are \(135,90,30,0,0\).
The corresponding nonempty PSD blocks have sizes
\[
(5,17,13,16,5),\quad (3,11,9,11,3),\quad (3,4,4,1).
\]
Their upper triangular parts have 626 Gram variables.

## Quartic multiplier for all real rank-two factors

The two directly verified principal-product certificates can be compared
as follows. Every listed Gram matrix is positive definite.

| Shape | Nonempty Gram blocks | Upper triangular variables | Target monomials |
|---|---:|---:|---:|
| \((4,1)\) | 13 | 205 | 2414 |
| \((3,2)\) | 14 | 626 | 3659 |

For a certificate matrix \(X_b\) and its list of full complex polynomial
features \(f_b\), the verified identity is
\[
2^{17}\operatorname{per}(A[\{1,2,3,4\}])g_\lambda(A,w)
 =\frac{1}{24}\sum_{\sigma\in S_4}\sum_b
 (\sigma f_b)^{\mathsf T}X_b\overline{\sigma f_b}.
\]
Here the gap is normalized as \(\operatorname{per}(A)\|w\|^2\) minus
its weighted representation quadratic form. Each matrix is given as its
integer upper triangle divided by the common positive denominator in the
certificate. Restricting the complex variables to conjugate pairs
identifies the right side with a sum of squared moduli, hence with a real
polynomial SOS. Apply any column permutation, along with its induced
change of representation coordinates, to move the omitted index from 5
to any of the other four positions. Adding the five identities yields the
quartic multiplier for these two gaps. For each other shape, rank-two
alternation makes the representation operator vanish. The gap is then
the product of the permanent \(\operatorname{per}(A)\)
and a squared norm, so the quartic multiplier also gives SOS in those
three cases by the [rank-two tensor argument](../free-coordinates/rank-two-other-shapes.md) and the Gram-tensor permanent identity. Every real Gram matrix
of rank at most two admits this two-row factorization.

Replay both certificates together using
`python3 audit_frequency.py` or specify either certificate as a positional
argument. The check compares the full five-column identity and reads only
the JSON certificates. Higher-rank Gram factors are outside this result.

Both identities were independently replayed in exact rational arithmetic. The audit checks every coefficient and every Gram pivot. The original text, verifier and certificate data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
