# The retained-column crossed coefficient for shape (3,2)

Let \(u_1,\ldots,u_4,v\) be planar vectors and let \(A(t)\) be the
Gram matrix of \((u_1,0),\ldots,(u_4,0),(v,t)\). Set \(A_0=A(0)\),
\(B=A_0[1,2,3,4]\), \(J=\{1,2,3\}\), and \(I=J\cup\{5\}\).
The entire product
\(\operatorname{per}(A(t)[I])\Delta_{(3,2)}(A(t),z)\)
is a real polynomial sum of squares.

Use the incidence kernel in the two-subset permutation module,
with the Euclidean metric induced by its ten subset coordinates.
Let
\[
G(C,z)=\sum_{\sigma\in S_5}
 \prod_{i=1}^5 C_{i,\sigma(i)}
 \sum_{S\in\binom{[5]}2}(z_S-z_{\sigma(S)})^2
 =2\Delta_{(3,2)}(C,z).
\]
Define \(H(B,z)\) by restricting the permutations to those that fix
5 and omitting the \(i=5\) factor in the entry product. The
coefficient of \(t^2\) in \(\operatorname{per}(A(t)[I])G(A(t),z)\) is
\[
 Q=\operatorname{per}(A_0[I])H(B,z)
    +\operatorname{per}(B[J])G(A_0,z).
\]
Only \(a_{55}\) depends on \(t\). The \(t^0\) coefficient is the
planar rank-two principal product. The \(t^4\) coefficient is
\(\operatorname{per}(B[J])H(B,z)\). By restriction to \(S_4\),
the latter is a sum of the previously certified planar four-column
principal products for \((3,1)\) and \((2,2)\). Multiplying the
separate SOS expressions by \(1,t^2,t^4\) therefore suffices.

## Exact certificate for the crossed coefficient

Use \(p_i=x_i+\mathrm{i}y_i\) and \(q_i=x_i-\mathrm{i}y_i\) for
each planar column. Replace each Gram entry by \(p_iq_j+q_ip_j\).
Under substitution this scales \(Q\) by \(256\). The checker
compares the entire reconstructed real polynomial to \(256Q\).

The certificate supplies ten rational Gram blocks in terms of
integer polynomial features. For each block of size \(n\), the
checker rounds the matrix to a scaled integer matrix at scale
\(2^{24}\), with entrywise error at most \(2^{-24}\). The operator
norm of the error is at most \(n2^{-24}\). Exact fraction-free
elimination proves the rounded matrix remains positive definite
after subtracting \(n2^{-24}I\), proving the positivity of the
original block. It expands all ordered Gram
products, with conjugation on one factor, and sums their
permuted copies over all six permutations of \(J\). It verifies
this sum equals six times the scaled target multiplied by the
positive stored common denominator. A complex modulus square
is the sum of the squares of the real and imaginary parts.

For the coefficient comparison, the four \(p_i\) exponents with
\(i\le4\) and the quadratic representation monomial are sufficient.
Each compared expression has column degrees \((4,4,4,2,2)\) and
in each monomial the total \(p\)-degree equals the total \(q\)-degree
and is 8. Thus the fifth \(p_i\) exponent and all five \(q_i\)
exponents are determined by the four stored exponents, so the
coefficient comparison proves the unrestricted polynomial identity.

The same verified product holds if any one of the first four
columns is omitted, by permutation. The term omitting column 5
was established separately by \(S_4\) branching. This gives the
common sum-of-four-permanents multiplier for shape \((3,2)\) on
the connected rank-three family described here.

The checker uses only the Python 3 standard library. From this
directory run:

    python3 check.py

Original notes, verification code and Gram data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
