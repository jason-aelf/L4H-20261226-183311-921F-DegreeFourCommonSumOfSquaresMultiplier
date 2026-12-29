# A crossed coefficient on the connected rank-three family

Let \(u_1,\ldots,u_4,v\) be planar vectors and let \(A(t)\) be the
Gram matrix of \((u_1,0),\ldots,(u_4,0),(v,t)\). Set \(A_0=A(0)\),
\(B=A_0[1,2,3,4]\), \(J=\{1,2,3\}\), and \(I=J\cup\{5\}\).
The \(t^2\) coefficient of
\(\operatorname{per}(A(t)[I])\Delta_{(4,1)}(A(t),z)\)
cannot be a polynomial sum of squares over the reals.

Use the point permutation module modulo constants, with \(z_5=0\).
Define
\[
G(C,z)=\sum_{\sigma\in S_5}
 \prod_{i=1}^5 C_{i,\sigma(i)}
 \sum_{i=1}^5(z_i-z_{\sigma(i)})^2 .
\]
Then \(G=2\Delta_{(4,1)}\) in the induced metric. Define \(H(B,z)\)
by restricting the permutations to those that fix 5 and omitting
the \(i=5\) factor in the entry product. The coefficient of \(t^2\)
in \(\operatorname{per}(A(t)[I])G(A(t),z)\) is
\[
 Q=\operatorname{per}(A_0[I])H(B,z)
    +\operatorname{per}(B[J])G(A_0,z).
\]
Only the Gram entry \(a_{55}\) depends on \(t\). The permanent
contains \(a_{55}\) precisely in permutations that fix label 5.

## Necessary square-root space

Write \(x_i,y_i\) for the planar coordinates of the five columns.
The polynomial \(Q\) has degrees \((4,4,4,2,2)\) in the five
column blocks and degree \(2\) in \(z\). Every square root in
a putative SOS is homogeneous of degrees \((2,2,2,1,1)\) in the
column blocks and linear in \(z\). In each block the maximum and
minimum degrees of a sum of real squares are twice the extreme
degrees of its square roots. Leading and trailing homogeneous
parts give sums of squares without cancellation.

Use \(p_i=x_i+\mathrm{i}y_i\) and \(q_i=x_i-\mathrm{i}y_i\).
Rotation sends these to \(e^{\mathrm{i}\theta}p_i\) and
\(e^{-\mathrm{i}\theta}q_i\). Averaging a real square over
rotations gives a sum of squared complex moduli of its
frequency parts. Each part is spanned by
\(\prod_i p_i^{a_i}q_i^{d_i-a_i}z_j\), with
\(d=(2,2,2,1,1)\) and a fixed \(\sum_i a_i=h\).
Conjugation pairs \(h\) and \(8-h\), so we use \(4\le h\le8\).
Reflection in the first coordinate axis exchanges \(p_i\) and
\(q_i\). Averaging a squared complex modulus with its reflection
gives the sum of the squared moduli of the polynomials obtained
from the real and imaginary parts of its coefficient vector.
Thus the frequency parts may use real coefficient vectors.

Set \(v=(1,0)\). At each zero \(P\) of this section of \(Q\),
the real and imaginary parts of every frequency part must
vanish. Their directional derivatives must vanish along every
vector in the kernel of the section's Hessian at \(P\).
For a sum \(\sum_j R_j^2\), the Hessian at a common zero is
\(2\sum_j\nabla R_j\nabla R_j^{\mathsf T}\).
The checker uses the 15 configurations where each of the first
four columns is \((1,0)\) or \((0,1)\), at least one in the
second direction, and \(z_i=1\) precisely for columns in the
second direction. These are zeros because any permutation
with nonzero Gram monomial stays within each direction class.
The checker also evaluates the target at every zero.

The value and derivative equations are rational after splitting
each monomial into its real and imaginary parts. Their kernel
dimensions for \(h=4,5,6,7,8\) are \(58,42,13,1,0\).
For a rational basis \(g_i\) of each kernel, the corresponding
squared moduli lie in the real linear span of the products
\(g_i\overline{g_i}\) and
\(g_i\overline{g_j}+g_j\overline{g_i}\) for \(i<j\).

## Exact coefficient obstruction

Represent each coefficient after setting \(p_5=q_5=1\) by the
four remaining \(p_i\) exponents and the sorted pair of
representation indices. Multihomogeneity determines the
\(q_i\) exponents. The integer functional in the JSON
certificate has 282 terms. The verifier checks that it vanishes
on all 2706 products across the five frequency spaces.
The target is expanded using \(a_{ij}=p_iq_j+q_ip_j\).
This scales each term by \(2^8\) on substitution of the
\(x_i,y_i\). The verifier compares the entire reconstructed
polynomial to \(256Q\) and evaluates the functional on the
complex expansion as \(110592\).

In an SOS of the complete even quartic in \(t\), the \(t^2\)
coefficient can also include cross products \(2\sum_j f_jh_j\)
from even square roots \(f_j+t^2h_j\). The SOS question for the
complete product remains open, as does the unrestricted
quartic multiplier question.

The checker uses only the Python 3 standard library. From this
directory run:

    python3 check.py

Original notes, verification code and functional data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
