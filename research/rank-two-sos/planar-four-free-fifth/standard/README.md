# The coupled standard product with one out-of-plane column

Let \(u_1,\ldots,u_4,v\) be planar vectors and let \(A(t)\) be the
Gram matrix of \((u_1,0),\ldots,(u_4,0),(v,t)\). Use
\(J=\{1,2,3\}\) and \(I=J\cup\{5\}\). The complete polynomial
\(\operatorname{per}(A(t)[I])\Delta_{(4,1)}(A(t),z)\)
is a sum of squares in all the planar, height, and representation
variables. By relabeling, the same holds for each omission of
one of the first four columns. The principal product omitting
column 5 also holds by the planar certificate and \(S_4\)
branching.

The standard representation uses point coordinates modulo
constants, with \(z_5=0\). The checker expands the weighted sum
\[
\sum_{\sigma\in S_5}
  \prod_{i=1}^5 a_{i,\sigma(i)}
  \sum_{i=1}^5(z_i-z_{\sigma(i)})^2
   = 2\Delta_{(4,1)}(A(t),z).
\]
Write \(p_i=x_i+\mathrm{i}y_i,\ q_i=x_i-\mathrm{i}y_i\) for the
five planar columns. The checker computes a scaled target using
\(p_iq_j+q_ip_j+2t^2\mathbf1_{i=j=5}\) for every Gram entry.
These entries substitute to twice the ordinary Gram entries,
so the nine-entry product scale is \(2^9=512\). The checker
independently expands the ordinary real target and verifies
this scale by coefficient comparison.

The nineteen integer Gram triangles with a positive common
denominator encode real symmetric positive-definite matrices.
Each associated feature has the form \(p^a q^b t^h z_j\), and
any two terms in one Gram block share parity of \(h\) and
angular frequency \(\sum_i(a_i-b_i)\). The first four planar
degrees are \((2,2,2,1)\), and the fifth planar degree is
\(2-h\). A Gram block is a sum of squared complex moduli, each
of which is a sum of two real squares. Even blocks combine
features at height powers zero and two. Their off-diagonal
couplings contribute to the height-two coefficient,
which is itself not SOS for this shape.
[Standard crossed coefficient obstruction](https://github.com/lean4human/L4H-20261226-183311-921F-DegreeFourCommonSumOfSquaresMultiplier/issues/2#issuecomment-8202645162)

The checker expands the paired Gram products and their six
simultaneous relabelings of the first three columns and the
corresponding point coordinates. It compares all 4,434 nonzero
coefficients against six times the scaled target times the
stored positive denominator. A stored monomial key consists
of four \(p_i\) exponents, the two coordinates of \(z\), and
the height exponent \(k\). Multihomogeneity and the equality
of total \(p\)-degree and total \(q\)-degree recover the
remaining exponents, since each total is \(9-k/2\).

For strict positivity of a Gram block of order \(n\), round
its entries at scale \(2^{24}\). The checker verifies that
the entrywise error is at most \(2^{-24}\), which bounds its
operator norm by \(n2^{-24}\). Fraction-free elimination
proves the rounded matrix remains positive definite after
subtracting \(n2^{-24}I\), proving positive definiteness
of the original matrix.

From this directory run the standard-library checker:

    python3 check.py
