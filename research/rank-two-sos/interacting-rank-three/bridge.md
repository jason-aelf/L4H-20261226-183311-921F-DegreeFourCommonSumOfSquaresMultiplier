# A principal SOS on a connected rank-three family

Let the first four columns of a real three-row frame be
\((u_i,0)\) with arbitrary \(u_i\in\mathbb R^2\). Let the fifth
column be \((v,t)\) with arbitrary \(v\in\mathbb R^2\) and
\(t\in\mathbb R\). Write \(B\) for the principal Gram block on
\([4]\), and \(A_0\) for the whole Gram matrix when \(t=0\).
For every one of the five order-five Specht gaps,
\[
\operatorname{per}(B)\Delta_\lambda(A,w)
=\operatorname{per}(B)\Delta_\lambda(A_0,w)
+t^2\operatorname{per}(B)\sum_\mu\Delta_\mu(B,w_\mu). \tag{1}
\]
Here \(\mu\) runs over the Specht summands in the orthogonal
restriction of \(W_\lambda\) to the \(S_4\) permuting the first
four labels, and \(w_\mu\) is the component of \(w\) in that
summand. Both terms on the right are SOS. In particular, (1)
certifies the principal product omitting the fifth column on
this rank-three parameterization.

Indeed \(A=A_0+t^2e_5e_5^{\mathsf T}\). A permutation monomial
changes only when it has the factor \(a_{55}\), which occurs
exactly when the permutation fixes 5. In that case its change
is \(t^2\) times the permutation monomial for the restriction
to \([4]\). The same calculation in the sum of all permutation
monomials gives the change \(t^2\operatorname{per}(B)\) in
\(\operatorname{per}(A)\). Substitution in the gap and the
orthogonal restriction give (1). The first term is the
five-column rank-two principal SOS. The second term uses the
whole-permanent \((3,1)\) and \((2,2)\) four-column certificates.
The trivial four-column gap is zero, and the two other
four-column gaps reduce to \(\operatorname{per}(B)\|w_\mu\|^2\)
by planar alternation.

The parametrization includes connected rank-three Gram graphs.
For example, take \(u_i=(1,i-1)\) for \(1\le i\le4\),
\(v=(1,4)\) and \(t=1\). The first four columns span the plane,
the fifth has nonzero height, and all off-diagonal inner
products are strictly positive.

For a principal term that retains column 5, write \(J\) for
the other three retained indices. Its product with the gap
has SOS constant and fourth-degree coefficients in \(t\).
The remaining coefficient at \(t^2\) is
\[
\operatorname{per}(A_0[J\cup\{5\}])
     \sum_\mu\Delta_\mu(B,w_\mu)
+\operatorname{per}(B[J])\Delta_\lambda(A_0,w).
\]
Proving that this crossed coefficient is SOS would suffice
to certify that principal product. A full SOS in \(t\) can
also couple its constant and degree-two square-root parts.
