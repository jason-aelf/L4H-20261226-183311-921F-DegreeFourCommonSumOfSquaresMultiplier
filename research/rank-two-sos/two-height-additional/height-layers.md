# Tensor layers for two independent heights

Let \(a=4\), \(b=5\), and let the five planar columns be \(u_i\).
Give columns \(a,b\) heights \(t,u\), respectively. For
\(S\subseteq\{a,b\}\), let \(s_S\) be the tensor whose entries
at positions in \(S\) equal \(e_3\), with the other positions
equal to the corresponding planar columns. Then the frame
tensor equals
\[
 s_{\varnothing}+t s_{\{a\}}+u s_{\{b\}}+tu s_{\{a,b\}}.
\]
Let \(E_\lambda\) be orthogonal averaging for the diagonal
action on the tensor space and \(W_\lambda\). This projection
preserves the number of positions in the height direction.
Therefore the weighted operator quadratic form has the exact
decomposition
\[
\begin{split}
\langle w,M_\lambda(A(t,u))w\rangle=5!\big(&
 \|E_\lambda(s_{\varnothing}\otimes w)\|^2\\
 &+\|E_\lambda((t s_{\{a\}}+u s_{\{b\}})\otimes w)\|^2\\
 &+t^2u^2\|E_\lambda(s_{\{a,b\}}\otimes w)\|^2\big).
\end{split}
\]

The first layer is the planar operator, which vanishes in
shapes \((3,1,1),(2,2,1),(2,1,1,1)\) by alternating over
three or more planar factors. The two diagonal coefficients
of the second layer, at \(t^2\) and \(u^2\), come from the
subgroups fixing \(a\) and fixing \(b\), respectively. The cross
coefficient at \(tu\) contains permutations carrying \(a\)
to \(b\) or \(b\) to \(a\). For instance, for a permutation
carrying \(a\) to \(b\) the weight is
\(\prod_{i\ne a}\langle u_i,u_{\sigma(i)}\rangle\).
Thus the separate diagonal coefficients involve the same
branching shapes as the one-height case but in two different
\(S_4\) restrictions. Their mixed coefficient also depends on
the transition between those restrictions.

The last layer keeps exactly the permutations stabilizing the
set \(\{a,b\}\). This subgroup is \(S_3\times S_2\), with
action on the two height tensors \(e_3\otimes e_3\) trivial
under \(S_2\). Hence we retain only the trivial \(S_2\)
branch. By the horizontal two-strip case of Pieri's rule,
the \(S_3\) shapes in that branch are:

| \(S_5\) shape | \(S_3\) shapes paired with the trivial \(S_2\) representation |
|---|---|
| \((4,1)\) | \((3)\), \((2,1)\) |
| \((3,2)\) | \((3)\), \((2,1)\) |
| \((3,1,1)\) | \((2,1)\), \((1,1,1)\) |
| \((2,2,1)\) | \((2,1)\) |
| \((2,1,1,1)\) | \((1,1,1)\) |

The first three columns are planar, so their sign operator
vanishes by alternation of three planar vectors. For the two
higher shapes of first row two or three and exactly three
rows, the only surviving highest-height contribution is the
standard \(S_3\) one. The four-row shape vanishes on the
whole three-row frame by alternating over four positions.

This decomposition identifies the mixed \(tu\) term as the
additional representation calculation needed for an analytic
comparison across shapes. The separate scalar \(S_4\)
branch comparisons alone do not compare that mixed term.
