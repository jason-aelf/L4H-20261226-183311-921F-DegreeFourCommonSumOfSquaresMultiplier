# The standard gap with two independent heights

Let \(F=(s_1e_1,s_2e_2,(a,b,0),x,y)\), where the real
scalars \(s_1,s_2,a,b\) and both \(x,y\in\mathbb R^3\) are
free. Set \(A=F^{\mathsf T}F\). For every four-element subset
\(I\) of \([5]\), the product
\[
 \operatorname{per}(A[I])\,\Delta_{(4,1)}(A,z)
\]
is a real polynomial sum of squares. Consequently the sum of
the five principal permanents is a polynomial SOS multiplier
for the standard gap on this family.

The verifier takes the two axis scales to be one. Each
permutation monomial of the gap restores a factor \(s_i^2\)
for either axis scale \(s_i\), and the principal permanent
restores an additional \(s_i^2\) when it retains that axis.
The combined factor is a monomial square. Swapping axes
together with coordinate rows, or swapping the two fully
free columns, gives the other two omissions. A fixed
orthogonal change of rows preserves the identities.

In the standard representation use point coordinates modulo
constants, with the fifth coordinate set to zero. Twice the
gap is the sum over permutations of the Gram permutation
monomial times the squared distance from the point coordinates
to their permuted copy. The verifier expands this target and
compares every coefficient against the saved Gram identity.

The positive-definite Gram blocks have orders
\(53,41,34,29,34,29,43,28\) for omission of one axis,
\(32,46,46,32\) for omission of the planar third column,
and \(27,32,32,20\) for omission of one fully free column.
For each block, the verifier rounds to an integer matrix at
scale \(2^{24}\) and bounds the operator norm of the error
by the block order times \(2^{-24}\). Exact fraction-free
elimination proves strict positivity after subtracting this
bound times the identity, hence also for the original block.

From this directory, run the Python 3 standard-library checker:

    python3 -I check.py
