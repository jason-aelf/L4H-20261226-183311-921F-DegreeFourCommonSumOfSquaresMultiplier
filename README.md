# Common sum-of-squares multiplier feasibility at order five with degree at most 4

## Original statement

Does there exist a common real polynomial multiplier of total degree at most 4, strictly positive on every real positive semidefinite order-five matrix with positive diagonal, such that each of the five source gap polynomials becomes a sum of squares after Gram substitution?

## Source or original work

Yair Lavi asks this question in the open questions section of the second Hexagon edition.

## Definitions and assumptions

The five gaps correspond to $(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1)$. Each is the quadratic form of the permanent times identity minus the weighted permutation operator in that Specht module, with its invariant inner product. The matrix substitution is $A=F^{\mathsf T}F$ for a real five-by-five variable matrix $F$. Every identity is polynomial in the entries of $F$ and the Specht coordinates. The degree is measured in the matrix entries before substitution. The same multiplier works for all five.

[Portal preparation and Lean input](lean/preparation/portal-publication/README.md)

## Original paper

Section 5. Open questions

https://hexagonmath.org/pdf/2612.07578v2

Paper 6b2fc965261a73f3bc59fe9a / 5 / section-5

SHA-256: 93ae6bd5d08a257713a83c82481273c9b868a80d36d2e3581ef2c6e8e7ce8ce8

Section 5, p. 14, final question (least common multiplier degree), degree at most 4 feasibility

For the order-five sum-of-squares proof, Corollary 4 leaves three possibilities for the least degree of a common multiplier. Is $d_{\min}$ equal to three, four or five?
