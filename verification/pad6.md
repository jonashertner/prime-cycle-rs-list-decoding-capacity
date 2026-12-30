# A pivot obstruction and the failure of exact rank accounting

**Unconditional scope.** Consider convolution determinants on truncated
jets. For short jets, the corank bound alone cannot yield the desired
contact estimate. Even with both shear symmetries, the actual order of
vanishing can exceed corank by an arbitrarily large factor. Thus this
obstruction leaves higher multiplicity and linear combinations open.

## Rank obstruction

Let L be the ring of polynomials modulo z^m over a field of
characteristic p. Take m <= min(r,p-r), and set

    E = sum_{i<m} z^i / i!,   C = (1+t z)^r,

with t transcendental. Fix subspaces U,V over the coefficient field
of respective dimensions a,b with a+b=m. Assume E U and V span L.
Put e = dim(C U intersect V), taken over the rational function field.
Then

    2e <= max(a,b),     3e <= m.                                (1)

In particular 4e <= m for equal blocks.

To prove this, use bases in echelon form with leading coefficient one,
pivoting from low to high powers of z. Let I and Z be the two sets of
pivot indices and J the complement of Z in [0,m). At every j the total
number of indices below j in I and Z, counted with multiplicities, is
at least j. Indeed the projection of E U + V modulo z^j is onto and
multiplication by the unit E preserves orders.

In the matrix [C U | V] substitute z/t for z, and multiply each
column of pivot i in its original basis by t^i. Every entry is
polynomial in 1/t. Setting 1/t to zero keeps the pivot monomials
and replaces C with (1+z)^r. Specialization can only decrease rank.
Eliminating the monomials indexed by Z now gives

    a-e >= rank [binom(r,j-i)]_(j in J,i in I),

where a negative lower index gives zero. The columns i<a are
independent. Otherwise, with nonzero coefficients c_i of a dependence
and largest active index l<a, the polynomial

    sum_i c_i (X falling i) product_{v=i+1}^l (r-X+v)

would vanish at all a indices j in J. This follows by multiplying
each row relation by product_{v=1}^l (r-j+v) / binom(r,j).
The bounds on r make all the indicated factors units. The polynomial
has degree at most l and is nonzero at the smallest active index,
a contradiction.

Thus x = #I below a satisfies x+e <= a. Interchange the two spaces
and invert C. Its inverse is (1+t z)^(p-r) modulo z^m, so the same
argument yields y+e <= b for y = #Z below b. Since x+y >= min(a,b),
addition gives the first bound in (1). The second follows from
e <= min(a,b).

## Application to the v5 contact test

For independent jets A,B take D(A,B) = det[A U | B V], using fixed
bases. Exponential detection is exactly D(E,1) nonzero. For generic
B, dividing all columns by B costs only a determinant factor B(0)^m.
Thus expansion of D(A+s C B,B) gives degree at most a-e in s by
rank. Equivalently at least e error columns must be used at a jet
A close to a scalar multiple of C B. In the notation of v5 pad5.md,
if the jet errors have order at least M-m+1 at 1 and M>=m, this
guarantees order at least e(M-m+1). The determinant evaluated on
jets of polynomials of degrees at most d has degree at most md.

For M <= 3d, (1) gives e(M-m+1) <= md, so this guaranteed lower
bound never forces identical vanishing in that range. Products give
the same obstruction by addition. This argument only limits the
raw rank guarantee. It does not bound the actual order from above.

## Exact multiplicity can grow while corank stays one

Use a block length s in {6,8} with indices starting at zero.
Repeat each of the following patterns n times by translating both
index sets by 0,s,...,(n-1)s. Take m=sn, U spanned by the monomials
in the repeated I and V by the monomials outside the repeated J.

|s|I in one block|J in one block|condition G(r)=0 in the field|
|---|---|---|---|
|6|0,1,3|1,4,5|7r+9=0|
|8|0,1,3,5|2,4,6,7|17r^2-97=0|

Use m <= min(r,p-r), n>=2. Exclude primes dividing any displayed
nonzero rational numerator or denominator in the following data,
including the coefficients of G. For a series v the projected
multiplication matrix is block lower triangular with identical
diagonal blocks [v_(j-i)] for j in J and i in I, using zeros at
negative indices. Thus D(v,1) is up to sign the n-th power of the
one-block determinant. At C one can take t=1 by invertible diagonal
row and column scalings. Write B0 for this binomial diagonal block
and B1 for the immediately lower block [binom(r,s+j-i)].

The one-block determinants at t=1, before imposing G, are respectively

    r^2(r-1)(r-2)(r+1)(7r+9)/240,
    r^4(r^2-1)(r^2-4)(17r^2-97)/20160.

The exponential values are 7/240 and 17/20160. Define v_i as
(-1)^i times the minor of B0 deleting its last row and column i,
and w_j as (-1)^j times the minor deleting row j and its first
column. Here i,j designate positions starting at zero. Direct
expansion and polynomial reduction modulo G give

|s|v_0|w transpose B1 v|
|---|---|---|
|6|-9/7|155463624/96889010407|
|8|97r/17|-5953107272711420 r/210161316140106903|

The nonzero cofactor gives corank one for B0 and v,w span its
right and left kernels. In the stacked homogeneous system the first
block of an unknown must be a multiple of v. Left multiplication of the
second block equation by w transpose forces that multiple to vanish.
Repeating leaves just the final block free in the one-dimensional
kernel. Thus e=1. Yet the determinant vanishes to order exactly n
at C in the jet variables. Varying the coefficient of z^(s-1)
varies just the bottom left entry in the diagonal block, whose
cofactor is nonzero. This proves the order statement also over
the field with t transcendental.

For s=8 we have U=V, hence D is invariant under both column shears.
It gives a reciprocal witness of bidegree (4n,4n) with shift degree
exactly 3n, far too high to solve the endpoint problem. Arbitrarily
large n occur. Infinitely many primes divide values of 17X^2-97.
Otherwise, writing P for their product and taking X=97P gives the
factor 17*97*P^2-1 greater than one and coprime to P. Along those
primes the least absolute residue of a root goes to infinity, since
no fixed integer is a root in characteristic zero.

The Python script expands these identities over the rationals, checks
both stacked ranks in finite fields, and tests (1) on pivot examples
through p=307. The Lean file verifies the arithmetic implication from
the pivot counts and the modular conditions for two examples. The
linear algebra and general multiplicity proof are above.

## Exact test for equality of order and corank

This test decides when rank accounts for the whole initial vanishing
order. Work over the rational function field in t. Take the kernel
of multiplication by C from U to L/V, and the covectors on L
annihilating V+C U. In the first space take echelon pivots from
low to high, and in the second take pivots from high to low on
the coefficient functionals. Sort both lists increasingly as
i_1 < ... < i_e and j_1 < ... < j_e, respectively. Then

    ord_{v=C} D(v,1) = e   if and only if   i_a <= j_a for every a.

Indeed, reduce the matrix at C to identity and zero blocks by constant
basis changes. The degree-e term at C+w is a nonzero constant times
the determinant of the induced map on the kernel into the cokernel.
Its entries are the covectors evaluated on w times the kernel vectors.
Entry (b,a) is zero if j_b<i_a, and otherwise its largest variable
index is j_b-i_a with nonzero coefficient. If j_a<i_a, the first a
rows can use only the first a-1 columns. Conversely, assume all
diagonal entries are permitted. Give w_k weight 2mk-k^2, strictly
increasing on the index interval. Each permutation with nonzero
product attains its top weight by taking the largest index in each
factor. The sum of selected indices is independent of the permutation,
and the sum of their squares is uniquely minimal on the diagonal by
strict rearrangement of the two increasing pivot sequences. Thus
one top term survives with no cancellation, in any characteristic.

The test uses actual kernel and dual pivots. In the stacked examples
above the kernel is in the last block and the obstruction covector
in the first, so the test fails in agreement with order n>1.
