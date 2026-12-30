# Half contact with direct endpoint detection

**Unconditional, in the larger space W of v5.** Drop the two shear
invariances of W0 and prove detection on the actual rational jets
directly. This gives contact exactly one half of the bidegree
parameter, with just three jet coordinates. This result does not
give half contact in W0. There is an exact small-weight obstruction
in the larger space as well. The Padé inequality below is still
insufficient to force a sublinear gap.

## The witness

Work over the exponent field of odd characteristic p. Let
C=(1+TZ)^r modulo Z^m, with 1<=r<p and 3<=m<=p. Let a,b be
indeterminate jets and set R=a/b. Subscripts are ordinary series
coefficients, including R0. Take

    P(a,b) = b0^4 (2 r R0 R2 + (1-r) R1^2).

This is a polynomial of bidegree (2,2) by series division. More
explicitly set U=a1 b0-a0 b1 and V=a2 b0^2-a1 b0 b1+a0(b1^2-b0 b2).
Then P=2 r a0 V+(1-r) U^2. On replacing a by a+s C b the coefficient
of s^2 vanishes because 2 r binom(r,2)+(1-r) r^2=0. The coefficient
of s contains 2 r b0^4 R2, so the shift degree is exactly one.
At a=exp(Z), b=1 the value is 1. The j-th power gives exact contact
j at bidegree (2j,2j), for any j>=1. Here contact is the bidegree
parameter minus the degree in s. At T=0 the shift is not trivial,
so one must check detection without the usual constant subtraction.

## Why the loss of translation invariance is harmless here

Use the normalized Padé input of v5, with theta=x d/dx,

    R(x)=A(x)/B(x)=L(x)^r+O((x-1)^M),   L(x)=log(x) mod (x-1)^p,
    1<=r<=d,    deg A,deg B<=d,    M=2d+g<=p,    g>0,    B(1)!=0.

Cancel common factors and let D=max(deg A,deg B). Evaluating the
witness on the jets of A(x exp Z), B(x exp Z) gives

    P = B^4 (r R theta^2 R + (1-r)(theta R)^2).

This is nonzero. At x=0, if R begins with u x^k, k nonzero, the
parenthesis begins with k^2 u^2 x^(2k). If R begins with a nonzero
constant v, followed by u x^k, it begins with r v k^2 u x^k.
Here 0<|k|<=D<p by applying the degree bound to A,B or A-v B.
The approximation makes R nonconstant. These arguments also work at
infinity with theta replaced by its negative in the local variable.

At x=1 the parenthesis has order at least M+r-2. Indeed
theta L=1+O((x-1)^(p-1)), theta^2 L=O((x-1)^(p-2)), and the
terms containing (theta L)^2 cancel. Each approximation error costs
at most two derivatives. On the projective line count P as a section
of degree 4D, using x^(-4D)P at infinity. Each endpoint 0 and infinity
accounts for at least one zero. Thus M+r<=4D, including the case
where R has a nonzero finite value at both endpoints.

A more selective consequence uses t distinct zeros and poles of R
outside 0,1,infinity, counted together over the algebraic closure.
Write L0 for the number of endpoints where R has order zero. Then

    M + L0 <= r + 2t + 2.

Indeed a zero or pole of absolute order j outside those three sites
costs at least 2j-2 in P, since theta loses at most one per derivative.
At an endpoint of nonzero order it costs 2j. There are 2D orders of
zeros and poles in total with multiplicity, including r at 1.
So M+r-2+L0+2(2D-r-t)<=4D. In particular with M=2d+g the saving
depends on t. The crude M+r<=4d alone only gives g<=2d-r.

## A weight obstruction without either shear

For jets of any length 1<=m<=p, take a nonzero bihomogeneous form
of bidegree (l,l) with shift degree at most s, where 1<=s<l<p.
Give each input coefficient weight equal to its subscript. Write

    l=a s+b,   0<=b<s,    kmax=ceil(l/s),
    w0=2 sum_{j>=1} max(0,l-js)=(s-b)a(a-1)+b a(a+1).

The following are statements about the full space W, including
forms that may fail the exponential test.

* If r>=w0, no nonzero homogeneous component occurs below w0.
  When l=2s and r>=l, the component at weight l is spanned by
  P^s for m>=3.
* If l>2s, r>=w0+1 and r+l+2<p, the least possible weight is
  **at least w0+2**. Thus a first improvement past half contact
  needs weight at least l+5 for odd l and l+8 for even l.

These are sufficient ranges on r. We do not extrapolate the
obstruction to exceptional residues. For the last estimates take
s=floor((l-1)/2) and retain j=1,2 in the sum. Smaller s increases w0.

### Normalization and diagonal restriction

Grading the shift by giving T weight one separates all components.
Suppose the least weight among nonzero forms meeting the shift
bound is w. Common convolution by 1+sum_{i>0} c_i Z^i preserves the
bound. Every nonconstant coefficient in the c_i is another such form
of lower weight and must vanish. Substituting b0/b as the common
multiplier gives the identity

    P0(a,b)=b0^(2l) F(a/b)

for a homogeneous form F in v0,v1,... of degree l and weight w.
Here P0 denotes an arbitrary least-weight solution. This argument
also holds if a least weight exists only after extending the field.

For w<=r polarize F and feed its l slots vectors
(binomial(r,i) t_j^i)_i. The resulting symmetric polynomial G in
the t_j determines F, since only indices <=w occur, and l! and
the binomial coefficients used are units. It vanishes when s+1
arguments coincide, by the shift bound. In this paragraph and below
we may use formal indeterminates over the algebraic closure.

The minimum possible total degree is at least w0. Restrict s slots
to a common x. If the result is zero identically, lower s by one,
strictly increasing the minimum by at least two when l>s. For s=1
the restriction is injective. Otherwise, after restriction each
remaining variable contributes a factor (t_i-x)^2. The first
derivatives at s+1 coincident slots are equal and sum to zero, so
each vanishes. After removing these factors the same condition on
s+1 slots holds among the remaining l-s slots. Induction on l+s,
using w0(l,s)=2(l-s)+w0(l-s,s) for l>s and zero for l<=s, proves
the bound.

Through degree w0+1 the full cluster restriction to a groups of
s slots and a last group of b slots is injective. At each
nonterminal stage, vanishing on the first s slots would increase
the minimum by two. Apply this also coefficientwise after removing
the factors. At the terminal stage at most s variables remain and
the remaining degree in them is at most one. A symmetric polynomial
of this degree is determined by its diagonal. On cluster values
x1,...,xa and y (omit y for b=0) the compulsory product is

    product_{i<j}(xi-xj)^(2s) product_i(xi-y)^(2b).

Indeed every slot in a later group paid a square in each earlier
step. The quotient is symmetric in the xi, of degree zero or one.

### The second grade and the missing pole

At weight w0 symmetrize a product of squared Vandermondes on s
disjoint blocks, b of size a+1 and the others of size a.
Use the average over all permutations. At weight w0+1 multiply
before averaging by the mean of the variables in a single chosen
block of size k, once for each available k. These span by the
injectivity just proved. Indeed the only surviving assignments
put one of each xi in each block and y in each longer block.
The multiple of the compulsory product is nonzero since the
number of assignments is a product of factorials of sizes <=l.
The block means restrict to the mean of the xi and, when present,
the mean of the xi together with y. Thus they give exactly the
allowed linear remainders.

A second operation preserving the shift bound sends the pair to

    ((1+u Z)^r a(Z/(1+u Z)), b(Z/(1+u Z))).

It replaces T by T+u in the target. Its nonconstant u-coefficients
again have lower weight. Hence for a least solution G is invariant
under simultaneous translation of all arguments. This follows
by applying the substitution on the normalized ratio and polarizing.
It excludes the single mean when b=0 and leaves only the difference
of the two means when b>0.

Finally take jet inputs 1 and v-Z. The resulting P0 equals
v^(l-w) F(1,...,1). For w>l this forces F(1,...,1)=0.
On G this evaluation is the product functional J in the separate
slots, with J(t^i)=1/binom(r,i). For a block of size k the
Vandermonde square has value k! det[J(t^(i+j))]_{0<=i,j<k},
which is nonzero. To see this, divide row i by J(t^i), multiply by
(r-i) falling (k-1) and view the entries as polynomials in i.
Column j becomes

    (i+1)...(i+j) (r-i-j) falling (k-1-j).

They are independent by triangular evaluation at -1,...,-k,
then remain independent at 0,...,k-1. All row factors and triangular
diagonal entries are units under the stated bounds.

For the second grade, the extra block mean multiplies this nonzero
value by exactly k/(r-2k+2). Indeed the moment recurrence gives

    J(t(1+t) f' + (1-r t) f)=0

for each polynomial f of degree at most 2k-2. Apply it in each
slot to the squared Vandermonde and sum. Pairing i,j in the
derivatives contributes 2(1+t_i+t_j) times the Vandermonde square.
The full multiplier is k^2+(2k-2-r) sum_i t_i. This proves the
mean formula. The difference of adjacent mean factors has numerator
r+2, a unit. The pole test therefore excludes both grades for
l>2s. All needed indices are at most w0+1, and the argument bounds
the larger space even if m is too short for some block polynomials.
For l=2s the first grade instead occurs at w0=l and the displayed
power P^s attains it. Injectivity gives uniqueness.

## Verification boundary

jet7.py checks the two-jet-order witness, endpoint behavior, block
moments, and cluster formulas in exact arithmetic. Jet7.lean proves
four arithmetic identities used for contact, endpoint leading term,
block-mean separation and distinct-root counting, with zero axioms.
The geometric, differential and symmetric-polynomial arguments are
written proofs.
