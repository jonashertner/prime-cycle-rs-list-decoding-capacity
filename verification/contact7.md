# Contact beyond one half by testing one moving pole

We use p for the prime cycle length. Jets in this note live over the
exponent field of characteristic p. Write Z for the jet variable and
T for an independent indeterminate. A jet of length m stops before
Z^m. Let C_r=(1+TZ)^r. A polynomial of bidegree (a,b) in jets U,V
has contact at least c if

    deg_s P(U+s C_r V,V) <= a-c.                            (1)

This is multiplicity along the section U=C_r V, including its scalar
multiples, measured in the U variables. This is the v5 space W
when a=b. We dispense with the two constant shear invariances of W0.

**Theorem.** For p>=29 and 0<=r<p, use only 11 jet positions.
For each of the following two detection requirements there is
a witness satisfying it with one of these profiles.

| equal bidegree l | contact at least | ratio |
|---:|---:|---:|
|3|2|2/3|
|11|6|6/11|
|15|8|8/15|

* Type 0 detects (E,1), E_i=1/i!.
* Type 1 detects the first varying term of a unit at zero, as
  made precise below.

In particular **every** nonconstant rational function A/B of degree
less than p has a witness with c/l>=8/15 nonzero on the pair of
Euler jets of A and B. Take the type according as A/B has nonzero
or zero Laurent order at x=0. The choice is independent of all
other coefficients. There are no exclusions on r. With length 11
and fixed bidegree 165, taking powers gives contact at least 88
for every such input. Arbitrary products use the full shift identity
(1), not a single coefficient test when l>=p.

## 1. Two finite tests

Here is a sufficient denominator test which does not require the
reciprocal shear equation. For a homogeneous form F(v) of degree a
and weight w (indices now start at **zero**) write

    F(v)=sum_I f_I product_(i in I) v_i,
    P(U,V)=V_0^(a+b) F(U/V).

Rows are indexed by multisets I. Sums below count actual choices of
positions, so repeated values carry multiplicities. For each retained
multiset J put j=|J| and z=sum J. Impose

    sum_(I, choice J) f_I = 0                when z+j < w-b,      (P)
    sum_(I, choice J) f_I product_(i left) binom(r,i) = 0
                                               when j=c-1.       (S)

For (P), work first at the generic divisor V_0=0 with all other
jet coordinates algebraically independent. Lift to ordinary polynomials
in Z. Over the complete power series ring in V_0 the root lambda
of V near 0 has order one, since V_1 is a unit. The coefficients
are obtained successively by solving with V_1. Factor
V=(Z-lambda) H with H(0) a unit. The power series U/H is regular.
Subtract its value at lambda and divide that difference by Z-lambda.
All the resulting coefficients are regular, by the geometric
difference formula for powers, converging coefficientwise. Thus

    (U/V)_i = regular_i + u lambda^(-i-1)

with the same regular scalar u for every i. Expand, retaining
regular factors on J. The polar cost is w-z+a-j. All terms above
a+b vanish by (P), even allowing arbitrary regular parts. Thus P
has no pole at V_0. There was no other possible denominator in
the polynomial jet ring, so P is polynomial, of bidegree (a,b).

For (S), add s C_r to v. The discarded positions contribute the
common factor T^(w-z). The displayed sums kill the coefficient
of s^(a-c+1) identically. Replacing v by v+t C_r shows that
every higher coefficient also vanishes, since a<p. This proves (1).

**Reciprocity.** If P works for -r, then P(V,U) has contact c
for r, of bidegree (b,a). Indeed modulo Z^m, C_(-r) is the inverse
of C_r since m<=p. With V fixed put U=C_r V+H. Then
V=C_(-r) U-C_(-r) H. Expand P in its first argument at C_(-r) U.
Every term has at least c copies of H even after U is replaced.
Homogeneity gives (1). Thus two complementary forms of type
(7,8), at r and -r, yield a balanced (15,15) form with contact
eight. They can have different weights.

## 2. Endpoint certificates

The three files dual14.json, dual16.json and dual26.json contain
[I,f] with the coefficients of f in increasing powers of r.

|weight w|a|b|c|terms|max degree in r|max number h of zero indices|
|---:|---:|---:|---:|---:|---:|---:|
|14|7|8|4|61|9|3|
|16|7|8|4|108|11|3|
|26|11|11|6|986|47|5|

Test (P) has 16, 36, 413 nonempty rows respectively. Test (S)
has 80, 122, 1242. All vanish identically. In the search one can
factor the shift matrix into constant incidence and diagonal column
and row scalings by products of binomial coefficients, when those
coefficients are nonzero. Compute that constant kernel once, then
impose (P) on the rescaled kernel. Modular solving and interpolation
are only discovery steps. The certificates require no generic-r
assumption, rank prediction or search transcript.

For type 0 use D_w(r)=sum f_I w! / product i!. For type 1 take the
same sum only over I with exactly h zero indices, calling it G_w.
For R=A/B with leading term u x^k and k nonzero, at x=0 the Euler
jet R_i=theta^i R/i! begins with u x^k k^i/i!. Hence type 0 tests
the coefficient of x^(ak) in F, multiplied by w! and divided by
u^a k^w. For R=v+u x^k+... where uv is nonzero and k>0, the first
possible exponent is (a-h)k, tested by type 1 after dividing out
v^h u^(a-h) k^w and multiplying by w!. In each case k is nonzero
mod p by the degree bound, in the second case applied to A-vB.
Multiplication by B^(a+b) cannot destroy nonvanishing. The inverse
ratio has the same type.

After removing positive integer contents, and in type 1 also
r^3(r-1), the first two tests are

    D14* = 11r-20
    D16* = 4r^3-135r^2+329r-3360
    G14* = -16r^4+64r^3-371r^2+89r+540
    G16* = 128r^6-2812r^5-17659r^4-64804r^3-97207r^2-340282r-731640.

The contents have only prime factors <=13. The two Bezout identities
in contact7.py, CERT, give positive constants

    4237980 = 2^2 3 5 23 37 83
    508149485848995908400 = 2^4 3^4 5^2 7^2 29 994229 11101099.

For p>=29 the complete common-root table for the starred pairs is
below. The last column is the actual D26 or G26 modulo p.

|type|p|r|test|
|---:|---:|---:|---:|
|0|37|22|35|
|0|83|32|45|
|1|29|28|0|
|1|994229|495104|711798|
|1|11101099|866045|2279381|

First handle r=0,1,-1 by the Hankel construction below with l=3.
In all other cases take the weight-26 form if its test is nonzero.
D26 and G26 are odd polynomials, so if the test fails it fails at
both signs. Then neither sign can be in the table. Thus at each
sign at least one of the two smaller forms detects, proving the
claimed product result. The degree-11 test has degree at most 33
or 45 respectively, with content supported at primes <=23.
Consequently at most 33 or 45 residues per prime respectively
can fail the degree-11 test. Only the stated p>=29 range is used.

## 3. Near-zero residues and a restricted limit of one

For 2j<=p let H_j be the determinant of the first 2j jet
coefficients of the 2j columns

    V,ZV,...,Z^(j-1)V, U,ZU,...,Z^(j-1)U.

It has bidegree (j,j), with both constant shears allowed. Dividing
all columns by the unit V has triangular determinant V_0^(-2j).
Eliminate the first j columns and reverse the last j columns.
Up to sign this gives

    H_j = V_0^(2j) det[(U/V)_(a+b+1)]_(0<=a,b<j).

Put t=min(r,p-r), allowing r=0. The additive shift in this matrix
has rank at most t. For r=t the coefficients beyond t are zero.
For r=p-t use C_r=(1+TZ)^(-t) through degree 2j-1, so the columns
after the first t satisfy the order-t recurrence from the denominator.
Thus H_j has contact at least j-t when j>t. Both endpoint tests
work because all indices in this determinant are positive.
After factoring out the nonzero leading powers of u, x and k,
the determinant is that of 1/(a+b+1)!. Multiply row a by (a+j)!.
The columns are now monic polynomials of degrees j-1-b in a,
so the determinant is a unit by Vandermonde. This handles r=0,1,p-1
with j=3, using just six of the eleven positions.

In particular for t>0, j=ceil(sqrt(t p)) and 2j<=p this gives

    contact/j >= 1-sqrt(t/p).

This tends to one along t/p tending to zero. The length 2j is then
sublinear. This restricted conclusion uses the same determinant
principle as small-residue Padé approximation. It does not extend
the estimate to residues in the middle of the interval.

## 4. What the contacts give for Padé approximation

Use the normalized v5 input R=A/B=L^r+O((x-1)^M), L the truncated
logarithm at 1, B(1) nonzero, deg A,deg B<=d, 1<=r<=d,
M=2d+g<=p, g>0. Here theta=x d/dx. Use U_i=theta^i A/i!,
V_i=theta^i B/i!. Since theta L=1+O((x-1)^(p-1)), one has

    U_i=L^r [Z^i](C_r(1/L)V)+O((x-1)^(M-i)).

Use each form with the indicated jet length m. If m<=M, a
nonzero detecting form of contact c and bidegree (l,l) gives
c(M-m+1)<=2ld. For H_j this implies
g<=tp/j+2j-1, using M<=p. This last bound still holds for m>M.

More precisely, the dual forms and their transposes are isobaric
of weight w, because division of series respects index weight.
Expand around the displayed main term. At least c of the l U
factors are errors. The others have order at least r-i. Charging
all indices, including those from V, costs at most w. Thus

    cM+(l-c)r-w <= 2ld.

Here M>=r and the polynomial counted at 1 is nonzero by section 2.
This gives 6g<=10d-5r+26, or 8g<=14d-7r+32 in the fallback.
When m>M use g<M<11 directly. These estimates permit linear g.
The contact theorem by itself gives no arbitrary-coloring rate.

## 5. Reproducibility and scope of the kernel check

In each row of (P),(S), multiplying by w! clears all denominators,
since the product of the discarded factorials divides w!. The
coefficient 1-norm of binom(r,i) is 1, by replacing every minus
with plus. Each cleared coefficient is bounded in absolute value by

    w! 2^a sum_(I,k) |[r^k] f_I|.

This is strictly smaller than B=2^136 at weights 14 and 16, and
B=2^256 at 26. The endpoint sums use the same bound, and their
difference with the recorded answer still fits by the 2^a slack.
More explicitly both sides separately have bound w! times the
coefficient sum, before taking the difference. Polynomial degree
is at most h0+w for h0 the maximum input degree in r. Evaluation
at B modulo B^(h0+w+2) detects equality exactly. After multiplying
by w! the least nonzero coefficient would have to be a multiple
of B, which is impossible. Equivalently, reduce modulo B and
divide repeatedly. This uses no invertibility of w! modulo B.

contact7.py checks identities over the integers by evaluation at
2^300. leanrows.py emits separate finite expressions for kernel
checking with the smaller bases, including two endpoint rows per
weight. Input f_I(B) is supplied as a residue. Rows.lean builds
natural-number expressions computing binomials, products and
nonnegative row residues. In each batch the sum is zero by
definitional equality. The kernel checks those closed equalities.
Indexing, interpretation of the JSON, the packing argument, and
the implications for all primes are outside Lean. hankel7.py checks
the small-prime determinant and contact calculations separately.

## 6. The two integer identities and five exceptional rows in Lean

endpoint7.py expands both integer Bezout identities coefficient by
coefficient. It also checks the factorizations and the four scalings
from the starred polynomials above to their actual endpoint sums.
Each coefficient is written as an equality of natural numbers, moving
negative summands to the other side. The two lists are definitionally
equal in Endpoint7.lean.

For each listed prime and mode, the generator computes polynomials
u,v by extended Euclidean division over the prime field. The first
entries in each root theorem certify coefficientwise that

    u(r) D14*(r) + v(r) D16*(r) = r-r0 mod p

for type 0, with G in place of D for type 1. Here r0 is the tabulated
root. Every common root therefore equals r0. The last three entries
per theorem check the two zeros and the actual degree-eleven test
at r0 by evaluation modulo p. These are again equalities of lists
proved by reflexivity. The replay regenerates the Lean source before
comparing it to the supplied file. The interpretation of expanded
arithmetic as polynomial identities and the passage to all primes
are written arguments.
