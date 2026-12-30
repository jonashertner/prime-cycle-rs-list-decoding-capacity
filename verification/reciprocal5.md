# A smaller endpoint test and the first impossible weight

Use the notation of pad5.md. Take 2<=h<=l, 2l<p, m<=p. Here v_i
is a jet coefficient, indexed from zero. The weight of a monomial
is the sum of the indices of its factors, with multiplicities.
There are two different statements.

* A test in just the variables v_1,...,v_(m-1) suffices for the
  rank increase in (5). There always exists a nonzero solution of
  this smaller linear system at the growing parameters of pad5.md.
  I do not prove that such a solution detects the exponential.
* In the range 2 ceil(l/(h-1))<=m<=r+1 and r+ceil(l/(h-1))<=p, the very first weight
  usable without clearing denominators has a unique candidate up to
  scaling. It detects the exponential but **cannot** extend to a
  polynomial in W0 at that weight. This rules out the lowest-weight
  strategy. It does not rule out higher weights.

## 1. Eliminate both polynomial jets

Seek a homogeneous F(v_1,...,v_(m-1)) of ordinary degree l. Impose
the two linear equations

    [s^h] F(v_i+s binom(r,i) T^i : i>=1) = 0   identically in v,T,   (A)
    sum_{i>=1} (sum_{j=1}^{i-1} v_j v_(i-j)) partial_i F = 0.        (B)

For series a,b modulo z^m set R=a/b. Then

    P(a,b) = b_0^(2l) F(R)                                         (C)

is a polynomial of bidegree (l,l) in W0 for weight w<p.
For w>=p impose (B') below in place of (B). Conversely a polynomial of
this form in W0 satisfies (A),(B). Exponential detection is simply
F(1,1/2!,...,1/(m-1)!) nonzero.

Here is the denominator argument. Translation a -> a+s b has no
effect. On the other shear b -> b+s a the infinitesimal change
of R is -R^2. The terms 2R_0 R_i cancel the derivative of the
prefactor by homogeneity, leaving exactly (B) up to sign. Since (C)
initially is rational, care is needed in positive characteristic.
The rational expression under this second shear has derivative zero
in s, hence is in the field of rational functions of s^p (use the
basis 1,s,...,s^(p-1)). For a homogeneous weight w, its possible
denominator is (b_0+s a_0)^max(0,w-l) and numerator degree is at
most max(l,w), since the i-th coefficient of a/(b+s a) has
denominator (b_0+s a_0)^(i+1) and numerator degree at most i.
Thus **use only weights w<p** for this direct proof. Then the
rational expression must be constant. Invariance under both shears
gives invariance under (a,b) -> (-b,a) by composing three shears.
Possible denominators now divide both powers of a_0 and powers of
b_0, so there is no denominator. Scaling the two jets separately
gives bidegree (l,l). Condition (A) is exactly pad5.md (2).

For arbitrary weights use, in place of (B), the linear identity

    F(-1/R) R_0^(2l) = F(R)                                        (B')

in the field of rational functions of the v_i, with R_i=v_i.
This gives the same polynomial conclusion directly. In particular
the sufficient test is (A),(B') at all weights, or (A),(B) when
w<p. One can instead clear denominators in (C) and test polynomiality
itself. Once P is polynomial, translation invariance and equal
bidegree imply the other shear invariance. Indeed under b -> b+s a,
translation in the first variable by -(b+s a)/s replaces a by
-b/s, for s nonzero. By homogeneity the expression is
P(-b,a+b/s), bounded at infinity. A polynomial in s bounded there
is constant. This proves necessity too.

To see that a nonzero solution to (A),(B') exists whenever W0
is nonzero, choose a nonzero P in W0 of least possible weight.
Both defining constraints are graded. Substitute a=R b. The
polynomial P(R b,b) has a nonzero coefficient of b_0^(2l) and no
other terms. For detail, simultaneously convolve the two jets with
a series c=1+sum_{i>=1} c_i z^i. Each coefficient of a nonconstant
monomial in c_i gives another member of W0 at strictly smaller
weight and hence is zero. Thus P is invariant under these changes.
Taking c=b_0/b gives (C) with F(R)=P(R,1). Translation removes R_0.
The same argument shows that no nonzero weight in W0 can precede
the least weight in the smaller test. It does not prove that a
higher-weight exponential witness in W0 descends by this operation.

## 2. Sharp cost of the relaxed test

Suppose m-1<=r<p. Put s=h-1, l=a s+b with 0<=b<s. Then (A) by
itself needs weight at least

    w0=(s-b)a^2+b(a+1)^2.

The space at equality has dimension at most one. For m>=2 ceil(l/s)
it has dimension exactly one.

Polarize F as a symmetric l-linear form, possible because l<p.
Evaluate it on l vectors (binom(r,i) t_j^i) indexed by j. The result
is a symmetric polynomial in the t_j, divisible by their product.
This representation is injective since every binomial used is
nonzero. After removing the product, (A) says precisely that the
polynomial vanishes whenever h arguments coincide. This follows by
polarizing the remaining l-h slots and using that the individual
vectors span the coordinate space.

For clarity, the minimum total degree for such a nonzero polynomial
in l variables is bounded below by

    C(l,s)=2 sum_{j>=1} max(0,l-js)=w0-l.

Prove this and uniqueness at equality by induction. For l<=s the
minimum is zero. If s=1 and l>1, symmetry forces each pair difference
to occur twice, giving the Vandermonde square. Otherwise restrict the
first s arguments to a common t. If this is zero identically use
s-1, which strictly increases C for l>s. In the nonzero restriction,
each remaining variable contributes (t_i-t)^2. Indeed the first
derivatives in the s+1 equal positions are equal by symmetry and
their sum is zero by differentiating the diagonal identity, with
s+1 invertible. After division the remaining polynomial in l-s
variables still vanishes at any s+1 equal arguments. Apply induction
coefficientwise in t and use C(l,s)=2(l-s)+C(l-s,s).
At equality there is no t dependence left after division, and the
restriction map on that weight is injective by the strict increase
for s-1. This proves uniqueness.

For each of s blocks of balanced positive sizes k=a or a+1 define

    H_k(v) = det( v_(i+j+1) / binom(r,i+j+1) )_(0<=i,j<k).

The product of these determinants has degree l and weight w0.
The shift in (A) is rank one on each block, so their product has
s-degree at most h-1 in the shift parameter. At the exponential
the entries become 1/r_underline(i+j+1) with falling factorials.
Set x=i+1. Clear each row by r_underline(x+k-1). The columns
are monic polynomials in -x of distinct degrees k-1-j, with
nonzero Vandermonde evaluation. This proves attainment.

## 3. Why this first weight fails in W0

Assume also r+ceil(l/s)<=p (note that r+1<p already suffices for the
falling factorial (r+1)_underline(k-i) below, so r+ceil(l/s)<=p is
strictly stronger). Every H_k(1,...,1) is nonzero.
After the same row scaling and division by x!, column j evaluates

    (x+1)...(x+j) (r-x-j)_underline(k-1-j).

These k polynomials of degree at most k-1 are independent by
evaluation on x=-1,...,-k. At x=-i the columns j>=i vanish and
the column j=i-1 has value (-1)^(i-1) (i-1)! times
(r+1)_underline(k-i), nonzero by hypothesis. Hence evaluation
at 1,...,k is invertible as well.

In (C) take a(z)=1, b(z)=u-z. The coefficient R_i is u^(-i-1).
For the unique relaxed candidate the result is a nonzero constant
times u^(l-w0), a pole since l>s. A polynomial P is impossible.
Together with the least-weight reduction this excludes all W0
witnesses through weight w0.

At p=101, r=37, m=9, l=h=4 the relaxed minimum is 6. A surviving
weight-8 example has terms

    48 v1^3 v5 + 5 v1^2 v2 v4 + v1^2 v3^2 + 46 v1 v2^2 v3 + v2^4.

The script constructs this by elimination, checks all scalar equations,
and tests inversion at two vectors. It also checks rank increases
for 112 parameter pairs at this small jet size, and the relaxed
minimum and uniqueness for 15 profiles. These small profiles do
not imply the large-parameter rank statement. In particular h=l
requires only one error factor in the pad5.md argument.
