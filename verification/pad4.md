# The local degree and a translated Wronskian

**Unconditional inequality with one intrinsic parameter.** For a nonzero
pair of degree at most D in characteristic zero on any n marked sites
of the prime cycle, assume each of the three colors occurs at most D
times. Let g=n-2D>0, p>=7. Use the exponent-field reduction at the
place above p from the pinned v3 archive, in v2/prime_rs/overlap.md.
Its r is the local degree at infinity of the unique primitive reduced
map. It can be computed from the exponent coloring. Then

    3 g^2 <= 9 r^2 + 2 r p - 6 r - 2 p.                         (1)

This gives g=o(p) for any r=o(p), with **no further condition on
reduction loss**, and includes arbitrary omissions. For example if
r <= p/t with t>=2, then g/p <= sqrt((2t+9)/(3 t^2)). It also
gives g<=1 when r=1. The square root is an exact real bound.

If 24r<=p then 27g<5p, crossing 11/27 in D/p for a full marking.
If 50r<=p then 1000g<121p. At k=(p-3)/2, p>=10000, this last
bound precludes any triple at or above floor(sqrt(kp-1)) with such
a reduction. Indeed after the usual common-root division,
3A<=p+2k+g gives A+1<707p/1000, and

    10^6 (kp-1) - (707p)^2 = 151 p^2 - 1500000 p - 1000000 > 0.

If the gap before testing the reduction is nonpositive, the same
decoding inequality holds with zero in place of g. The surviving
case with r>p/50 still requires an argument. In particular, (1)
can leave linear gaps at r proportional to p.

## An exact reformulation of the logarithmic obstruction

Write d=H+r here, where H is the reduction loss. This d denotes
the degree parameter of the Padé problem alone. Set M=2d+g<=p.
The inherited necessary conditions are 6H+3g<=p and a nontrivial
solution of

    y^r A(y) = log(1+y)^r B(y) mod y^M,
    deg A <= H,  deg B <= d.

Over the exponent field F_p, the dimension of this solution space
equals that of polynomials V of degree <M satisfying

    V(x) = V^(r)(x) = 0    for every x=d+1,...,M-1.              (2)

Here V^(r) means the ordinary r-th derivative. All derivative orders
and every polynomial degree in this correspondence are less than p.

To see this, let c_i,b_i be the ordinary coefficients in X of
(X-1)^r A(X-1), B(X-1), respectively, for i=0,...,d. Substitution
of X=exp(t) converts the congruence to the moment identities

    sum_i c_i P(i) = sum_i b_i P^(r)(i)    for every deg P<M.    (3)

Indeed take P=X^j and multiply the t^j coefficient by j!. The
formal logarithm and exponential are inverse through degree p-1.
Conversely (3) forces the first polynomial to have an r-fold root
at 1 by its vanishing first r moments. Thus there is no additional
constraint on c.

Take U(T)=prod_{a=1}^{M-1}(T-a) and put

    V(T)=sum_i b_i U(T-i).

The translates for i=0,...,d form a basis of the polynomials of degree
<M vanishing at d+1,...,M-1. They all vanish there. Taking consecutive
finite differences gives distinct degrees M-1 through M-1-d with
nonzero leading coefficients, and the dimension of this space is d+1.
Applying (3) to P(X)=U(T-X) gives

    sum_i c_i U(T-i) = (-1)^r V^(r)(T).

Conversely given (2), the basis property gives unique c and b solving
this polynomial identity. The coefficients of U(T-X) as a polynomial
in T span the whole test space in X, by triangularity with nonzero
binomial coefficients of order M-1. This proves (3) and the dimension
identity. It remains true at M=p. In particular (2) has a nonzero V.

## Ramification at consecutive points

Put l=d+g-1, the number of consecutive roots in (2). For r<=k<=g
consider the k translates V(T+i) for i=0,...,k-1. Since deg V>=l,
finite differences show independence. Their ordinary Wronskian W
is nonzero of degree at most k(M-k). In fact use the differences
as columns of degrees m,m-1,...,m-k+1 with m=deg V<p. The top
coefficient determinant is a Vandermonde in these degrees, expressed
in the falling-factorial basis. It is nonzero. Its degree in T is
k(m-k+1).

At each of the d+g-k common points x=d+1,...,M-k, Taylor expansion
of the translate space omits positions 0 and r by (2). A basis
echelonized at x therefore has k distinct orders each belonging to
the positive integers other than r. Their sum is at least

    1+2+...+(k+1)-r.

The Wronskian loses at most k(k-1)/2 orders by differentiation. Thus
each such x supplies at least 2k-r+1 zeros with multiplicity. Hence

    (2k-r+1)(d+g-k) <= k(2d+g-k),
    (k-r+1)(g-k) <= (r-1)d.                                    (4)

For g>r choose k=floor((g+r-1)/2). This gives
(g-r+1)^2 <= 4(r-1)d+1. It also holds for 1<=g<=r since d>=r.
Substitute 6d<=p+6r-3g, expand and cancel both linear terms in g
to obtain (1).

## Verification boundary

The pure Python script pad4.py compares both nullities by independent
elimination. For (3) it tests the multiples of the vanishing polynomial
on 0,...,d, exactly the condition for the functional on the right
to be a linear combination of the d+1 evaluations. Divided derivatives
make the same test since r! is a unit. For (2) it uses a free multiplier
on the other interval. It maps kernel vectors and checks the omitted
orders directly on small instances. The formal high-gap controls at
23, 31 and 89 are included. The scalar implication from (4) is tested
on every admissible numerical profile through 307.

Lean checks the algebraic rearrangement from the relaxed midpoint
inequality g^2+r^2 <= 2rg+4rd and the color count, followed by the
two uniform rational thresholds. For g>r that relaxed input follows
by dropping 1 from g-r+1 and using 4(r-1)d+1<=4rd. For g<=r use
d>=r directly. The transfer from the cycle to (3), the Wronskian
proof and the Johnson application are written mathematical arguments.
