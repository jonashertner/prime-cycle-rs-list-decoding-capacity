# A. A quantitative Fourier alternative with arbitrary erasures

This is an explicit test on any partial three-color marking in
characteristic zero. It gives a necessary higher-order uniformity
obstruction to a large loss. It does not eliminate that obstruction.

Let alpha=n/p be the marked proportion and v the **proportion** of
the largest color among all p sites. Let D be the degree cap of a
nonzero pair on the three lines, as in sixth.md. Let s>=3 be an integer,
delta=2^(-s), l=s+8, and put

    b = 4096 l 2^(2s) + 1,     H = 2^(5s+26) l^2,
    R = 2 H l,                 M = 2 R + 1.

Assume p>M. Read the M letters at positions x+ai for -R<=i<=R,
with independent uniform x and nonzero a modulo p. Include blanks
as the fourth letter. If the distribution is within delta^2/64 in
total variation of the iid law with the same one-site frequencies, then

    D/p > min(alpha/2, alpha-v) - delta.                          (1)

Consequently n-2D < 2 delta p when all three polynomial differences
are nonzero, since then v<=D/p. This covers missing sites and arbitrary
triple overlaps. In particular the three-message bound in this case
is 3A < p+2k+2 delta p.

## Proof with numerical margins

Assume instead that rho=D/p is at most the right side of (1).
On each dilation the same degree bound holds by Galois conjugation
after changing the three target lines to rational ones. Rank descent
gives a cyclotomic solution even if initially given only a complex one.
For every nonzero step use the strip construction of sixth.md,
including (2) and (3), with this H and b. Write a(t) there as a local
density of root projections, distinct from the step variable a above.
The average of w is at most rho.

Use c=rho+delta/4 and psi=(c-w)_+. Its mean is at least delta/4,
and its maximum is at most 1/2. By (3), the fraction of psi-mass
where a(t) >= rho+delta/2 is at most c/(rho+delta/2) <= 1-delta/2.
Thus the event w<c and a(t)<rho+delta/2 has probability at least
delta^2/4. As in the middle interval argument of sixth.md, the
mean additional cost there, bounded by the unconditional mean of
the positive error with the event indicator, is at most

    b (8l+1)/(3H) < delta^3/1000.

Indeed log(8H)<=8l by log 2<1 and 2 log l <= 2l, and b<=4097 l delta^(-2).
Discard the event that this cost exceeds delta/8. Rounding the
center as before gives a fraction greater than delta^2/5 of certified
windows in the joint step and center law. In each, fewer than
(rho+delta/2)b middle sites are excluded and each retained site has
C_i < rho+3 delta/8. This construction permits different polynomial
pairs for different steps.

In the exterior keep only offsets b<=|j|<=R-b and assign weight
K(|j|+b), with K as in sixth.md. These are lower bounds on the
weights as seen from any middle site. Their sum is at most 1 by
monotonicity and at least 1-delta/4 by integration on [2b,R],
on both sides. Indeed the omitted center costs at most
4b(1+8l)/(3H) and the tails at most 4 exp(-R/H). The largest weight
is at most 8l/(3H). Under the iid law the sum on active exterior sites
has mean at least alpha-delta/4 and variance at most 8l/(3H).
Chebyshev bounds the probability of a sum below alpha-delta/2 by
128l/(3H delta^2) < delta^2/128.

With the same good exterior, two certified middle words must agree
at any common retained position where both are active. Indeed the
strip determinant inequality (5) in sixth.md gives cost sum at least
alpha-delta/2-1/(3H), exceeding 2 rho+3 delta/4. Hence one ternary
prediction per exterior matches all retained active letters. Choose
arbitrary predictions for undefined entries. Under the iid law the
middle indicators of **active and mismatching** are independent,
each with mean at least alpha-v >= rho+delta. Their expected sum
exceeds (rho+delta/2)b by at least (b-2)delta/3 since b delta >= 12.
Hoeffding bounds the lower tail by exp(-2(b-2)delta^2/9) < delta^2/128.
Adding both bad probabilities and the total variation error gives
less than delta^2/5, a contradiction.

## A sufficient Gowers test

For each of the four indicators subtract its mean. Let U be the
largest normalized Gowers U^(M-1) norm of the four centered functions.
An entirely explicit sufficient condition for (1) is

    4^M M U / 2 + 1/p <= delta^2/64.                              (2)

Indeed first allow zero step, changing the whole law by at most 1/p.
For any one pattern telescope its probability against the product
of marginals. Each of the M terms has one centered function at some
position j, with all other factors bounded by one. Its magnitude is
at most U. To see this, eliminate one other position i at a time by
averaging along (x,a) -> (x-i h,a+h), then applying Cauchy-Schwarz
to remove every factor invariant under this shift. On squaring, the
remaining factors and their conjugates appear with one new independent
difference h. After M-1 steps the surviving j factor is the defining
Gowers cube with increments (j-i)h, uniform because p>M. Taking the
appropriate root proves the bound. Sum over patterns and divide by two.
Use the normalized convention in which the 2^d-th power of U^d is
the average conjugated cube product.

Equivalently, any excess at least 2 delta p requires some centered
indicator with norm strictly above the explicit threshold obtained
from (2). The order and required uniformity are expensive. Intervals
can fail (2) even while shifts.md succeeds. A quantitative inverse
theorem alone would yield structure in a single indicator. It would
still need an argument controlling the full marked pair on that
structure. No bound for all colorings follows from (2).

## A family with no uniformity assumption on the erasures beyond the construction

Replace the three equal groups in sixth.md by **any** partition of the
h character values into four groups, including a blank group. Give the
exceptional sites arbitrary labels. For p >= (t+1)^2 h^(4M), h>=2,
with the same non-power hypothesis on f as there, (1) holds. Indeed
for any nonzero step the Fourier argument there applies to f(a X)
with the same t. The distance to the iid law on uniform character
values followed by grouping is at most

    h^M ((M t)/sqrt(p) + 2 M t / p).

Replacing the marginal in the product by the actual one costs at
most M times that distance by coupling. The total is bounded by
3M(M+1)2^(-M) < delta^2/64 by the displayed p threshold.
For fixed t,h take the largest available s. As in sixth.md this
gives error O_{h,t}(p (log log p)^(3/5) / (log p)^(1/5)) with the
explicit cutoff above. The theorem includes unequal and sparse
classes. The sharper balanced theorem is preferable when applicable.
