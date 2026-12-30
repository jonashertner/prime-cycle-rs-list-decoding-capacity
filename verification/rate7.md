# Periodic counting with a bounded carry

**Unconditional result.** The one-variable equidistribution obstruction
L of v6, harmonic6.md section 3, is impossible. This includes all
orders in that obstruction, with one uniform primitive-recursive bound.
The key is a sumset argument in the prime period. It replaces the
quantitative bracket-polynomial step even when the first-layer
coordinates have no real size bound.

**Remaining input.** With v5 and v6, any counterexample to the stated
inverse-Ackermann error for arbitrary three-line markings would now
require obstruction I alone, the growing-order cyclic inverse theorem.
The finite all-marking implication in section 5 states the quantifiers.
The accompanying inverse7.md supplies a proposed paper argument
for the required growth. Its repairs and numerical envelope need
independent review. The finite implication below does not require
that argument.

## 1. A bracket congruence over a prime cycle

Let p be an odd prime, ξ a real vector of length l with p ξ integral,
M a nonzero skew-symmetric integral l-by-l matrix, and p b integral.
Write B(v,w)=v^t M w. Suppose that on a set S of at least two
residues,

    a + h b + B(floor(h ξ),ξ) = 0 mod 1.                         (1)

All vector floors and fractional parts are componentwise. This test
is well defined modulo p because B(ξ,ξ)=0. Put

    t = ceil((p-1)/(|S|-1)),    C = max |M_ij|.

Then there is a nonzero integral row v with

    ||v||_1 <= 4 l^2 t C,    v ξ integral.                       (2)

To see this, the t-fold sumset of S covers the prime field by
Cauchy-Davenport. For each h choose such a representation, and take
y_h to be the sum of the t fractional-part vectors of the summands
times ξ, that is, sum of {s ξ} for the chosen s. Thus y_h is in
[0,t)^l and y_h - h ξ is integral. Adding (1) gives

    B(y_h,ξ) = t a + h b mod 1.

For all h,k form the integral carry

    w = y_h + y_k - y_(h+k) - y_0.

It has coordinates of modulus <2t and B(w,ξ) integral. If w^t M
is ever nonzero this gives (2). Otherwise h -> (y_h-y_0)^t M is
an additive map from the cycle into a real vector space, hence zero.
Taking h=1 shows ξ^t M integral. Any nonzero row of M gives (2)
by skew symmetry. This last case is important even when S is dense.
The argument permits dependent coordinates, repeated carries and
arbitrary representations of the residues.

For completeness, the sumset bound for nonempty U,V with sizes u,v
and u+v<=p+1 follows by supposing U+V lies in a set E of size
u+v-2. The product of X+Y-e over e in E vanishes on U times V,
but its coefficient of X^(u-1) Y^(v-1) is binomial(u+v-2,u-1)
nonzero modulo p. This coefficient is the weighted sum of grid
values with reciprocal Lagrange denominators on each axis. Check
on monomials of the given total degree or lower by univariate
interpolation. If u+v>p every translate of -V meets U. Iterate.

## 2. Prime-period counting theorem

Use F_0(x)=2^x and F_(j+1)(x)=F_j iterated x times from x, as in
harmonic6.md. Let x>=65536 be an integer. Work on a connected simply
connected nilpotent group G with lattice Γ, filtered by connected
rational subgroups G_1=G,...,G_(s+1)=1 satisfying the bracket rule.
Use an ordered adapted Mal'cev basis in increasing weight, with
integer second-kind coordinates for Γ. Bound s, dimension, Lie
structure-constant heights and generator Lipschitz constants by x.
A generator bound x for a function means the change under a left
translation by exp(v X_i) is <=x |v| at every point. Use 1-bounded
complex tests. A polynomial path g on Z has log coordinates of degree
at most the respective weights. Assume g(0)=1 and g(n)Γ p-periodic.

**Theorem.** If p>F_5(x) is prime and a test has mean on the period
differing from Haar by more than 1/x, some nonzero horizontal
character of coordinate 1-norm <=F_5(x) is identically zero modulo
one on g.

Here a horizontal character is a real homomorphism integral on Γ,
taken modulo one. Its lift is linear on log coordinates, kills all
brackets, and has an integral row on the ordered generators. In
applications to an unnormalized starting point one first normalizes
as in harmonic5.md section 4 and subtracts the constant character
value. The paths needed for harmonic6.md section 1 already start at
the identity after passing to the two-variable polynomial. The
substituted one-variable path can be normalized even if the
translate v is nonzero.

### Vertical reduction

We prove the result recursively. The global growth account is in
section 4. At a call write x for the current allowance and remove
any trailing trivial layers. A trivial space gives no discrepancy.
The top layer G_s acts by a central torus with its adapted
coordinates modulo one. Convolve the test along it with the product
of Fejer kernels of order R=(100x)^8. This changes sup norm by
less than 1/(2x) and preserves Haar mean by invariance. Indeed in one coordinate the expected circular
distance is <=2/sqrt(R), by the kernel bound 1/(4 R t^2) at
distance t and splitting at 1/sqrt(R). Sum over <=x coordinates
and multiply by x. The expansion has <=(2R+1)^x terms, each a
vertical Fourier component with coefficient at most one. Thus for

    B0 = 4x (2R+1)^x

one component φ has discrepancy >1/B0. It has the same sup and
generator bounds by centrality. Frequency zero descends to G/G_s
and we use the theorem there at lower degree, pulling back its
character. At s=1 a nonzero frequency is a scalar times a torus
character. Its mean on a linear orbit is zero unless it already
provides the claimed obstruction.

At s>=2 with nonzero frequency, Haar mean is zero. At least a
fraction 1/(2 B0^2) of shifts h modulo p have

    Re mean_n φ(g(n+h)Γ) conjugate(φ(g(n)Γ)) >= 1/(2 B0^2).

Indeed their overall mean is the square of the modulus of the
original mean. Write g(h)=u_h γ_h with u_h in the ordered unit
fundamental box and γ_h in Γ. Use the relative square

    D_i = { (a,b) in G_i times G_i : a b^(-1) in G_(i+1) },
    D = D_1 / diag(G_s),    with its induced filtration.

The bracket rule follows by using diagonal generators of weight i
and first-slot generators of original weight i+1 in layer i. With
the lattice induced by Γ times Γ, these also give an adapted
Mal'cev basis on removing the diagonal top layer. To verify this,
before quotient order the diagonal and first-slot generators by
their new weights, respecting original order within each type.
An element with lattice coordinates projects in the second slot
to arbitrary integer powers of the original generators. Remove
its diagonal copy. The first slot is then a lattice element of
G_2. Moving the diagonal factors through the first-slot ones
only produces higher-layer first-slot corrections. In weight order
the first-slot coordinates are determined successively by the
integer lattice coordinates in G_2, since conjugation by a lattice
factor acts trivially on each successive layer. Equivalently remove
each layer of the pair using these generators, first matching the
second slot modulo G_(i+1), then the difference modulo G_(i+2).
The diagonal top lattice is central and gives precisely the
discarded coordinates. The quotient has degree <=s-1.

Use in D the pair path

    (u_h^(-1) g(n+h) γ_h^(-1), g(n)).

It starts at identity and is periodic modulo the stated lattice,
since its period difference is in the pair group by construction
and in Γ times Γ by checking each slot, hence in the intersection. To see polynomiality,
write X(n)=log g(n). The first log is

    Ad(γ_h) BCH(-X(h),X(n+h)).

Its difference from X(n) has degree <=i-1 in original weight i.
The translation difference lowers degree, and every commutator
correction includes a fixed input of positive weight. In layer
one the difference vanishes. The function
φ(u_h aΓ) conjugate(φ(bΓ)) on pairs descends to D by the common
vertical frequency. Its Haar mean is zero by translating the
first slot alone by G_s. All generator costs are bounded uniformly
in h since only u_h enters the test. We can therefore use the
lower-degree theorem on each good shift and select a single
nonzero character occurring on many shifts. Section 4 gives the
cost of this selection.

## 3. Returning from the relative square

Lift that character back to the pair group. On logs (U,V) it is

    α(V) + β(U-V),

where α is horizontal on G and β is an integral row on Lie G_2
killing [Lie G,Lie G_2], by the diagonal and first-slot brackets.
Extend β by zero on weight-one coordinates. Write

    X(n) = sum_(j=1)^s binomial(n,j) X_j,   X_j in Lie G_j.

Let ξ be the weight-one part of X_1. Then p ξ is integral, and
the weight-one part of log γ_h is floor(h ξ). For weight-one basis
vectors define

    M_ij = 2 β([X_i^basis, X_j^basis]).

This is integral. Indeed the log of the group commutator of the
corresponding lattice generators belongs to Lie G_2, where β is
integral on lattice logs since it kills [Lie G,Lie G_2]. Modulo
this last space the commutator log is their bracket.

Doubling the character and applying it on the pair path gives,
for every selected h and every integer n,

    2 α(X(n)) + 2 β(X(n+h)-X(h)-X(n))
       + n B(floor(h ξ),ξ) = 0 mod 1.                          (3)

All BCH terms of length >=3 die under β. The bracket between
X(h) and X(n+h) also dies since their weight-one projections are
parallel. The remaining conjugation bracket gives the last term.
The factor two handles a possible half-integral coordinate on
a lattice element outside G_2.

More explicitly, write b_j=2 β(X_j). For j>=2 one has p b_j
integral. To prove this take the lattice elements
g(n)^(-1)g(n+p). Applying 2β to their logs gives integers by
BCH on ordered integer coordinates, as the sole extra terms are
brackets with coefficient one half. The integer is precisely
2β(X(n+p)-X(n)) by the same parallelism. Read its binomial
coefficients from highest to lowest, using p>s and p dividing
binomial(p,j) for 1<=j<=s.

If the largest j>=3 with b_j nonintegral exists, the order j-1
binomial coefficient in (3) is 2 α(X_(j-1))+h b_j modulo one.
It cannot vanish at two distinct residues. Thus all b_j for j>=3
are integral, and the order-one coefficient is exactly (1) with
a=2 α(X_1), b=b_2. For M nonzero, (2) gives the required
horizontal character on G by projection onto layer one.

If M=0 then the extended β kills every bracket. Hence (3) at
two distinct shifts gives b_2 integral as well. When β=0 the
nonzero row α already annihilates g modulo one, by the original
undoubled character. Otherwise take the largest i>=2 such that
β is nonzero on Lie G_i. The integral character 2β there kills
Lie G_(i+1) and all brackets. Its value on the ith group Taylor
coefficient is integral because b_i is integral and brackets die.
One can shrink the filtration in layer i alone, leaving G
unchanged, and right-multiply the path by a lattice polynomial
so it is adapted to the smaller flag. Here are details to avoid
any divisibility assumption on the row.

Take the primitive row λ on layer i obtained from 2β by dividing
by its layer gcd m. Then p>m. Extend λ as 2β/m on all log coordinates.
This is horizontal but need only be integral on the lattice of
G_i. Apply i times the group difference h(n+1) h(n)^(-1) to
the path h(n)=g(p n). Each difference lowers the permitted
coordinate degrees by one, by BCH with at least one difference
in every surviving term. The value at zero therefore belongs to
G_i and also to Γ since h is lattice-valued. Applying λ to it
gives the ordinary ith difference of λ(X(p n)), precisely
p^i λ(X_i), since λ kills higher layers. Thus p^i and m times
λ(X_i) are both integral, and so λ(X_i) is integral.
Choose a lattice
element γ in G_i with the same λ-value and right multiply by
γ^(-binomial(n,i)). This does not change any orbit point. In
layer i it cancels the λ-component of the coefficient of degree i.
Restrict G_i to the kernel of λ therein. The bracket rule holds
because β kills brackets. The sum of dimensions strictly drops.
Reapply the theorem at this smaller flag. A horizontal character
there is a character of the very same ambient group and lattice,
so no extension of a character on a subgroup is needed.

## 4. A uniform allowance

This account gives deliberately large bounds. Use E(y)=F_2(y).
At allowance y>=65536, the pre-recursion parameters for either
lower-degree invocation are <=E(y). Indeed R, 4 B0^2, the new
dimension <=2y, and the additional generator costs from
Ad(u_h) all fit. The adjoint is a product of <=y truncated matrix
exponentials, each through degree y on a matrix with entries
bounded by y. The Lie brackets in the pair basis are copied from
the old brackets or zero, with the diagonal top coordinates deleted.

If lower-degree output is bounded by z>=E(y), horizontal
characters on the pair space have <=(2z+1)^(2y) possibilities.
Thus one character works on a set of size >=p/U where

    U = 2 B0^2 (2z+1)^(2y).

For p>2U this gives at least two shifts and t<=2U+1. The carry
bound (2), the row gcd and all character lengths pulled back
through one such step are <=E(z), since C<=2 y^2 z.
A filtration refinement costs <=E(z) in new basis complexity,
generator costs and matrix heights by the rational basis
construction of harmonic6.md section 3, applied to the primitive
row. As the group is unchanged, the same conversion bounds the
character length upon returning, with another E applied to the
current allowance. The quoted construction uses rational
triangular lattice lifts, not separate diagonal rescaling.
In detail a weak rational adapted basis for the flag change uses
one linear row reduction. Bound the rational BCH changes to and
from ordered coordinates by multiplying the denominators of
their coefficients into Δ. The old log lattice in the weak
basis contains Δ times the integral grid and lies in the grid
of mesh 1/Δ. Successively lift a least positive coordinate of
each lattice tail, reducing later coordinates into [0,Δ) by
right multiplication with these grid elements. Log entries have
height <=Δ^2, so matrix inversion prices the reverse conversion.
All this fits the cost estimate for those same operations in v6.

For a global serialization start at x. Along any descent the
dimension at most doubles at a degree drop and is unchanged in
a flag refinement. There are <=x drops along a path and <=x 2^x x
successive refinements at a fixed degree, since the sum of flag
dimensions decreases. Thus path length in nodes is at most

    H=(x+1)(1+x^2 2^x).

At a node the lower-degree calls at different shifts run in
parallel at a uniform bound. For growth purposes there are at
most two sequential children, first a lower-degree call and then
possibly a flag refinement. At most 20 updates by E per node
cover preparation, selection, refinement and return, including
all prime thresholds. The whole computation uses at most
20 times 2^(H+1) iterations of E. This count is less than
F_3(x), so even two iterations of F_3 from x suffice. Using
F_5(x) also allows one initial unit-box normalization as in v6.
This proves the theorem and covers all minimum prime conditions.

## 5. Implication for three-line markings

In characteristic zero let n of p positions have one of three
prescribed lines, v the largest line count, and D an inclusive
degree cap for a nonzero polynomial pair fitting the marking,
allowing common zeros. Set b>=65536 and p>F_(b+7)(b). By harmonic6.md
sections 1 and 3 and the theorem just proved, if

    D <= min(n/2,n-v) - 40 p/b

there must be a real 1-bounded function on the prime cycle of
U^k norm >=1/y for some b<=y and 2<=k<=y with F_b(y)<p, having
no correlation >=1/F_b(y) in absolute value with any 1-bounded
periodic nilsequence of degree k-1 and complexity, dimension and
Lipschitz parameter <=F_b(y) in the Manners convention. The reason
is that the one-variable alternative L in v6 would contradict
section 2, since F_5(y)<=F_b(y). For the right-invariant metric
the generator step of length |t| costs at most |t|, and horizontal
character size in the given coordinates is bounded by the 1-norm.
In particular no uniform growth
conjecture about Leibman counting is required anymore.

If the inverse theorem alone has a primitive-recursive joint
majorant including the prime cutoff, this gives, for all sufficiently
large primes and B(p)=max({1} union {b>=65536 : F_(b+7)(b)<p}),

    D/p > 1/2 - 40/B(p)

on full markings with each of the three scalar differences nonzero,
since then v<=D. The proposed argument in inverse7.md would
discharge this hypothesis, giving the explicit start B(p)>=65536.
More fully, on accepting that growth argument the bounds are

    D > min(n/2,n-v) - 40 p/B(p)
    3A < p + 2k + 80p/B(p)

for any marking and for three distinct fits of inclusive degree
k with at least A hits each, respectively. The latter follows
by factoring all common hits and counting exact double hits as
in harmonic5.md section 5. The Python and Lean files test selected finite lemmas,
without formalizing the analytic proof or specifying a starting
prime. No transfer to finite characteristic is made here.
