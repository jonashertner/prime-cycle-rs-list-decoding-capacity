# Prime cycles, periodic counting and the cost of varying the Gowers order

**Status.** Sections 1 and 2 are unconditional. They give a one-variable
counting reduction and a correction to a cube-growth claim in the
literature. Section 3 makes the all-marking error depend on just the
growth of a periodic inverse theorem and a **one-variable** Leibman
bound. It gives a closed inverse-Ackermann error **conditional** on
uniform primitive-recursive majorants. Section 4 proves a separate
unconditional kernel lemma and section 5 audits the dependencies
towards that hypothesis. I have no unconditional numerical cutoff for
arbitrary markings. All list conclusions here concern characteristic
zero, three words, and all three differences nonzero.

Use v5 harmonic5.md, sections 4 and 5, with its finite nilmanifold
notation, envelopes and ladder. Throughout, an upper bound for a
positive lower threshold refers to an upper bound for its reciprocal.
For references use the precise versions

* GT, Green and Tao, [arXiv:0709.3562v6](https://arxiv.org/abs/0709.3562v6).
* CS, Candela and Sisask, [arXiv:1212.3681v2](https://arxiv.org/abs/1212.3681v2).
* M, Manners, [arXiv:1811.00718v2](https://arxiv.org/abs/1811.00718v2).

## 1. Encoding all progression directions in one polynomial path

Let g on Z have degree s on a filtered nilpotent group G with
g(0)=1, and p-periodic projection modulo its lattice. Let JG be
the jet group of degree s with lattice of lattice-valued jets, as
in v5. Write z(a,u) for the jet n -> g(a+un). Let test F on the jet
nilmanifold be 1-Lipschitz in norm (including sup norm), with mean
discrepancy >delta between uniformly sampled a,u mod p and Haar.
We claim a horizontal obstruction follows from **only** GT 2.9,
with one variable, no equidistribution rate in the number of periods,
and no loss from recurrence among characters.

In detail, for d=s(s+1), p>d, it suffices to use GT 2.9 on JG
with its filtration by step dilated by s+1. A step i coordinate permits
polynomial degree up to (s+1)i. The group in layer j is the old group
in layer ceil(j/(s+1)), which respects brackets. Let B bound both the
horizontal length and the smoothness norm supplied by that theorem
for this space and accuracy delta (decrease delta if necessary to
meet the rationality hypothesis). There is a nonzero horizontal
character H of length <=B with real lift such that

    H(z(a,u)) is integer-valued on Z^2.             (1)

To prove this, average the tests on paths

    a=n,  u=n^(s+1)+v

over v mod p and n mod p. This is the original mean, since the
map is a bijection. Fix a v giving discrepancy >delta. The path is
a polynomial in the dilated filtration. Indeed each original step i
coordinate of the jet is a polynomial in a,u of total degree at most
i by the binomial-coordinate description in v5. Apply GT 2.9 for
n=1,...,mp with any integer m>B. The discrepancy is unchanged by
periodicity. Write R(a,u)=H(z(a,u)) and Q(n)=R(n,n^(s+1)+v).
The real lift exists by simple connectivity, and R has total degree
at most s, since an additive lift is linear on ordered exponential
coordinates. Q has degree <=d and Q(n+p)-Q(n) takes integer values.

For **any** real polynomial of degree <=d<p periodic mod 1 with
period p, its nonconstant binomial coefficients are in (1/p)Z.
Indeed the difference by p has integral binomial coefficients by
forward differences. Descend from the top, using
binomial(n+p,j)-binomial(n,j) and p dividing binomial(p,i) for
1<=i<=d. By the GT smoothness estimate, each nonconstant binomial
coefficient of Q is within
B/(mp)<1/p of an integer, hence integral. Therefore d! times
Q-Q(0) has integral ordinary coefficients. Exponents i+(s+1)j
are distinct for i+j<=s, so d! times R(a,u+v) has integral
nonconstant coefficients. Translation back by the integer v and
R(0,0)=0 give d! R integral. On the other hand applying the same
p-period argument first with u fixed gives p R(a,u) integral for
integer a,u, using p-periodicity also for R(0,u). Coprimality of
d! and p now gives (1). More precisely,

    R is integer-valued and d! R has integral ordinary coefficients.   (2)

Integrality of ordinary coefficients of R is **not** implied. For example R(a,u)=binomial(a,2)
on the additive group with step 2, g(n)=binomial(n,2), and H evaluation
of the jet at 0, has denominator 2. The finite differences in v5
need only (2). If i is the largest step detected by H, then some
nonzero i-level character xi_j(h)=H([n -> h^(n^j)]) has
xi_j(g_i) integral, by taking the mixed difference of orders i-j,j
at the origin. Its length is bounded by B times an elementary function
of the basis data and s, without a d! loss, since n^j expands into
binomials with integer coefficients of absolute size <=2^j (j+1)^j.
The i-level property is the bracket argument of v5 section 4.
This proves the required obstruction.

For p<=d the identity d! R integral is still available by using
arbitrarily many periods and fixing a recurring character as in v5.
It is simpler in the v5 envelope to require p>d. This is harmless on
each invocation where p exceeds that envelope. Alternatively input 3
for all p follows by retaining the d! factor on the character.
The scalar Kronecker substitution in this proof also works in any
fixed number of parameters by using distinct powers of base s+1 and
adding independent uniform translates to all but the first variable.

## 2. A falsification and repair in the inverse-theorem proof

These are statements about cubes which can be checked independently of
coding theory. They concern **Claim 3.6.5 as printed** in M, not a
counterexample to the inverse theorem. The repair avoids a potential
gap when one tries to read growth bounds directly from this proof.

Let H be a finite abelian group of size n. A t-cube has origin x
and directions h in H^t, with vertices x+sum_(i in I) h_i.
Write S for a set of these cubes of positive density delta, with
vertices in a set S0 of density >=1-epsilon. For threshold a put

    V = {h : at least a n origins have (x,h) in S},
    W = {(x,h) : h in V and all vertices in S0}.

Glue two cubes in W along a common upper i-face. With other directions
fixed, the glued cube has lower origins x,y for its two faces and
direction y-x in coordinate i. Require at least gamma n upper origins
z giving both cubes in W, with directions z-x,z-y. Denote this set
by G_i. This is the operation in M Definition 3.6.1.

### Counterexample to the half cutoff

Use t=2, H=Z/p, all cube systems full, m=floor(p^(3/4)), I=[0,m)
mod p, a0=m^2/p^2, and take p sufficiently large. For h in I x I
include every origin. For all other h include the first

    floor(p a0 (1-4a0))

origins. Write lambda for the latter origin fraction. Then

    delta = a0 + (1-a0) lambda,  lambda < a0/(1+a0).

Thus at a=delta/2 we have V=I x I. For either i, every positive
gluing threshold gives |G_i|<=p m(2m-1), by taking differences
in one coordinate only. As p grows, a0 tends to zero, p a0 tends
to infinity, and lambda/a0 tends to 1. Hence this upper bound
divided by |S| tends to 1, delta tends to zero and p delta tends
to infinity. The largest proper subgroup has size 1. For any
fixed c1 in (0,1) there can be no positive c2,c3 in that claim,
taking epsilon zero (or arbitrarily small). The factor 1/2 in the
lower bound for |V| following M (3.29) is consequential.

For instance at p=1000000007, m=5623413 the origin counts are p
and 31618. The exact |S| is 63239774583719403314623 and the glue
cap is 63245542356443793396075, below 101|S|/100. This instance
illustrates the mechanism. The limiting family is what excludes
every fixed positive gain.

### Positive replacement with explicit losses

Fix 0<c<=1, t>=1. Use

    rho=c/(10t), beta=rho^2/400, kappa=c beta/(1000 t^2),
    a=kappa delta, gamma=kappa^3 delta^2.

If epsilon<=kappa/2^(t+8), then at least one of the following holds.

1. Some |G_i| >= (1+kappa)|S|.
2. There is a proper subgroup of order >= kappa delta n.
3. delta >= 1-c.

Assume 2 fails. Then |V| >= (1-kappa) delta n^t by summing the
number of origins. Classify a fiber A of V, varying a single h_i,
as small if |A|<=2 kappa delta n, large if |A|>=(1-rho)n, and
medium otherwise. For each i, small fibers account for at most
4 kappa of V. Write sigma_i for the fraction of V on medium fibers.

For a medium fiber of size m, its additive energy is <=(1-beta)m^3.
Indeed let r(h)=|A intersect (A+h)|. If sum r(h)^2 > (1-beta)m^3,
then sum r(h)(m-r(h)) < beta m^3. With z=sqrt(beta), the set
B of h with r(h)>=(1-z)m has size >=(1-z)m. By the triangle
inequality for symmetric differences, all of B-B have r>=(1-2z)m.
Hence |B-B|<=m/(1-2z)<3|B|/2. The set B-B is a subgroup. For
h=b-b' the two translates B-b and B-b' have intersection of size
>|B|/2, so |B intersect (B+h)|>|B|/2. Two such overlaps in B
intersect, giving closure under differences. This subgroup has
size > kappa delta n and < n, impossible.

Fix the other directions, and take X the allowed origins of a lower
face with vertices in S0. At most 2^(t-1) epsilon n origins fail.
On X join x to z whenever z-x is in A. There are >=(1-2^t epsilon)mn
edges by the union bound. The number r(x,y) of common out-neighbors
has sum >=(1-2^(t+1)epsilon)m^2 n by Cauchy-Schwarz, and its sum of
squares is at most n times the energy of A by dropping X constraints.
Discarding r(x,y)<gamma n loses at most gamma n^3 in the first sum.
For nonsmall fibers this is <= kappa m^2 n/4. Cauchy-Schwarz again
gives >=(1-2^(t+2)epsilon-kappa)mn glued cubes on this fiber,
with an extra factor >=1+beta on medium fibers. Thus

    |G_i| >= (1-6 kappa) (1+beta sigma_i) n |V|.

Indeed 1-4 kappa+beta sigma_i >= (1-4 kappa)(1+beta sigma_i)
and 2^(t+2)epsilon<=kappa/64. If |V|>=(1+c/10) delta n^t,
or sigma_i>=c/(10 t^2) for some i, then 1 follows because
beta c/(10 t^2)=100 kappa and kappa<=1/1000.

In the remaining case remove from V every tuple on a nonlarge
fiber in any direction. The remainder V' has size at least
(1-4t kappa-c/(10t))|V|. Its projection omitting i has size
<=|V|/((1-rho)n). Apply discrete Loomis-Whitney (for t=1 use that
V' is nonempty and the sole fiber is large). This gives

    |V|/n^t >= (1-rho)^t (1-4t kappa-c/(10t))^(t-1) >= 1-c/2.

Here 4 t^2 kappa<=c/250. Since |V|<(1+c/10) delta n^t, this
implies 3.

### Use in M Lemma 3.4.9

Take c=c1 from M Claim 3.6.6. Let delta now be the initial density
floor and use the replacement at each current density delta'>=delta.
Take J(t)>1/kappa to exclude the subgroup alternative. Claim 3.6.4
allows any cutoff a, giving an exceptional fraction <=3 nu0/a.
Passing from W to the good W' and simultaneously from gamma to
gamma/2 costs a factor **4/gamma** on this fraction by (3.25).
In particular one should not use the printed 24 nu0/delta in this
step. Claim 3.6.2 costs another nu0/delta. Total loss is at most

    13 nu0/(kappa^4 delta^3) <= 13 kappa delta/100

if nu0<=kappa^5 delta^4/100. Impose also the smallness conditions
from Claim 3.6.6, taking the minimum of these power bounds.
Growth by at least 1+kappa/2 therefore persists. The number of
growth rounds is <=ceil(2/(kappa delta)), or more sharply
<=1+4 log(1/delta)/kappa by taking logarithms. In particular the
iteration m_(j+1)<=C_t(M+m_j) retains polynomial dependence on
1/delta at each fixed t. The new gamma and nu0 are powers of the
parameters up to t-dependent constants, preserving the allowed
losses in alternative (B). Once density reaches 1-c, Claim 3.6.6
uses its own translation cutoff c unchanged.

## 3. An explicit disjunction for arbitrary markings

Define F_0(x)=2^x, F_(j+1)(x)=F_j^[x](x), where brackets denote
iteration. Fix b>=65536. The following result is unconditional. It
exhibits the strength of the uniformity in external inputs that
a **failure** of one closed rate would require.

Let p be prime, p>F_(b+7)(b). Use the three lines and blank of
v5 and proportions alpha, v as there. If a nonzero pair fitting
the marking has

    D/p <= min(alpha/2,alpha-v) - 40/b,

then at least one of the following two witnesses exists.

* **I.** For some y>=b with F_b(y)<p and integer k in [2,y],
  a real 1-bounded function on Z/p of U^k norm >=1/y has no
  correlation of magnitude >=1/F_b(y) with a 1-bounded nilsequence
  on Z/p as in M Definition 1.1.1 of degree k-1, dimension,
  complexity and Lipschitz parameter all <=F_b(y).
* **L.** For some y>=b with F_b(y)<p, a p-periodic projected
  polynomial on a nilmanifold as in GT 2.9, degree, dimension
  and basis rationality <=y, has discrepancy >1/y for a test of
  Lipschitz norm <=1 but **no** nonzero horizontal character of
  length <=F_b(y) giving an integer-valued polynomial (allowing
  subtraction of the constant). One may require the groups and
  paths of section 1, including its step dilation. Equivalently
  for this obstruction, take the interval of length
  p (1+F_b(y)). No such character has C-infinity norm <=F_b(y)
  on this interval, by the periodic coefficient calculation.

In particular if the two inputs have any uniform primitive-recursive
upper bounds on all parameters including their minimum prime cutoffs,
then with

    B(p) = max( {1} union {b>=65536 : F_(b+7)(b)<p} )

we obtain for all sufficiently large primes, on arbitrary markings,

    D/p > min(alpha/2,alpha-v) - 40/B(p).
    3A < p + 2k + 80p/B(p)   for three distinct fits of degree <=k.

For full markings with all three scalar differences nonzero this gives
D/p>1/2-40/B(p), since v<=D/p. The triple assertion uses the final
overlap count of v5 section 5. The fixed starting prime of this
asymptotic corollary is unspecified. Each primitive-recursive function
on naturals is eventually bounded by F_j at some fixed j in the maximum
of its inputs. For clarity, bound all previous functions by F_i(max(C,x))
with a common C, i. A composition uses two iterations and a primitive
recursion of length <=x uses <=x+1 iterations for initial value and
successive updates. Both fit into two iterations of F_(i+1) and hence
F_(i+2) after increasing C. This proves the assertion by structural
induction and B(p) tends to infinity. Thus infinitely many failures of
the displayed asymptotic estimates force at least one of the two
external inputs to admit **no** such uniform majorant.

### Proof of the disjunction

Suppose I and L are absent. Use G(x)=F_(b+1)(x) for x>=b. Only
arguments >=b with p>G(x) are needed in v5. We detail the
elementary costs since otherwise the disjunction could conceal
a third growing-order hypothesis.

Here is a common coarse bound E(x)=F_2(x) for the following
coordinate operations on input allowance x>=65536.

1. Converting M's integral commutator coordinates to rational Lie
   constants, bounding generator Lipschitz costs after normalizing the
   basepoint, and lifting the nilmap to Z by M C.17.
2. On failing A-irrationality, A<=x, making one CS B.1 reduction
   and converting the basis and observable.
3. Constructing the progression jet basis and dilation and pricing
   the reciprocal discrepancy after normalizing a word test.

These bounds concern complexities, not sizes of orbit coefficients.
Here are details justifying the deliberately large allowance.

* For 1 solve for Lie brackets from unit-generator commutators.
  In a layer of weight w the length-two bracket is the unknown,
  with coefficient 1 up to the commutator convention. Longer
  brackets contributing to weight w use only inner bracket outputs
  of weight <w. The outer bracket in them has input weights summing
  to more than the original pair. Thus at fixed output w take
  pairs in decreasing sum of weights, and process w in increasing
  order. Expand the ordered coordinates on the other side by BCH
  too. All generators on that side have step at least the sum of
  the original weights, so no new dependence arises. The resulting
  Lie constants are rational. A bounded real vector in the unit
  fundamental box conjugates a generator by a product of at most
  x truncated exponentials of adjoints. Sum absolute coefficients
  to price this linear combination as a generator cost, using the
  product formula for exponentials and continuity. No denominator
  bound on the real basepoint is needed. M C.17 lifts the map with
  no change to the nilmanifold.
* For 2 a failing character is an integral row of 1-norm <=x on a
  single layer. Restrict that layer to its kernel, restricting layer
  zero too if the first layer changes. To see why the polynomial
  orbit can be put there, CS Lemma 5.4 gives p^i times the character
  of the ith Taylor coefficient in the image of the lattice.
  Its integral value was therefore already in that image, as the
  gcd of the row is <=x<p. Right multiply by the inverse of the
  corresponding lattice element to the power binomial(n,i).
  This leaves the first i-1 coefficients unchanged, puts coefficient
  i in the kernel, and preserves periodicity. Higher layers stay
  unchanged. The character kills all brackets of layer sum i,
  as required of a filtration. This is the CS B.1 argument.
* For the rational basis step choose a rational Lie basis Y adapted
  to the new flag by ordinary elimination, extended to the ambient
  algebra. Use the old log coordinates in this basis, retaining the
  relevant subspace. There is a common integer Delta with

      Delta Z^m contained in log Gamma' contained in (1/Delta) Z^m.

  Indeed take the product of denominators of coefficients of the
  polynomials converting ordered coordinates to these linear log
  coordinates and conversely. The reverse polynomials have no
  constant terms. This gives both containments, including after
  setting the complementary coordinates to zero. The basis is
  nested, so the jth coordinate on the span of the tail beginning
  at j is a homomorphism. Its lattice image has a least positive
  element of size <=Delta. Lift it by a lattice element and reduce
  its subsequent coordinates, in order, to [0,Delta) by right
  multiplication by powers of exp(Delta Y_i), i>j. Earlier
  coordinates are unchanged since the extra brackets have higher
  weights. The resulting logarithms form a triangular adapted
  basis of rational height <=Delta^2, with ordered integer powers
  exactly the lattice by successively removing first coordinates.
  Rational heights of new brackets follow by matrix inversion.
  Generator Lipschitz constants follow by the same product formula
  as before.

  This last correction to the tails matters. Scaling each weak
  basis vector separately, as suggested in the proof of GT A.9,
  can fail on the additive plane with basis e1,e2 and lattice
  generated by (1,1/2),(0,1). Here Delta=2, but the first projected
  generator 1 cannot be lifted by (1,0). The corrected construction
  works regardless of whether a diagonal scaling exists.
* For 3 use the v5 jet generators with binomial weights. Dimension
  <=x(x+1), and multiplying binomials and taking forward differences
  prices the bracket constants. The norm of a length-L word test
  is at most 1+L x times the jet dimension times (1+L)^x by
  telescoping in generator coordinates (L<=x). Divide by this cost
  and allow the factor x 4^L in reciprocal discrepancy. For a
  character of length B, converting from its jet coefficient row to
  the i-level row costs <=x(x+1) 2^x (x+1)^x times B. If lengths
  use Euclidean instead of maximum coordinates another factor of
  x(x+1) suffices.

For an explicit size check on the rational-operation bounds, one
can use truncated formal series through length x for exp and log,
and the Dynkin projection of the degree-j Lie term (nested bracket,
divided by j). For ordered products of <=2x+4 exponentials, even
enumerating all words and their decompositions into <=x nonempty
blocks takes <=(10x)^(10x^2) terms. Each bracket evaluation takes
<=x steps of at most x^3 scalar products and sums on coordinates.
The two triangular conversions of coordinates can use dense
polynomials truncated to weighted degree x, in <=2x variables,
with <=(x+1)^(2x) monomials. The triangular inverse uses <=x
successive layer substitutions, evaluating each monomial by <=x
polynomial products, each with <=(x+1)^(4x) term pairs. Matrix
determinants in dimensions <=x(x+1) use at most (2x^2)! summands.
Even repeating these procedures for each triple of indices and
each layer and taking denominator products uses <2^(x^10)
rational operations on a single conversion. For a value and height
bound each operation can replace the current bound H>=2 by 4H^2.
For real inputs of absolute value <=1 use absolute coefficient
sums, never division by the real inputs. The lattice tail step
uses just the bound Delta^2, irrespective of the initial lift.
These bounds cost less than 100 successive exponentiations to base
2 starting at x per conversion, since 4H^2 iterated l times is
<=(4H)^(2^l). Even allowing 100 conversions fits E(x).

Thus input 1 of v5 follows from absence of I at y=x, followed by
conversion at F_b(x) and rotation to a real test. Input 2 costs
<=E(x). For input 3, a failure would yield the single word test
of v5 and then the path of section 1 with y=E(x). Absence of L
gives a character of length <=F_b(y) and (1). Its i-level row
costs <=E(F_b(y)). All these bounds are <G(x), since E<=F_b
and x>=65536. This contradicts G(x)-irrationality.

Finally the three iterations in v5 defining U,V,P cost at most six
further hierarchy levels. If the previous base function is bounded by
F_j on x>=b, then two iterations of F_(j+1) dominate F_j iterated
F_j^[10](x) times, since x>=10. All previous bases dominate G,
so their iteration counts also dominate the required G^[2](x)
counts in V and P. Therefore P(b)<=F_(b+7)(b), as claimed.

## 4. A direct averaging replacement for M Claim 5.4.4

This section is unconditional. In particular it gives a new option
for the periodic inverse envelope. The displayed denominator near the
end of that claim's proof uses min where a partition would need max
(two unit bumps already give mass 2). A more serious issue in following
the argument literally is that (5.9) controls **admissible** pairs
only. Small distance from a center need not give admissibility, and
the polynomial maps there depend on the center. Here is a way to use
just the one-coordinate estimate (5.7). It spends dimension, so it
does not certify the sharp fixed-order bounds of M.

Let S:H^s -> [-1,1] on a finite abelian group with uniform probability.
Suppose for each i there is a complex 1-bounded Lambda_i with

    ||S-Lambda_i||_2 <= e,
    |Lambda_i(x)-Lambda_i(x')| <= K dist(p_i(x),p_i(x'))

whenever x,x' differ only in coordinate i (the norm bound is global).
The p_i are polynomial maps into the same compact nilmanifold of
dimension m and degree s, with M's word metric. Let phi_j, 1<=j<=Q,
be a partition of unity there, valued in [0,1], with Lipschitz
constants <=L and support diameters <=eta. For any integer D>=1
there is a real B:H^s -> [-1,1] with

    ||B-S||_2 <= s (2e + K eta + sqrt(Q/(D+1))).

It is a sum of <=(QD)^s averages of real 1-bounded nilsequences
multiplied by real scalar coefficients in [-1,1]. Each sequence
has degree <=s, dimension <=s(D+1)m, the original structural
complexity and Lipschitz parameter <=s(D+1)L. All averages are
finite. In particular if ||S||_2^2>=a and the right side is <=a/2,
then <B,S> >= a/2.

**Construction.** Within an i-fiber write b_j(x)=phi_j(p_i(x))
and t_j for the fiber mean of b_j. Average over y in that fiber
using the symmetric kernel

    K_i(x,y)=sum_j b_j(x)b_j(y) sum_(l=0)^(D-1) (1-t_j)^l .

Let P_i denote this operator. Its row integral is
sum_j b_j(x)(1-(1-t_j)^D)<=1. The mean deficit in a fiber is
sum_j t_j (1-t_j)^D <= Q/(D+1), since
(D+1)t(1-t)^D <= sum_(l=0)^D t(1-t)^l <= 1.
By weighted Cauchy-Schwarz and symmetry this operator contracts
L2, and by positivity also sup norm. On its support Lambda_i
varies by <=K eta. Hence the pointwise error in P_i Lambda_i
is <=K eta plus the row deficit. Its L2 norm is at most K eta
plus sqrt(Q/(D+1)), using deficit in [0,1]. The triangle inequality
gives the claimed cost per coordinate. Take B=P_1 ... P_s S and
telescope against S, using contraction at every prefix.

In the product each coordinate is replaced by an independent
uniform value in H exactly once. For each factor (1-t_j)^l
also take l independent replacements of the relevant coordinate
and use the product of their (1-b_j) values. After fixing all
random values, every argument of a b_j is an affine function
of x and the terminal value of S is a scalar. Each expanded term
uses <=s(D+1) factors, each Lipschitz on its own copy. The direct
product proves the stated bounds. This is why no simultaneous
low-dimensional model for all centers is required.

A partition with bounded costs comes from an eta/4-net via
max(0,1-2 dist/eta) bumps normalized by their sum (>=1/2). One
can take L=12Q/eta. Such a net can be taken from a rectangular grid
in the unit fundamental box. Indeed the ordered coordinate map is
Lipschitz on the box by telescoping and bounding the adjoints of
prefixes as in section 3. If C bounds that constant for sup distance,
Q<=(2+ceil(4C/eta))^m works.

In M take S=S_s f for real f and Lambda_i from (5.5) permuted
as in (5.7). Thus e<=sqrt(epsilon), K=K1, a=delta^(2^(s+1)).
First choose epsilon<=(a/(12s))^2, then eta<=a/(6s(1+K)),
then D>=Q(6s/a)^2. M Lemma 5.5.1 uses **B itself**, which has
the required reality, size and correlation. In the expansion
after applying the lower-order inverse theorem one can average
independently at each of its occurrences. Pigeonholing loses
at most (QD)^(s times the number of occurrences), regardless of
the cardinality of the averages. This gives the form needed for
the disjunction, without the admissibility step.

## 5. Where degree-uniform growth still has to be checked

This audit records potentially useful reductions of the uniform
majorant hypothesis. It is not a proof of that hypothesis. In
particular a bound proved with an arbitrary order-dependent O(1)
exponent cannot be used to estimate a growing Gowers order.

A sufficient accounting rule is the following. Suppose all local
updates in a recursion are bounded by a common primitive-recursive
function of current parameters, with a primitive-recursive depth
bound in initial parameters and at most two sequential subordinate
calls at each node. Parallel calls with a common input bound and
output combined by a bounded local update count as one call. Then
the overall majorant is primitive recursive. Replace the local
function by a monotone majorant via a bounded maximum and serialize
the binary tree in <=2^(depth+2) entries and returns, using the
majorant at each local step. This rule would **not** justify
iterating a lower-order instance a number of times depending on
its own returned bound.

### Cyclic inverse

* In M sections 2.2 to 2.5, the losses in cube cleaning are
  power losses by face counts. The component splitting has at
  most 2/delta pieces at residual density delta/2. Appendix A
  gives an explicit connectivity tail. In Claim 2.5.5, the K
  components and further connected pieces call the same lower
  t-1 estimate in parallel. The accuracy choices in (2.6) are
  made before the calls, using first h1, then epsilon0, then
  epsilon1 after obtaining K.
* In Theorem 3.4.3 the general recursion decreases
  I=sum_r(r+1)d_r by one, without increasing total dimension.
  Inside a step the witness index R drops on each retry, at most
  t times. The cube loss is budgeted at delta/(2I) per step.
  The density-growth loop in Lemma 3.4.9 can use section 2 above.
  Establishing a uniform bound on the **local** updates still
  requires the losses in 3.3 (generalized cocycles), 3.5
  (discrete Cauchy-Schwarz surrogates) and 3.6 outside the
  corrected loop, including the smallness requirements.
* In Theorem 4.1.1 the recursive indices are (s,t) with t<=s.
  There is a parallel call at (t-1,t-1) and a subsequent call at
  (s,t-1). The depth is <=s(s+1)/2. In addition to the preceding
  costs, one needs uniform local bounds for the constructions in
  sections 4.2 and 4.3 and Appendix C, including tolerance choices
  before each recursive call. The degree doubling in the domain
  extension exponent kappa is per node, not a new recursive index.
* The graph extraction in Lemma 5.3.1 uses <=4/(epsilon^2 eta)
  disjoint pieces once a uniform eta has been fixed via 1.3.3.
  Section 4 above removes Claims 5.4.4 to 5.4.6 from the dependency
  chain. One needs the uniform costs of 5.4.2 itself and of the
  transfer into 5.5.1. In section 5.5 the only remaining inverse
  call is at order s-1. In all these steps include prime thresholds,
  not just correlation and complexity at admissible primes.

### One-variable counting

* GT Theorem 7.1 uses degree d and nonlinearity m*<=m, the dimension.
  A same-degree refinement reduces m* while keeping m. Passing to
  the relative square costs at most twice m and reduces d after
  quotient. Thus depth <=(d+1)(2^d m+1). In the differencing step
  calls for different shifts use uniform input allowances. Output
  horizontal characters of coordinate size B cost at most
  (2B+1)^(2m) bins before the same-degree refinement.
* Section 1 here removes multiparameter extrapolation. For the
  one-variable extrapolation in GT 7.10, if smoothness C holds on
  n0+Q[1,L] inside [1,N], |n0|<=2N and L>=N/B, expand back by
  substituting (n-n0)/Q in the binomial basis. Multiplication by
  d! Q^d clears the integer parts. For the errors the coefficient
  of n^i from a degree-j term costs at most
  d! Q^d (2N+d+2)^ (j-i) 2^j C/L^j for j>=i, by multiplying the
  j linear factors. To convert to binomials, n^i contributes only
  to orders <=i with coefficients <=2^d(d+1)^d. This preserves
  the required N^(-i) scale even with an unbounded progression
  origin n0.
* The external degree-uniform audit would also need the torus,
  vertical and bracket-polynomial estimates, the same-degree
  factorization and metric estimates of GT. The lattice-basis
  part can use the corrected construction of section 3. No
  multiparameter erratum or sharpening of inverse correlation
  in fixed degree is required.

### Machine checks

harmonic6.py tests the path encoding and translation, glue support,
energy and deletion costs, weak lattice correction and substochastic
kernels over two coordinates. It includes
an integer counterexample instance at p=1000000007. Harmonic6.lean
proves path-digit injectivity, two cleared cost inequalities and
the finite counterexample arithmetic. These do not formalize the
external analytic inputs or the asymptotic rate.
