# Exact recovery by cyclic error prefixes and locator pencils

**Scope.** The solver lists every polynomial of degree at most k
with at least A agreements. It takes any received word and needs no
promise on the answer count or involution. This is a practical finite
algorithm for the sizes in benchmark.csv. The prefix bound grows
exponentially at a fixed gap past Johnson near half rate. The polynomial
bit-complexity theorem in v4 is a distinct algorithm with large constants.

## Using the implementation

From this directory run

    c++ -O3 -std=c++17 cycle.cpp -o /tmp/primecycle5
    python3 -B decode.py --solver /tmp/primecycle5 < examples.jsonl

Supply one JSON object per line. The three examples use a split field,
a chirp-real input and a deliberate residue collision. Give a prime
length p <= 512 and integers 0 <= k < A <= p. Coordinates are in
exponent order starting at zero. Choose field "split" or "cyclotomic".

* Split words are arrays of p integers. Specify q, a prime no larger
  than 2147483647 with p dividing q-1, and optionally root, an element
  of order p. The tool prints the root used, which matters for the
  coefficient convention. Answers have coefficients in ascending
  degree order. If q is omitted the first such prime is used.
* For cyclotomic words the primitive root is formal. Each symbol
  is an integer array of length at most p giving coefficients in
  ascending powers of zeta. A positive common denominator is optional.
  Here q and root only select the auxiliary residue map. Output
  coefficients are arrays of length p-1, with a positive common
  denominator. In both modes hits are zero-based site indices.
* External callers can use the C++ solver for arbitrary distinct
  sites in a prime field. Each request has integers n k A q followed
  by the n sites and the n word symbols as canonical residues. Each
  response has six counters (answer count, nodes, balanced nodes,
  directions tried, unbalanced nodes, verifications), then one
  coefficient row per distinct answer. The implementation is intended
  for valid input. The memory bound does not predict feasible run time.

## 1. Track two orders

Write e=n-A. At all sites require Q(x)=w(x)B(x) and at guessed
errors additionally B(x)=0. Use order

    ord(Q,B) = max(deg Q-k, deg B),

with zero components ignored. A fit gives such a row of order e
on padding its error set to exactly e positions and taking B as the
monic product of the e linear factors and Q=fB. Conversely, a nonzero
row of order at most e whose denominator vanishes at e sites gives
a fit. Indeed B cannot vanish identically since k+e<n. The numerator
has the same e roots and the quotient is a polynomial of degree <=k.

Start the free polynomial module with rows (0,1),(1,0), of orders
0,-k. Maintain two generators whose shifted leading vectors
(coefficients at k+order and order, with negative indices zero)
are independent. To add one evaluation constraint, take a row of
smallest order among those of nonzero discrepancy. Subtract its
constant discrepancy multiple from the other row to clear that
discrepancy. Multiply the pivot by X-x. These generate the new module
since the coefficient of the pivot before multiplication must vanish
at x. The shifted leading vectors stay independent. At equal orders
the subtraction is an elementary operation, and otherwise the larger
order is unchanged. Hence the order of a combination is the maximum
of the shifted orders after adding the degrees of the multipliers.

There is always a pivot. For a new word constraint, the product
of the preceding site factors in the numerator alone suffices. For
a new guessed error, the product of the guessed factors in the
denominator works with an interpolated numerator satisfying all word
constraints. In particular neither denominator pair can vanish
simultaneously at any unguessed site. After l guesses the two
orders sum to n-k+l. Only denominators evaluated at all sites and,
during initialization, discrepancy vectors are needed.

* If both orders exceed e, discard the node. If only the short
  row of order a survives, every fit following this path has its
  full locator equal to that denominator times a polynomial of
  degree at most e-a. So the short denominator needs exactly a
  distinct site roots. This condition suffices too, since divisibility
  gives a quotient as above. The solver interpolates this quotient
  on k+1 nonroots and checks its agreements.
* Otherwise l <= l0=2e+k-n < e. When both orders equal e, bounded
  combinations have constant multipliers. At each remaining error z
  the multiplier pair is determined projectively by the two denominator
  evaluations u(z),v(z), as (v(z),-u(z)). Another site belongs to
  that locator exactly when its evaluation pair is proportional.
  This permits a scan for all e-l remaining roots, without branching
  to individual completions. The case l=e in this branch is unreachable
  under k<A. When e=0 a short row suffices if a fit exists.

## 2. Cyclic reduction

For e>0 list a padded error mask in any fixed cyclic ordering. On
prefixes of length j form n times the number of errors minus e j.
Start after a minimum of this walk. Since the walk ends at zero,
all rotated prefix sums are nonnegative. The j-th error, counting
errors from one and positions from zero, then occurs by

    d_j = floor((j-1)n/e).

Indeed use the walk just before that error. Conversely these deadlines
imply the nonnegative prefix condition. When n and e are coprime the
starting position is unique by reduction modulo n. The solver visits
all n rotations and the increasing error prefixes respecting the
deadlines. At a balanced node each possible next position through
its deadline is tried, then subsequent matching positions are taken
greedily. This never delays a required root. Every padded solution
is reached, and answers are deduplicated. The short-row exit can
return a valid fit even if its padding would miss a later deadline.

The final update is fused with the pencil scan when the sum will
be 2e and the pivot order is e-1. The other row has order e.
Only positions after the pivot through the deadline of the fourth
upcoming error (or last error if earlier) are first materialized.
If the next missing match is already overdue the scan can stop.
All outstanding entries are built before interpolation or comparison
outside this window. Small-modulus reduction uses floor(2^32/q)
for q<=32768. For 0<=v<2^32 the estimated quotient falls short by
at most one, so a single subtraction suffices. All reduced products
and adjusted differences in this path are below 2q^2. The other
path uses 64-bit unsigned products. Addition of two residues fits
32 unsigned bits throughout the accepted range.

For 0<=l0<e the number of possible balanced prefixes is at most
n times the number of increasing l0-tuples satisfying the deadlines.
Compute the number of tuples ending strictly before i by the recurrence

    R(0,i)=1,
    R(j,i)=sum_{0<=z<i, z<=d_j} R(j-1,z).

Use i=n for the count. Every partial prefix can be extended to the
last level by filling consecutive positions since d_j increases by
at least one. The number of nodes is thus at most
(l0+1)n R(l0,n). Each node requires polynomial work, with at most
n direction scans of length n and at most n quadratic interpolations.
At p=43,k=21,A=28 this gives 916674 possible balanced prefixes,
against binom(43,8) unrestricted 8-subsets. The search bound is
exponential for k near n/2 and A near 13n/20. For example when
e<=n/2, after fixing the first error at zero, position j>=2 can
independently be 2j-3 or 2j-2. This is a statement about the
prefix count, not a lower bound for every implementation.

## 3. Cyclotomic implementation

Use the support refinement of v4/support4.md. Here are the exact
arithmetic details for this implementation. Multiply the word by its
common denominator and by p^k. On a current subset of size >=A,
interpolate a degree <=k baseline on its first k+1 sites. For an
integer vector a of length p, subtracting its last entry from every
entry normalizes modulo 1+zeta+...+zeta^(p-1). Multiplication by
a root is cyclic shift. To divide p a by zeta^i-zeta^j solve

    c_(h+j-i)-c_h = p a_(h+j)-sum(a)

around the single cycle of indices h mod p, then normalize. The
right side sums to zero. This implements Newton divided differences
with p^j scaling in order j. Converting to the monomial basis at
scale p^k gives integral coefficients without an inversion oracle.

If the residual on the subset is zero the unique possible answer
there is this baseline. Otherwise lift a split residue root modulo
successive powers of q by the simple-root Newton correction until
the minimum valuation v of the residuals is detected. Termination
follows from injectivity of the field embedding into the q-adics.
Divide the residual by q^v and reduce. For any sought fit, the
scaled polynomial minus the baseline, divided by q^v, is integral
at this prime. Indeed interpolate it at k+1 of its hits with unit
Vandermonde determinant. Its residue therefore appears in the full
finite list. Recurse on the exact residue support of each answer.
Each support strictly shrinks, since the reduced word vanishes on
the first k+1 sites and is nonzero somewhere. At branching nodes
each child loses at least A-k sites because another child has at
least A hits and distinct polynomials agree at most k times. All
outputs are checked over the original field. The solver can recover
multiple fits even when their first reductions coincide.

## 4. Falsification and timings

The chirp examples set c=1+zeta, r=2A-p, k=(p-1)/2 and j=min(i,k-i).
Coefficient i of f is c times 3+j(k-j)+zeta^(j+2)+zeta^(-j-2).
Take g-f equal to

    c (X-1) (X+1)^(k-r-1) product_{s=-(r-1)/2}^{(r-1)/2}(X-zeta^s),

times q in the collision test. Both messages obey coefficient
reversal with conjugation up to theta=zeta^(-1), since the gap
contains two factors X-1 and inverse-paired roots. Take f on sites
0 through k and g on the rest. Each has A hits, and the word obeys
zeta^(ki) conjugate(w_i)=theta w_i at every site.

The tests enumerate all 3125 words at five sites over F_5 at four
thresholds, compare with independent subset interpolation on 960
additional inputs, and check every mask through length 14. The
recorded times in benchmark.csv are observations from one run of
the solver built with c++ -O3, measured by integer monotonic clock
after generating each word. Reproduce the workload with

    python3 -B live.py /tmp/primecycle5 --bench --extended

The exact counters and answers are checked separately from timings.

## 5. Three answers and a genuine residue branch

The agreement threshold alone gives no two-answer guarantee. At
p=43, k=21 let

    H=(1+zeta) product_{s=-10}^{10}(X-zeta^s).

On its 21 roots use word value zero. On positions 11 through 32
in increasing order, use H times the factors 0,1,173 on successive
groups of seven, then 2 on the last site. Thus 0,H,173H each have
28 hits. This is chirp-real with theta=-zeta^(-1), since the
unpaired root 1 contributes a minus sign. At q=173 the first and
third answers coincide, while the second remains distinct. The
first residue step has two answers. Its 35-site child has another
two after lifting by one digit. The solver verifies precisely the
three displayed polynomials. For a split example reduce H at the
same residue root, using multiplier 3 in place of 173. Again the
complete list consists of three messages with 28 hits each.
The run in triple5.py checks supports, coefficients and the
chirp identity. These instances are separate from benchmark.csv.
