# Decoding chirp-real and split inputs using one residue field

**Unconditional recovery.** For p prime, 1<=k<p/2 and any received
word, the following tests each suffice to recover the whole list on
the p-cycle over Q(zeta_p), deterministically in polynomial bit time
including the input length. In particular arbitrary chirp-real words
with zeta_p^(ki) conjugate(w_i)=theta w_i are allowed, even if theta
is unknown.

| Test | m | jet order r | derivative weight cap c | total jet cap b |
|---|---:|---:|---:|---:|
| 3A>=2p | 128 | 8 | 151 | 167 |
| 80A>=53p | 80 | 20 | 165 | 103 |
| 20A>=13p | 240 | 32 | 800 | 300 |

The same tests work over any finite field containing the sites with
characteristic ell>max(k,b). Using support4.md, the finite-field algorithm is deterministic
in polynomial bit time even for large characteristic in the
representation of v3/decoder.md. The simpler root-splitting
implementation in v3 uses randomness at large characteristic. In particular
they cover **all** split prime fields ell=1 mod p. If ell<=b,
then p<b<=300, so direct enumeration of the (k+1)-subsets of sites
costs a bounded number of interpolations and handles this finite case.
For the last test at k=(p-1)/2 and p>=31, ceil(13p/20)^2<kp since
31p^2-720p-400>0. The constants are enormous. The results concern
polynomial complexity, without any assertion of practical runtime or
a two-answer bound at these thresholds.

## An explicit count with simultaneous order and weight caps

Write n for the number of sites of the current finite-field problem,
n<=p. Use Hasse jets Z_j=f^[j] of orders 0 through r. If k<r, one
can enumerate all (k+1)-site interpolants in polynomial time because
r is fixed. Otherwise choose columns

    X^a prod_{j=0}^r Z_j^(i_j),
    d=sum i_j<=b,   w=sum j i_j<=c,   0<=a<mA-kd+w.

For every received pair (x,v) impose vanishing modulo t^m after setting
X=x+t and

    Z_0 = v + sum_{j=1}^r (-1)^(j+1) t^j Z_j + t^(r+1) U.

These are linear homogeneous conditions. Hasse Taylor expansion back
from x+t to x justifies this identity with a polynomial U at a hit.
Thus the weighted degree below mA and multiplicity m at A hits force
the differential equation on every fit.

Let V(d,h) count tuples of total d and w<=h, zero for h<0. The global
column lower bound is mAC-kB with

    C=sum_{d=0}^b V(d,c),       B=sum_{d=0}^b d V(d,c).

A per-site rank upper bound is

    R=sum_{d=0}^b sum_{l=d-min(c,rd)}^(m-1)
       min(V(d,c)-V(d,d-l-1), V(d,m-l-1)).                    (1)

Indeed, expand X and Z_0 around x and v before the substitution,
allowing all nonnegative t powers. This enlarges the span and leaves
the same two jet caps because translating Z_0 never increases w.
For a translated column t^a with jet data d,w, put l=a+d-w.
Every output monomial has the same total d in the r+1 variables
Z_1,...,Z_r,U. Assign these weights 0,1,...,r, respectively.
For output weight w' the t exponent is precisely l+w'. This follows
term by term since each original factor Z_j for j>=1 contributes
j-1 to output weight and zero t powers. There are V(d,m-l-1)
potential output monomials. At fixed d,l each input tuple specifies
a unique a, requiring w>=d-l. This gives the first bound in (1).
Using the smaller count needs no assumption of independence.

The exact ledger is

| r | C | B | R |
|---|---:|---:|---:|
| 8 | 49836075555 | 5288622894619 | 1604961860790 |
| 20 | 26786249507702 | 1816611085846443 | 510793690806899 |
| 32 | 13120213552540141488365781921 | 2670397882676969932297096315074 | 704228137534119268524201050615 |

The script computes V by adjoining each variable of weight j with
unbounded powers using increasing total degree. Cumulative summation
gives the weight cap. At each listed agreement ratio a, check
2mCa>2R+B. Then mAC-kB>nR even after restricting to n<=p sites with
the same A. The Taylor recovery and projection argument of
v3/decoder.md, Sections 2 and 3 applies directly. In particular
agreement cuts the seed variety to a finite set, and layers where the
top partial vanishes identically are handled by descent. No involution
of the field, or linear independence of a word and its reversal, enters
the count.

## One-prime lifting with support refinement

This also gives a general transfer for any finite-field list algorithm
that handles arbitrary restrictions to n sites with A<=n<=p in
polynomial time, at a fixed gap A-k>=gamma p>0. Assume A>=k+2.
If A=k+1 instead, the fixed gap bounds p and direct enumeration works.

Clear the common denominator of the cyclotomic word, scaling messages
too. Fix **one** rational prime ell>max(p,b), for example one found
by trial division up to twice that maximum by Bertrand's theorem.
Choose a residue place above it. The reduced roots are distinct, so
all site Vandermondes are units locally. The residue field is a finite
extension of degree at most p-1. One can use any irreducible factor
of Phi_p modulo ell as in v3/decoder.md, Section 4.

At a node S of size at least A, use the original word on S. Let f_0
be its interpolant on the first k+1 positions, V their Vandermonde and

    e_i = V (w_i - f_0(x_i))     (i in S).

These are integral augmented determinants. If they are all zero,
output f_0 since it is the only possible fit on S. Otherwise take
v=min ord_ell(e_i) at the selected place and decode the reduced word

    e_i / ell^v mod ell.

Use the actual reduced hit set of each answer as a child. Remove
duplicate final outputs. A desired fit f survives because
V(f-f_0) takes values divisible by ell^v on at least k+1 hits.
Interpolation through those sites shows coefficient divisibility in
the local ring. Reducing after division gives a child containing
every current hit of f.

Each child is a strict subset. The normalized word vanishes on the
first k+1 sites but is nonzero somewhere. Hence no degree-k message
can hit all of it. Moreover two different children meet in at most
k sites by polynomial separation. Whenever a node branches, **every**
child loses at least A-k positions because a sibling has size at least
A. The depth is at most p-A, and each path branches at most

    floor((p-A)/(A-k))

times. With a polynomial list bound P>=1 at each finite call the tree
therefore has at most (p-A+1) P^floor((p-A)/(A-k)) nodes. The three
ratios give at most two branching levels each. Indeed p-A<=7p/20
and A-k>3p/20.

For the precision bound, each nonzero determinant e_i has absolute
norm at most ((k+2)! p 2^B0)^(p-1) if the cleared power-basis
coefficients are bounded by 2^B0. This follows by expansion in
each complex embedding. Since the norm is divisible by ell^v,
polynomially many residue digits suffice. The prime is unramified
as ell differs from p. Concretely, work modulo increasing powers
of ell in the extension defined by any monic lift of the chosen
irreducible factor. Hensel lift the residue root of X^p-1 there
using its invertible derivative. This realizes the chosen unramified
completion to that precision. Determinant evaluation, exact zero
testing in the power basis and interpolation are polynomial bit
operations. Every node starts with the original word, so there is
no recursive denominator growth.

## Finite tests and formal coverage

The executable uses the smaller first-order interpolation and recovery
routines from the pinned archive. On H_13 take k=2,A=5, ell=53, z=zeta_13,
and multiply every polynomial evaluation by 1+z. Use the palindromic
coefficient lists (3,7,3) on indices 0 through 5, (109,166,109) on
6 through 11 and (5,2,5) at 12. This is chirp-real with theta=z^(-1).
The first two polynomials coincide after reduction. The initial
normalized query has one answer with 12 hits. The next node has
valuation one and separates both original answers, six hits apiece.
The script checks each modular list against all 53^3 polynomials.
On H_17 in F_103, k=3 and A=7, it recovers (2,9,3,1) and (7,6,4,5)
and independently compares every four-site interpolant. Both tests
have A^2<kp. The large-order matrices are counted only.

The Lean file checks the three arithmetic comparisons on the displayed
counts and a finite chirp symmetry and collision check. The interpolation,
recovery and complexity proofs are mathematical arguments outside Lean.

## Contact and anchor count for all orders

The H43 anchor argument has a general version. If the highest
active index drops from r to s<r, set Z_(s+1) to the signed free
variable giving the desired term t^(s+1)U, and set all higher
jets and the old remainder to zero. Thus contact width w persists at
the new order. For s>=1 differentiating the substitution in U gives
ord(P_0)>=w-s-1, where P_0 denotes the substituted partial with
respect to the value. Differentiation in Z_s then gives
ord(P_s)>=w-1. For s=0 the substitution is v+tU and the same bound
follows immediately. The order here is in the full polynomial ring
after substitution at each received site.

Consequently at step j>=1 the chosen partial has weight
W <= mA-1-j(k-r) and width >=max(0,m-j). At a fit where its value
is a nonzero polynomial, at least A max(0,m-j) roots counted with
multiplicity have already been used by the hits. Hence it suffices
to try max(0,W+1-A max(0,m-j)) anchors off the domain, always at
most m(A-k+r), using k>=r. An auxiliary extension is permitted.
This includes arbitrary singular branches by the partial descent
in v3. The direct verifier in H43.cpp uses exactly this saving at
order one.
