# Arbitrary bounded-degree polynomial phases, including resonances

**Quantitative characteristic-zero theorem.** Use d circle coordinates
of the form

    theta(x) = gamma + sum_(l=1)^s a_l x^l / p   mod 1,

with arbitrary vectors a_l modulo p. Take d,s>=1. Give the rectangular
cells of a circle partition any labeling by three directions and blank,
using consistent half-open endpoints. Use at most b cuts in total, with
b an integer >=max(65536,d,s). Put z=d+s. The following explicit
sufficient cutoff is intentionally large.

    p >= 2^(2^(b^(10000 z)))   implies
    D/p > min(alpha/2, alpha-v) - 40/b.                         (8)

Here alpha and v are the global active fraction and largest active color
fraction, respectively. Common zeros are allowed. For fixed d,s and
bounded cut count this gives an inverse power 1/(10000 z) of
log_2 log_2 p in relative error by choosing the largest admissible b.
For quadratic phases use the much sharper quadratic4.md. All claims
here concern colorings of the exponents, not polynomial received words.

## Finite setup

Remove constant coordinates. If none remain, (8) is immediate.
Assume the reverse inequality. Use the graph and strips of descent.md
at rho=D/p, eta=1/b, with alpha as given. Set

    h=s+1,  J=b^(10d),  t=b^(100 z),  tau=1/t,  W=t,
    m=1+h(W+1),  B=128mb,  T=2^14 B m^2 b (64 h t^2)^2.

Starting at L_0=1, use the following data at every block, with l=L_(i-1).

    H_min = (2^30 h b B (l+2)(J+2) t^2)^4
    H_preceding = 20000 b (W+1) H_next,    R=20 H B t
    Rmax=max R,   F=Rmax^(10(s+1)),  L_i=l F^(6ds).

All ladder requirements follow as in profile.md. Use the rounded
strip weights there. In particular H_min>=t^12, Rmax>=t^12 and the
largest weight is <=t^(-8) by K_H(1)<=log(1+2H)/(3H).
For the first inequality use B>=t. Slightly weaker estimates suffice.

Here is a check of the size of this ladder. We have m,B<=t^2,
J<=t, T<=t^14 and Rmax<=(t l)^(100z), by direct substitution.
Thus L_i <= (t l)^(10^5 z^4) and
log_2 L_T <= (2 times 10^5 z^4)^T log_2 t.
Consequently log_2 log_2(L_T^4) <= t^16 < b^(10000z).
In particular p>=L_T^4. The theorem follows from (2) in descent.md
once **each** block has failure probability below eta/32.

## A model for each individual block

Write L=L_i. Take x uniform and u uniform nonzero in the exponent
field, independently. Use x+u a for a=0,...,L-1 as the empirical block.
At center a the coefficient state is given by the expansion

    theta(x+u(a+n)) = sum_(j=0)^s y_j(a) n^j    mod 1,
    y_j(a) = 1_(j=0) gamma +
             sum_(l>=max(j,1)) binom(l,j) a_l (x+ua)^(l-j) u^j / p.

All quantities before division by p are computed in the prime field.
The last coordinate vector y_s is fixed given u. For 0<=j<s let
Lambda_j be the saturation in Z^d of the integer vectors of sup norm
<F annihilating all a_l for l>j modulo p. Let S_j be the connected
subtorus they annihilate. Indeed all vectors of Lambda_j annihilate
those coefficients modulo p, since d! F^d < p and Cramer's rule
applies to a maximal independent set, as in quadratic4.md. The
saturation increases with j, so S_j decreases. Each coordinate of
Haar measure on S_0 is uniform on its circle since the coordinate
was nonconstant.

All states belong to the product of cosets

    (gamma + S_0) times product_(1<=j<s) (a_j u^j/p + S_j),

with the last vector y_s understood. Use independent Haar probabilities
on these cosets. Substitution n -> n+1 is an
invertible triangular affine map T0 of this space preserving that
measure. In fact all higher coefficient cosets lie in S_j when
viewed from coordinate j, and translation by minus one is the inverse.
The model letter is the color of y_0.

**Low frequencies.** For a character with vectors h_j of norm < F,
the empirical mean equals the model mean identically if every h_j is
in Lambda_j. Otherwise the latter mean is zero. Write

    P(X,U) = sum_(0<=j<l<=s) binom(l,j) (h_j . a_l) U^j X^(l-j).

The nonconstant-in-X part of the empirical phase is P(x+ua,u).
It is a nonzero polynomial by distinct bidegrees and p>s.
For distinct center indices the difference phase after translation
in x is P(X+delta U,U)-P(X,U), delta nonzero. If P has X-degree
m0>=2 its difference has X-degree m0-1 outside at most s exceptional
values of U, by its top coefficient. Apply the classical Weil
bound for complete additive sums of a polynomial of degree a
between 1 and p-1, namely absolute sum at most (a-1)sqrt(p).
If m0=1 the difference is a nonconstant polynomial of U alone
with zero constant term, so apply the same bound in U, removing
U=0. Thus in all cases the second moment of the empirical mean
is at most 1/L + 4s/sqrt(p) <= 2/L.

**Coupling.** Smooth both empirical and model phase distributions
on the ambient ds-dimensional torus by independent Fejer kernels
of order F. Parseval and Cauchy-Schwarz bound expected total variation
by sqrt(2 (2F)^(ds)/L) <= tau^4. Outside a set of blocks of probability
<=tau^2, the smoothed distributions couple to the same value except
for mass <=tau^2. Draw the unsmoothed variables conditionally,
retaining a uniform empirical index. Each noise vector exceeds
radius lambda=Rmax^(-2(s+1)) in sup norm with probability at most
ds/(F lambda) by the Fejer tail bound. Thus the coefficient vectors
differ by <=2 lambda except on probability <=2 tau^2.

For all offsets of size <=S=sum R simultaneously, the resulting
phase positions differ by at most 2(s+1)lambda (h Rmax)^s <= tau^4,
also excluding the 2S/L boundary fraction. At a prescribed offset
the model is Haar on gamma+S_0, so the union bound over cuts and
offsets costs <=2b(2S+1) times the actual phase error, which is
<=12 b h^(s+2) Rmax^(-s-1) <=tau^2 by substitution. This couples the empirical and model letters
on the full window with failure probability <= tau.

## Active masses and boundary slabs

Use the same coupling for the indicator of the union of the
b^(-4)-neighborhoods of the cuts (one slab in each corresponding
coordinate). The preceding boundary estimate applies to its at most
2b endpoints as well. The global empirical fraction of this union is
<=2b^(-3)+4 tau, by taking expectations of the single-center coupling,
including exceptional blocks. The model fraction is <=2b^(-3) directly.
Likewise the model active mass differs from alpha by <= 2 tau.

At a uniform empirical center consider the weighted active rate
and weighted boundary rate at the first two stages. Away from the
block ends one may use an ordinary affine window. More precisely
extend a+n to all integers before reducing it into the block.
For each fixed center, every two distinct offsets in this extended
window sample without replacement. The variance of a weighted
frequency is at most the maximum weight, hence <= tau^8.
The probability that any of the four weighted indicators differs
from its global mean times total weight by >tau is <=4 tau^6,
plus 2S/L for the cyclic convention. The frequency test of descent.md
also passes except on probability <=4/(L tau^2) by the same argument
for four indicators. Therefore, except on a set of blocks of total
probability <=5 tau (including the coupling exceptions), the frequency
test passes and the model orbital averages at the first two stages
satisfy

    active >= alpha - eta/100,   boundary <= eta/100

outside model probability <=4 tau. Indeed Markov bounds the conditional
bad empirical fraction by tau except on probability <=tau, and one
can transfer through the full-window coupling. The model tests can
be shifted by any integer because the model preserves Haar probability.

## Successive comparisons

Fix any such good block. Work with the shifted couplings, permitted
shift ranges and independent joinings of descent.md. This section
bounds failure probabilities under these joinings for **every** tested
choice of bits and deletions.

1. Given the same full model state, the first comparison succeeds
   with failure probability at most 2(h+3)tau+6 tau. Both endpoints
   track the same labels and active mass.
2. Remove the y_0 coordinate. Its conditional distribution given
   all remaining coordinates is uniform on its whole coset.
   A Haar shift on S_0 is a product of at most J shifts of sup norm
   <=b^(-4). Indeed a maximal separated set at radius b^(-4)/4
   has size at most (8b^4)^d by the ambient cube packing bound.
   Connect intersecting closed balls in S_0, whose union covers
   this connected space. Include the two endpoints. The number
   of steps is <=(8b^4)^d+1<=J. The shifts can be chosen measurably
   by first choices on a finite net. A small shift of y_0 persists
   unchanged at every offset. Thus actual common letters have weight
   >=alpha-eta on each edge except for probability <=2(h+3)tau+6 tau,
   using the orbital tests, endpoint survival and both couplings.
   The path union bound gives e_2 <= 10 J (h+3) tau for independent
   joining given the remaining state. This step uses only direct
   comparisons and works even if the strip vectors vanish.
3. Once y_0 is removed, the actual model letter conditional on
   the remaining state has a constant distribution. Activity
   in that distribution is >=alpha-2 tau. Remove y_1,...,y_(s-1)
   successively. At each step the current first coordinate is
   central in the triangular action. Use one Haar move on its
   subtorus, with no smallness restriction, and the representative
   comparison (3) of descent.md. The conditional common active
   weighted mass is >=(alpha-2 tau)(1-3 tau) everywhere.
   Thus (4) applies with f=0, giving

       e_(j+1) <= 100 b (e_j+(h+6)tau)     for j=2,...,s.

The final error is at most (200 b)^s 20 J (h+6) tau < eta^2.
This joining is independent uniform empirical sampling, so the
word passes the graph test. Each block therefore has failure
probability at most 5 tau < eta/32. The strip theorem proves (8).

The finite proof uses the Weil polynomial sum estimate, basic
torus Fourier analysis and the strip lemmas. It does not invoke a
quantitative inverse theorem or any compactness limit. In particular,
there is no hypothesis of independence among the polynomial phases.
The number of cuts and the phase degrees are real restrictions.
Arbitrary markings are covered only by the weaker profile.md bound.

## Replay boundary

jets4.py checks the triangular change of origin and the crucial
nonvanishing equivalence for the difference polynomial on 19,440
tests over all primes 7 through 307, including resonances. It also
tests the inadmissible degree p case X^p-X on six fields, which
shows why nonconstancy as a formal polynomial alone would not
justify the finite-field sum estimate. These are finite checks of
the algebra. The analytic and probabilistic inequalities are proved
in the text.
