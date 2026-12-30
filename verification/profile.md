# A finite error function for arbitrary colorings

**Result in characteristic zero.** Write p for the prime cycle length,
n for the number of active letters, v for the largest active color count.
With the nonzero-pair convention in descent.md, we obtain

    D > min(n/2, n-v) - 40p/B(p).                               (5)

The integer B(p) below uses bounded loops on words of length <= p,
rational probabilities and graph distances. It is nondecreasing and
tends to infinity. For full colorings in which all three differences
are nonzero, D/p > 1/2 - 40/B(p). For three distinct degree-at-most-k
fits on a common word each with at least A hits,

    3A < p + 2k + 80p/B(p).                                    (6)

These formulas give an explicit finite function in the sense of a
bounded algorithm. They provide **no closed decay order**, for example
no inverse power of log log p, nor a practical cutoff. In fact
the parameters below make B(p)=1 throughout the tested prime range.
An unbounded terminating cutoff search for all fixed list sizes was
already available in v2. The new content here is the strip proof
and its finite graph test, independent of any operator-valued
projections. This note treats the three-direction problem only.

## Algorithm

For 100 <= b <= N, take eta=1/b. Test all multiples alpha,rho of eta
with rho>=0, 2rho+20eta<=alpha<=1. For each such bin use the following
finite set of laws on length-N words in the alphabet 0,1,2,blank.
Masses are multiples of 1/(N^2 4^N). Require the following.

1. Every affine subword of length j in the window (integer start >=0,
   positive integer step, last index < N, step one suffices when j=1) has law within 2/N^2 in
   total variation of the j-prefix law. Total variation is half the
   sum of absolute mass differences.
2. For each prefix length j=1,...,N and each of the four tests below,
   the expectation of the positive part of target minus empirical
   frequency is <= 1/floor(sqrt(j)) + 1/N^2. For the active indicator
   use target alpha. For each indicator of activity with one specified
   color excluded use target rho+10eta.

For each law require the existence of a ladder with the following
data. Take h=J between 1 and N, t=100 b (h+3)^2, tau=1/t, W=t,
m=1+h(W+1), B0=128mb. Take L_0=1 and

    T=2^14 B0 m^2 b (64 h t^2)^2.

A ladder with T>N is unavailable. For each block i=1,...,T use
l=L_(i-1). Its smallest height is

    H_min = (2^30 h b B0 (l+2) (J+2) t^2)^4.

Heights grow backwards within a block by factor 20000 b (W+1).
For each height H take R=20 H B0 t. Choose L_i any multiple of l
with 16 t max R <= L_i <= N. This meets all the conditions of
harmonic4.md and descent.md. For example log(128 H^2 J)<=sqrt(H)
follows from J<=H and H>=2^32, and 8t B0(4l+8)<=sqrt(H).
At a fixed stage the heights strictly increase from block to block.

At each stage allow **all** nonnegative symmetric weights, decreasing
(non-strictly) with absolute offset on 1,...,R, with denominator
2 R t, total mass in [1-3 tau,1] and largest entry <= tau. For each
choice of block i and of these weights in that block require

    Pr[the L_i prefix fails the graph test] < eta/32 - 1/N^2.    (7)

The graph is exactly the one in descent.md with those weights.
This is a maximum of probabilities, not the probability of a union.
The analytic weights rounded down to that grid belong to this menu.
Indeed K_H(1)<=tau by the displayed height bound. The sum before
rounding is at least 2 times the integral from 2 to R+2, which
is >=1-2 tau by the estimates in Lemma 2. The total rounding loss
is <=tau. Thus no transcendental comparison is needed in the algorithm.

Say b passes at N if these requirements hold in every bin for every
admissible law. Define

    B(p) = max({1} union { b : some N<=p passes b }).

For example, the laws can be enumerated by at most
(N^2 4^N+1)^(4^N) arrays. There are at most N choices for h and
N^N length strings, all radii <=N on available ladders, and
(2Nt+1)^(N^2) weight strings per block suffice. Bits and deletions
take at most 2^(N(N+1)) choices. Pair distances use Boolean matrix
products, and integer weights can be combined by cross multiplication.
Heights can be capped as soon as they exceed N. This gives a bound
of 2^(2^O(N)) bit operations with no convergence oracle. One may
also replace the outer N<=p by any increasing unbounded cutoff <=p
at the cost of a weaker answer.

## Finite implication

Assume (5) fails for a passed b and N<=p. Round alpha down from n/p
and rho up from D/p to the stated grid. Then alpha-2rho>=77 eta,
and (n-v)/p >= rho+39 eta. Sample N consecutive letters by a uniform
affine progression with nonzero step modulo p. All its tested
subwords of the same length have exactly the same law, since a step
used for two or more letters is <p. Each tested frequency has variance
at most 1/(4j), by sampling without replacement in pairs. Hence its
expected deficit is at most 1/(2 sqrt(j)). Round masses down and
redistribute the missing quanta to get a law on the grid within
1/N^2 in total variation. This law passes both admission tests.
The ladder furnished by (7), with the analytic weights rounded down,
has true failure probability <eta/32 at every block, contradicting
(2) in descent.md. The case B(p)=1 is trivial.

For (6), subtract one polynomial from the other two. On the c sites
where all three agree with the word factor out their common vanishing
product. On the n sites with exactly two hits there is a prescribed
direction. Here D=k-c and v<=D by root counting. Inequality (5)
implies n-2D<80p/B(p), since otherwise both arguments of the minimum
are at least D+40p/B(p). Total hits are at most p+n+2c, giving (6).
The full-coloring assertion uses the same v<=D argument.

## Why the function diverges

Fix b. Suppose arbitrarily large N fail. Pass to one bin and a
subsequence of failing laws whose finite prefix marginals converge
simultaneously. Stationarity and invariance under each positive
integer dilation hold exactly in the limit by admission test 1.
The consistent marginals give the two-sided strongly stationary law
by shifting indices into a prefix. Test 2 and the pointwise ergodic
theorem give the frequency inequalities of descent.md on almost
every ergodic component, since each limiting positive deficit has
mean zero. By Frantzikinakis, *Structure of strongly stationary
systems*, Theorem 6.6 in arXiv:math/0403453v1, almost every such
component has the product representation used there. Strong
stationarity is only invoked on the mixture.

Here are details of the order of limits. Fix h. For an integer l>=1
the rule for one block determines its radii. On each ergodic component
take the maximum over the finite weight menu of the limsup failure
probability as L tends to infinity through multiples of l. Take the
supremum of this number over all l>=1. The resulting function is
measurable on components since all the operations are countable
and failures are finite cylinder events. It tends to zero almost
everywhere as h tends to infinity by the long-block proof of
descent.md. That proof applies without change to the menu, since
the weights are symmetric, monotone with largest atom tending to
zero, and have mass tending to one. For each component the number
of central steps and moves eventually fits, uniformly in l. The
empirical word coupling only takes L to infinity after fixing l
and h, so no uniform mixing estimate is being invoked.

Choose a single h with integral of this supremum <eta/128 by
dominated convergence. Starting with l=1, use reverse Fatou for
bounded probabilities and finiteness of the menu to choose a
sufficiently large multiple L for which each failure probability
in the mixture is <eta/64. Continue through the fixed finite T
blocks. This gives a fixed ladder with finitely many cylinder tests.
By convergence of the failing laws every one of its tests satisfies
(7) for all sufficiently large N in the subsequence. This is
impossible. Thus every fixed b eventually passes. No bound on the
nilpotency class or on the Birkhoff convergence times has been
extracted.

## Replay

profile4.py includes the full bounded enumeration. A shortcut when the
smallest T already exceeds N uses a nonempty bin. Take alpha=1, rho=0
and fair iid letters 0 and 1. This is on-grid and satisfies the
frequency tests by variance since all targets are below the respective
means or equal to them. Thus a missing ladder genuinely prevents a pass.
The program verifies B(5000)=1, tests rounded affine laws, checks
the score inequality and exercises the graph at reduced scales.
A full successful positive-slack enumeration is beyond feasible
resources. Descent.lean verifies the natural-number bonus inequality
and its weighted summation for arbitrary finite lists of offers of
one extra unit, as well as the two-branch arithmetic in chirp.md.
