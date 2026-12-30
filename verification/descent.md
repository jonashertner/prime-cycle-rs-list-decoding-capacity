# A strip comparison for arbitrary colorings

We give an RS-free finite graph test. For every fixed slack, all sufficiently long prime cycles admit
a ladder with low affine-window failure probability for every marking
in the corresponding density bin, with ladder choice allowed to
depend on the marking. See profile.md for exact quantifiers. The
parameters in the **finite implication** are explicit. The proof of
**eventual success** uses the strongly stationary structure theorem.
The resulting rate in profile.md is an elementary-evaluable decreasing
function with no estimate of its inverse in a standard growth scale.

Here p is prime, n sites in a cycle of length p have prescribed letters
from three distinct projective directions, and other letters are blank.
Write v for the largest color count. A pair of polynomials is nonzero
if at least one entry is nonzero. At a prescribed position the vector
must belong to that line. Common zeros are allowed. Put D equal to the
inclusive degree cap and work in characteristic zero.

## The finite obstruction

Let eta be the reciprocal of an integer b >= 100. Fix fractions alpha
and rho satisfying

    0 <= rho,    2 rho + 20 eta <= alpha <= 1.

Use any ladder in Lemma 2 of harmonic4.md with h strip heights, the
same J at all heights, (h+3) tau <= eta/100 and m=1+h(W+1) measures,
where W=ceil(1/tau). Within
each block list heights from largest to smallest, requiring

    eta H_preceding >= 20000 (W+1) H_next.

At each stage require heights to increase across successive blocks.

At a fixed stage the offsets are 1 <= |n| <= R. Use rational weights
w_n between 0 and K_H(|n|+1), with total rounding loss <= tau.
Their sum is <= 1. We also require sum w_n >= 1-3 tau, easily
obtained by the size conditions and the integral comparison in Lemma 2.

Here is a test entirely on a word of length L, with indices read
cyclically inside this word. The word fails if its active fraction
minus its largest active color fraction is < rho+5 eta. Otherwise
consider every deletion of <= (h+3) tau L centers and every assignment of
one bit per center per stage, including deleted centers. Write I for
the surviving centers. At stage j let b_j(x) denote the bit, and c_j
its average on **all** L centers. Only test assignments satisfying

    |sum_n w_n b_j(x+n) - c_j| <= 3 tau      for every x in I.     (1)

Start with equality on all centers as the relation. At stage j,
for each surviving pair x,y and each offset n put r=x+n, s=y+n.
Start the score at b_j(r)+b_j(s). Raise it to at least 1 if
r,s have the same active letter. Independently of this test, use
the higher score b_j(r)+b_j(s)+1 if in the preceding relation, r is related to r' and s to s', where
  r',s' survive and have zero bits at this stage and the same active letter.

Join x and y by an edge if the weighted sum of scores is >= alpha-eta.
Take pairs connected by paths of length <= J in these edges on I and
adjoin the previous relation. Retain equality everywhere. We do not
iterate transitive closure within the stage. The word passes if, for
every tested assignment, the final relation misses at most eta^2 L^2
ordered pairs. Denote the failure event by FAIL.

**Strip theorem.** If a degree-D pair exists with D/p <= rho,
on the actual cyclic marking, then for at least one block length on
the ladder

    Pr[FAIL] >= eta/32.                                          (2)

Here sample the block by a uniform affine map from consecutive indices
to the exponent field, using nonzero slope. There are no hypotheses
on word statistics. For one prescribed order the same result holds
with uniform translations alone.

### Proof

Use rational target lines by a constant change of basis. Feasibility
descends by rank to the cyclotomic field. At dilation a apply the
automorphism sending the primitive root to its power inverse to a,
so the new order again has a degree-D pair. Change the lines to the
symmetric slopes of harmonic4.md. Draw the dilation first, then apply
Lemma 2 to the corresponding vector U and the uniform origin.

For a position i normalize U on the radius 1/8 disk about i by
dividing by the exponential of an analytic function with real part
the harmonic extension of the boundary log norm, as for a strip.
Write V_i for the resulting analytic vector in local coordinates.
Its norm is at most one. The scalar multiplying the vector on passing
from this normalization to a height-H strip has modulus at most one
on the disk, by the harmonic majorant comparison. Common boundary
zeros are treated by factoring out the gcd or taking integrable
boundary limits. Use the bit

    b_j(i) = 1 if ||V_i(0)|| <= exp(-2000 (a_j+1) H_j), else 0.

Include the counting measures for thresholds exp(-2000 a H_j),
a=1,...,W+1, all monotone across blocks, alongside the scalar roots.
After the block is chosen, select a_j in 1,...,W at each stage so
at most tau L sites have disk norm strictly above the bit threshold
and <= exp(-2000 a_j H_j). Such a gap exists by disjointness. On the event in Lemma 2 delete the
exceptional centers and centers within the maximum offset radius of
a block boundary. Also delete the union of the h transition sets. This costs <= (h+3) tau L and gives (1) after rounding.

We prove by induction that a related pair at stage j satisfies the
disk closeness (2) of Lemma 1 at height H_j. This holds trivially for
equality and persists for old pairs. For an edge, each bit one
gives a tiny normalized column at its offset. If both are one the
derivative of the determinant is tiny too, by Cauchy's estimate on
the strip vectors. True common letters give a zero. For the higher score compare r to r' on their normalized disks. The determinant has
modulus <= 1 and is <= exp(-eta H_preceding) on at least 3/4 of the
disk by induction. Its value at zero is <= exp(-15000 (W+1) H_j) by the
subharmonic mean inequality for its log. This holds also for s,s'.
At the first stage only equality is used. The two representatives
are on the same line with norms above exp(-2000 a_j H_j), so the components
of the original two disk vectors normal to the line have norm at most
exp(-13000 H_j). For the higher multiplicity test this comparison
also gives a first derivative bound. At every point of distance
<= 1/64 from zero apply the log mean inequality on a radius 1/10
disk inside the comparison disk. Over half this smaller disk has
the preceding closeness. Thus the normalized disk determinant and
its first derivative at zero are bounded by 64 exp(-10000 (W+1) H_j).
The same bounds apply with the original vector normalized on
the strip and its representative on the disk, by applying Cauchy after multiplying by the bounded strip-to-disk
scalar on the disk of radius 1/64. For an original bit one, differentiation of
the latter determinant bounds the component of the original strip
derivative normal to the representative line by

    64 exp(-8000 H_j) + 8 exp(-2000 (a_j+1) H_j) exp(2000 a_j H_j).

Thus for a bit one the strip derivative is also nearly on the
line, with normal component <= exp(-1500 H_j). If exactly one bit
is one this bounds the first derivative of the cross determinant
by exp(-1000 H_j) by the product rule. With two bits one the
second derivative is equally small, since the terms with a
second derivative also include a tiny undifferentiated vector
and the middle term uses the two almost parallel derivatives.
Cauchy bounds the first two strip derivatives by 1 and 2.
These estimates use only surviving representatives. No estimate
on derivatives of a canceled ratio is needed.
The first hypothesis of Lemma 1 now applies, proving the induction.
The same lemma excludes differently colored retained endpoints for
every newly related pair.

At most (rho+eta/8)L more centers are unretained by scalar roots.
If the word has passed its frequency test, after all deletions
the active count minus the largest active color count still exceeds
eta L. Each retained active center has more than eta L conflicting
retained active centers. This gives more than eta^2 L^2 missing
ordered pairs, proving (2).

## Why long blocks become connected

The following is the main reason to include the auxiliary bits.
A changed site can be compared through two representatives on the
same active line. When a representative is too small to identify
its line, charge one unit to its bit. The same bit on an original
endpoint **earns** a unit, and two such bits earn two units.
Smoothing (1) cancels these charges under conditional resampling.
A test with just binary agreement of the original letters would
lose this cancellation.

We detail the proof to specify the quantifiers in the limiting step.
Consider an ergodic law of a four-letter process X realized on a
product of an independent two-sided iid process and an ergodic
totally ergodic inverse limit of nilsystems. Let its active frequency
be >= alpha and its active frequency minus largest active letter
frequency be >= rho+10 eta. Use a sequence of ladders with

    h=J tending to infinity, h tau tending to zero,
    minimum H tending to infinity.

Within each ladder, L can be chosen as large as desired **after**
fixing that block's radii. We show that for all sufficiently late
ladders, for any stage heights satisfying these lower bounds in a
block, the limsup as L tends to infinity of its failure probability
is zero. More precisely the conclusion depends only on a lower
bound on h,J, an upper bound on (h+3) tau and a lower bound on minimum H,
all allowed to depend on this one ergodic law and eta.

Use a coupling between a uniform cyclic center x and a sample from
the ergodic model, matching their letters on offsets through
S=sum R_j, with mismatch probability at most tau. For fixed radii
the empirical frequencies in a typical length-L block converge to
the model frequencies by the ergodic theorem, and at most 2S/L of
the windows cross a boundary. Thus this coupling exists with
probability tending to one by ordinary matching of word masses.
The block frequency test also passes then. Allow shifting both
sides of this coupling by t, |t|<=S, even though the original
coupling need not be equivariant. In every shifted coupling the
empirical center is still uniform and the model sample still has
its original law. At stage j prove the assertion for all shifts
with |t| <= sum of radii **after** j. This reserves all offsets
needed for the preceding assertion, without a union bound on S.

Approximate the model's letter with error < eta/1000 by a function
of a finite-stage nilsystem Z and an iid block [-l,l]. This follows
from generation by the increasing factors. Z can be trivial. For
the error indicator the weighted average along a model orbit is
< eta/500 with probability tending to one uniformly as H increases.
For the true active indicator the average is >= alpha-eta/100 with
the same guarantee. Indeed the original decreasing weights on each
side have largest entry tending to zero and joint mass tending to one.
Summation by parts and the two-sided ergodic theorem apply. The
rational rounding changes the answer by at most tau. All probability
limits below are uniform for arbitrary admissible bits and deletions.

### First step, resampling the independent coordinates

Join two copies independently conditional on the same Z point.
Their empirical centers are related after the first stage except
with probability tending to zero as tau tends to zero and minimum H
grows. To prove this take a fixed integer J0 with
(2l+1)/J0 < eta/1000. Change one residue class modulo J0 of the
entire iid process at each step to the second copy. At intermediate
nodes sample the remaining model variables and empirical center by
their conditional laws. Every node has its correct single marginal,
so the costs of a deleted center and of a failed coupling are each
at most (h+3) tau. The approximation errors and active frequencies obey
the preceding bounds. On each edge the weight of offsets affected
by the new iid coordinates is <= eta/500 for large H. In fact
sums on any fixed periodic set converge to its density by the
same decreasing-weight argument. Thus true common letters already
give the desired edge with probability tending to one. There are
only J0 moves, eventually <= J.

### Removing a central action

Suppose at some stage relatedness fails with probability at most e
under independent joining given the common factor Z' of Z, for all
permitted shifts. Here Z' is a compact homogeneous quotient on which
the model shift acts by T. Assume the next quotient divides out the
orbits of a connected group of translations central in this action,
taking closures. We explain how to obtain the same conclusion with
a vanishing error on this quotient.

Denote by P(z) the four probabilities of the **actual** model
letter conditional on z in Z'. Choose a small identity neighborhood
in the central group as follows. Approximate P in mean total
variation to < eta/10000 by a continuous simplex-valued map P0.
One may approximate coordinates then project onto the simplex.
Require ||P0(z)-P0(uz)||_TV <= eta/100 everywhere for the moves.
The error function ||P-P0||_TV has weighted orbital average
< eta/1000 with probability tending to one at each endpoint by
ergodicity. 

Fix one such move. Take z Haar and z'=uz. Draw full endpoints
independently conditional on z,z' in the shifted coupling. For
each offset n, the lower states there are T^n z and u T^n z.
Introduce two representative centers at this offset by the shifted
coupling at t+n, coupling their model letters maximally given these
states. Having drawn those letters, draw the rest by disintegration.
Choose the representatives independently of the original endpoints
given z,z'. No simultaneous trajectory coupling of the representatives
at different n is needed. The original center shifted by n and its
representative are conditionally independent given their common
lower state, with the correct marginals. Thus each side has
unconditional previous-relation failure probability <= e. Each
representative center's actual letter differs from its model letter
with unconditional probability <= tau.

Write B,B' for the original bits at the two offset centers,
C,C' for the representatives' bits, M for the indicator of an active
common model letter on the representatives, and E for the number
of failed prior relations, deleted representatives and mismatched
representative couplings. There is an elementary lower bound

    score >= B+B' + M - C-C' - E.                               (3)

Indeed a positive bonus requires M=1 and C=C'=E=0. This is exactly
why the third unit of multiplicity in harmonic4.md is useful.

Condition on z,z' and the two original endpoints, then average over
the representatives and sum with weights w_n. Except with probability
at most 2(h+3)tau the original bit totals differ from c_j by <=3 tau
each, by (1). Each conditional expected representative bit total
differs from c_j in L1 by at most (h+6)tau. Indeed T^n is invertible
on Z', so conditioning on the offset state is equivalent to conditioning
on the original state. These sums are precisely the conditional
expectations of the original totals on the respective sides. The
weighted conditional expectation of E has mean <= 2e+2(h+4)tau.
All weights have sum <=1. Finally, conditional expectation of M at n
is at least the conditional active probability at T^n z minus the
total variation distance from P(T^n z) to P(T^n z'). The corresponding
weighted sum is >= alpha-eta/20 with probability tending to one,
by the continuous approximation and the ergodic theorem. For example
it suffices that the conditional active average is >= alpha-eta/100
and both approximation errors are <= eta/1000.

For an explicit loss estimate put d=(h+3)tau and let f bound the
probability of failure of **each** of the last three orbital tests.
Outside probability <=

    2d + 3f + (4/eta) [ 2(h+6)tau + 2e + 2(h+4)tau ],            (4)

the sum of the absolute representative bit errors and the conditional
error total from E is <= eta/4, and the other tests hold. Here we
used Markov. Then (3) gives a true edge. The argument charges bit
costs on the two actual endpoints exactly once. Conditional expected
scores can be used because the edge score is a deterministic maximum.

### Termination of the comparison

For completeness we specify the successive quotients. Write the
finite-stage nilsystem as G/Gamma with T a translation. The connected
identity group G0 is transitive since its orbits are open, give
a finite permuted partition, and T is totally ergodic. Take
G_{i+1}=[G,G_i], generated by commutators. These subgroups are
connected by continuity of each commutator in its second argument.
Nilpotence makes the last group trivial. Starting from this end,
on the quotient already obtained G_i acts centrally, commuting
with G and T. Take the compact closure of its action, then pass
to the orbit quotient. To justify compactness, central maps are
equicontinuous on a compact transitive space. Otherwise pass to
two converging points with the same limit, write the second as a
translate of the first by elements tending to identity (the orbit
map is open), and commute the central maps through these elements.
The inverses have the same property. The limit maps therefore
form a compact group of homeomorphisms. The orbit map is open here
also after each quotient by composition of open quotient maps.
The compact group is connected and preserves the measure.

Every move in this compact group is a product of a bounded number
of the small moves above. Indeed powers of a symmetric open identity
neighborhood cover a connected group and compactness gives a finite
bound. The products can be chosen measurably by a finite cover by
translates of the neighborhood with fixed decompositions of their
centers. Independent joining over the orbit quotient amounts to
applying a Haar move to the first state, since Haar measure gives
the conditional orbit law by invariance. Draw this move independently
and use the small moves in sequence. Conditional on the move each
intermediate state is still Haar distributed. Sample endpoints and
intermediates independently given their states. The union bound
applied to (4) suffices once J exceeds the path bound. This proves
the inductive assertion. At the final stage the quotient is trivial
and the joining samples two independent uniform empirical centers.

All move counts and the number of required stages are fixed for
the chosen ergodic model and eta. Once J and h are large enough,
therefore, for sufficiently small h tau and sufficiently large minimum
H the final ordered failure probability is <= eta^2. Extra stages
can only add pairs. This proves the claimed long-block assertion.

## Inputs and limitations

The use of Z concerns the **letter process alone**. The auxiliary
bits, the deleted set and their origins can be adversarial functions
of the entire empirical word. The proof avoids any independence
assumption on them. For estimates with prescribed models one may
insert measured orbital errors into (4) and sum over a known number
of moves. The general use in profile.md obtains no uniform numerical
bound for the nilpotency class or the orbital convergence times.
