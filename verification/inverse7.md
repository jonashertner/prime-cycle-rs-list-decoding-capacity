# Dependence on the order in the real cyclic inverse theorem

**Status and scope.** This is a proposed paper proof requiring
independent review, especially of the inverse-theorem repairs and
the explicit growth accounting. It uses the constructions in
Freddie Manners, [Quantitative bounds in the inverse theorem over
cyclic groups, arXiv:1811.00718v2](https://arxiv.org/abs/1811.00718v2),
denoted by M below. It is a growth extraction, with corrections,
and needs the cited mathematical results. It is not a machine proof
of M. I only address jointly primitive-recursive growth. In particular
I do not claim M's much better fixed-order bounds for these variants.
The extension in section 4 below matters even in degree three.

**Claim.** There is one primitive-recursive (PR) bound in the two
integers s>=1 and Y>=2 for the following quantities simultaneously.
For H=Z/p, p prime exceeding that bound, let f be real, 1-bounded,
with U^(s+1) norm at least 1/Y. There is a 1-bounded nilsequence
on H of degree s as in M Definition 1.1.1, with dimension, structural
complexity, Lipschitz constant, and reciprocal absolute correlation
all at most that bound. The prime lower threshold is included.
The proposed explicit bound is F_1000(max(65536,s,Y)), in the
notation of rate7.md, with its ledger in section 6.

PR here means built by composition and primitive recursion starting
from zero, successor and projections. Upper bounds for fractions
used as positive thresholds always refer to their reciprocals.
Use dyadic lower roundings when necessary. Taking a sufficiently
small z to make C z^(1/B) <= η costs at most 2(1+C/η)^B in this
convention. Finite sums, powers, factorials and iteration of a
*fixed* PR update a PR number of times are permitted. To bound
a recursion with two sequential children per vertex of depth d,
use the monotone majorant of a local update 2^(d+2) times, counting
entry and return. Parallel children with uniform input bounds count
as one child, with a separate charge for combining their outputs.
All references to M are to this specific version. We detail the
local updates below since fixed-s big-O estimates alone would not
imply the claim.

## 1. Cube systems to hierarchies

Recall the definitions in M 2.2 and 2.5. Cubes are ordered by
their origin and k independent increments, with density relative
to all such tuples. Systems are invariant under cube symmetries,
closed under faces, and every allowed lower cube extends by a
fraction at least δ of increments at the next level. An order-s
approximate polynomial is a partially defined real function with
zero alternating sum on a positive density of (s+1)-cubes.
A hierarchy of functions has levels r, with the alternating sum
of a level-r function on allowed (r+1)-cubes an integer combination
of lower functions at vertices. A (k,t) derivative condition for g
uses levels 0 through t-1 on k-cubes. Record an upper bound M0
for **all** coefficient 1-norms, with no requirement on function
values. This and M's graded bounds imply one another by increasing
the bound at most to (1+M0)^(s+1).

Here are uniform choices in Corollary 2.5.4 of M, with requested
final system parameter 1-ε.

* For top dimension k=s+1 and starting good density δ, take
  δ/(4 k^2 4^k) in M 2.2.3. For deletion of density z at every
  level take the following bound for both loss of parameter
  and of densities in M 2.2.5 and 2.2.6,

      C_k(z) = 2(k+1) 4^k (8^k k! z)^(1/(2k)).

  Indeed the initial symmetry and face losses in 2.2.5 give
  8^k k! z, then its Markov threshold is twice the (2k)-th
  root and extension costs at most 4^k times that threshold.
  Intersect with the old system, using the union bound and
  minimum density (1-defect)^(k+1) for the new full system.
  Always choose C_k(z) less than half the old parameter. For
  splitting into well-connected components as in 2.3.1 from
  parameter d, take Cheeger threshold h so small that
  (1+ceil(2/d)) C_k(h) is below both d/4 and the desired
  deletion. At most 2/d cuts occur since both sides survive
  each cut by the minimum-degree argument there. Keep a single
  component initially, of density >=d/2.
* In 2.4.1 from parameter d, normalized expansion h<=1 and
  failure tolerance z, use k **independent** pools of L shifts,
  one for each successive direction, and a separate common pool
  of L translates for the auxiliary functions. In (A)-(C)
  replace (L+1)^(-k) on the right with (kL+1)^(-k). For
  L>=8/d the exponential decays on the left in (A)-(D) are at
  least exp(-v L) in strength, v=d h^6/1024, since
  log(2/h^2)<=2/h^2. Use prefactors <=(k+2)(L+2), including
  the conditional connectivity tail of M A.1 for any sample
  size from dL/2 to L. To see the latter bound directly, expose
  the first a=ceil(u/2) of u independent vertex samples. Start
  a connected subsequence with the first vertex and accept each
  later vertex in this first part if adjacent to the subsequence.
  The fraction missed by the union of their neighborhoods has
  expectation <=(1-h^2)^a. Indeed when that union has proportion
  w>=h the next expected gain is >=h min(w,1-w)>=h^2(1-w)
  by expansion. The initial gain is >=h. A union bound on the
  remaining vertices missing this union costs <=(u-a)(1-h^2)^a
  without any conditioning. Each of the first a missing all
  later neighbors in the second part costs <=(1-h)^(u-a).
  These two success events imply connectivity, giving failure
  <=u exp(-(u-1)h^2/2). Assume |H|>=4/d to exclude singleton
  components. Thus it suffices to take an integer L above

      8/d + 200 (k+2) 2^k (k+1)^k (k+3)! v^(-k-3) / z,

  by exp(v L)>=(v L)^(k+3)/(k+3)!. The first two claims
  2.4.4-5 now cover all <=(kL+1)^k shifts in the sumset in
  expectation. For 2.4.6 choose the first allowed starting
  translate before exposing any direction pools. Given success
  so far, a fresh pool fails with probability <=exp(-d L).
  Count failure of membership in X2 by a separate union bound,
  never conditioning the pools on X2. The representation
  (2.3)-(2.4) uses <=3L^2 (kL+1)^k functions with coefficients
  of norm <=3L^2+1, and translating back preserves the bounds.
  The sampling argument already allows repeated vertices.
* In 2.5.5, prescribe a small z first, paying C_k(2z) below
  one third of the desired defect. After getting K auxiliary
  functions, split their systems at a threshold so small that
  the union of **deleted vertices** over all K systems has
  density <=z, retaining parameter at least d/2 in each
  component. This is possible by the preceding cut estimate
  (for k=2 the auxiliary systems are graphs). Exclude the
  deleted vertices when cleaning X and the top success set.
  We need S0' contained in X, and also this deletion to ensure
  every nonzero reference to g_i(x) lies on a retained component.
  Recurse in parallel on <=2K/d components with tolerances z'
  small enough that the sum of their losses is below half the
  desired defect. For example use loss C_k((k+1)z') each to
  extend each child's system one more level by 2.2.5. Intersect
  and concatenate all levels **including level zero**. The base
  connected degree-zero functions are constants. There are
  <=s successive recursion depths and the dimension multiplies
  by at most 1+2K/d per depth in the uniform recurrence.

Take the final defect also below half the initially retained
component density. This proves PR costs for a derivative condition
of type (s+1,s) agreeing with the starting function on a set of
PR-bounded reciprocal density, on a system of arbitrarily prescribed
PR-small defect. This last agreement density can be lower bounded
using just the starting δ and s.

## 2. Cocycles and a uniform discrete differentiation rule

We use M 3.2.2, 3.3.5 and their proofs. Here are the losses, including
precautions about exceptional cubes. In the normal form, a row
of level r vanishes at vertices of Hamming weight >r. One can
reduce a high vertex by its alternating relation on an (r+1)-face
ending there, creating same-level terms at strictly smaller weight
and lower-level terms. At most (k+1)^2 rounds suffice on a k-cube
for levels <k, each multiplying total coefficient size by at most
2^(2k+2)(1+M0), using an upper bound M0 on the lower relations.
The top row becomes the projection Z_r in M (3.2), determined by
preserving signed sums on each face of dimension >=k-r. Indeed
these sums are preserved in each substitution since the intersection
with such a face is empty or has positive dimension. Inverting
the sums over upper faces of codimension <=r gives exactly (3.2).

In gluing two cubes with equal upper i-face to form a cube c from
their lower faces, upper compatibility means their upper rows agree.
A generalized cocycle of type r has rows in normal form with upper
compatibility and the gluing law on the projected row (M 3.3.2),
allowing errors on at most a fraction z of all gluing triples per
vertex and i for compatibility, and z per i for the gluing law.
Triples have k+2 independent parameters.

**Uniformity of M 3.3.5.** For desired exceptional fraction η,
one can choose a PR-small z depending on k,η and a PR-small
system defect ε depending **only on k**, so that the projected
row agrees except for η with Z_r applied to λ at the vertices.
Here λ is a real vector function, polynomial modulo integers
of degree k-r-1. Its norm costs PR in k, dimension and row norm.
To verify the hidden dependences, use the following ledger for
the proof of that lemma.

1. For an ordinary j-cocycle with loss w (M 3.3.7-12), discard
   cubes with more than sqrt(w) fraction of bad triples through
   them in the output role for any i. This costs j sqrt(w).
   As in 3.3.10, intersect with a full system avoiding those
   deletions via 2.2.5. For original defect e the conditional
   failure on retained cubes is at most

       E=2e + sqrt(w) + 2 C_j(j sqrt(w)).

   M 3.3.11 is an exact averaging identity. The error norm
   in 3.3.12 is <=5 j 4^(j-1) E by telescoping the j factors
   of norm <=4. Take this <=1/2. Thus the inverse operator
   costs <=2 in sup norm, also for vector functions in 1-norm
   by the triangle inequality in every averaging estimate.
   The resulting real primitive is valid outside loss
   C_j(j sqrt(w)). For the reduction modulo integers use
   M 3.3.9, requiring total missing density
   (j+1)e+C_j(j sqrt(w)) < 2^(-2j). Vertices in the original
   system with fewer than half good extensions cost at most
   4 C_j(j sqrt(w)) by (1-e)^j>=3/4. Changing their residues
   and those outside the system adds at most the dimension to
   the norm. Thus the final loss within the system is bounded
   by (1+4*2^j) C_j(j sqrt(w)).
2. For general type r, M 3.3.13 discards bad neighborhoods
   in the three possible roles. Use

       z1=C_k(3k(2^k+1)sqrt(z)),
       E1=2ε+sqrt(z)+2z1.

   The cleaned system has defect <=ε+z1, removed fraction <=z1
   per level, conditional missing fraction <=E1 for each role.
   These follow by Markov and intersection with a full system
   as above, since the failure per i is <=(2^k+1)z. In
   3.3.14-15 the signed sum on each codimension r face descends
   to that face alone by (1-E1)^r>1/2, replacing one inactive
   direction at a time. The active gluing identity has the
   **difference** sign from the two sums on the lower faces.
   Each failed lower triple has >=(1-3(ε+z1))^r>=1/2 fraction
   of lifts. Thus w=2(2^k+1)z suffices in step 1 on j=k-r.
   Choose the primitives on parallel faces by sign as there.
3. To justify 3.3.16 with exceptional sets, clean once more
   by 2.2.6, removing **all** projected failures on the faces,
   at cost <=C_k(4^k (1+4*2^j) C_j(j sqrt(w))) in defect and
   density. Now the signed j-differences hold everywhere on
   retained faces. The k-differences of any two lower-face
   primitives agree by summing over parallel faces. Their
   difference is constant on the retained vertex set by
   3.3.9 over the reals and (3.16), provided the last defect
   times k+1 is <2^(-2k). Consequently one lower-face primitive
   works for all faces. Inversion of the upper sums gives the
   projection, as in (3.15). The norm bound uses step 1 with
   input norm <=2^k times the original norm.

All strict smallness conditions on defects above are met, for
example, by keeping each defect and each E,E1 below
2^(-10(k+1)^2), first allowing ε at most one hundredth that
size, then decreasing z. The losses z1 and the last cleaning
can be made to sum to <=η independently of the dimension.
For r=0 step 1 alone suffices.

**Witness for a failed compatibility.** For a fixed derivative
condition, if atypical upper rows occur on gluing triples of
density >v for some i, pigeonhole the two whole normal arrays,
with cost <=(2B+1)^(2 D 2^k) for dimension D and norm B. Let R
be the highest differing level *on the common upper face*.
Subtract the two derivative identities. The unknown g terms on
the upper face cancel. Remaining upper forms have indices of
weight <=R-1 on that face and some nonzero row of level R.
Each lower face may have arbitrary terms. Write the independent
parameters as the three origins (both lower, one upper) and
the k-1 shared directions. First vary only the upper origin
to annihilate both lower faces. Isolate a chosen upper index ω
by varying each of its |ω| directions separately, then by the
vectors (-l,1,...,1) on the upper face parameters for
|ω|<l<=R-1. Each other upper index misses a chosen bit or has
one of the latter weights. This takes R shifts in total.

Similarly if fully upper-compatible glued triples violate the
top projection law, compare the derivative identity on their
output with the normalized glued identity there. Pigeonhole
both arrays. This time use the k-cube alone and a top mismatch
of level R=t-1. The same bit and weight shifts without the
first origin shift isolate it in R steps (include **all** its
bits, including i if present). For R=0 this is a dependence
of constants. Test upper failure at v first, then the gluing
law at 2v to allow the upper exceptional set.

In either argument, on the pigeonholed parameter set of density
a, the fraction of full parallelepipeds with those R independent
scalar shifts is >=a^(2^R). This follows by squaring via Jensen
on the quotient by each shift direction in turn, applying the
same shifts to **both** copies at all previous corners. The
surviving form sees the origin uniformly and independent
increments multiplied by nonzero integers of modulus <=k. For
H=(Z/p^κ)^n and p>k they are uniform. Alternating summation now
gives a row v' on levels <=R with nonzero level R and

    ∂^R (v' f) = 0 on density >=a^(2^R),

including vertex membership. All density losses have PR-bounded
reciprocals. This proves the alternatives used below without an
auxiliary uniformity assumption on any discrete complexity lemma.

## 3. Hierarchy reduction with arbitrary accuracies

We give details for M 3.4.3, using just its general recursion.
Throughout, k<=s+1 and system defect ε is allowed to be a fixed
sufficiently small PR function of s alone. It is essential that
this does **not** have to decrease with the requested accuracy,
the dimensions, or the coefficient bounds.

Given a (s+1,t) derivative condition on the hierarchy, test the
normal arrays by section 2. Either the top level projects from λ
to any requested accuracy or there is a witness of height R<t,
meaning precisely the row and positive density at the end of
section 2. For R=0 eliminate a dependent constant directly. For
R>=1 put φ=v'f. It obeys an (R+1,R) condition by the hierarchy
relations (apply lower relations on parallel subfaces). Its R-sum
vanishes on density δ>0. We show how to make the R-sum obey an
(R,R) condition except for an arbitrary fraction η of the
original R-cubes, or obtain a new witness of strictly smaller
height. This is the growth step of M 3.6 with the replacement
from harmonic6.md, section 2. The following details specify both
accuracy and coefficient costs.

### Gluing with missing faces

Call a cube valid when every vertex is in S0. Given derivative
arrays on a subset of valid k-cubes, first ensure that lower
hierarchy relations used for normalization hold on all needed
faces. Suppose these lower relations have been extended, on
valid cubes, with exceptional fraction σ each. Trimming input
cubes with bad faces costs <=D 4^k σ, using all D hierarchy
functions. On the remainder put arrays in normal form. If upper
failure exceeds v use the first witness argument of section 2.
Otherwise a gluing with at least γ fraction of choices of the
common upper origin succeeds except on v/γ fraction of outputs,
by subtracting the two identities at a compatible choice.
If the ideal input set misses fraction b in the actual set
and every desired output has at least 2γ fraction of choices
using the ideal set, the total output error is at most

    2(b + D 4^k σ)/γ + v/γ.                                (A)

Indeed each lost input costs at most its density twice among
triples. Densities of errors are absolute, relative to *all*
cubes, and each input of a uniform triple is uniform.

Start with ideal input S_k. After step i take as ideal set the
cubes whose faces obtained by fixing coordinates 1 through i
belong to S_(k-i). At step i there are >=1-2^i ε choices by
extension from those faces and a union bound. Thus γ=1/4
works. At the end all valid cubes are ideal. For the lower
functions themselves do this in **increasing** level order,
starting with the constants. This allows any requested final
accuracy by working backwards through (A), e.g. use for b,σ,v
at most γ times the requested output accuracy divided by
10(1+D 4^k). Costs are PR, since there are <=(s+1)^2 successive
layers of such operations, and the tuple in any one level uses
uniform bounds. Each normalization uses only the previously
extended lower relations. For level j its upper failure gives
a witness of height <=j-1. Apply this preparation only up through
level R-1 and to φ at k=R+1, so any witness produced is lower
than R. This avoids assuming all faces with valid vertices were
already present.

### Translation and growth

On an actual subset S of valid R-cubes where the (R,R) condition
holds, let W consist of valid R-cubes with an a fraction of
translates in S. Start with the zero-sum subset of density δ,
where the row is zero. If a cube c translates to c' in S, use

    ∂^R φ(c) = ∂^(R+1) φ([c,c']) + ∂^R φ(c').

Take the (R+1,R) condition missing on at most ν of all valid
cubes in absolute density, including trimming bad lower faces.
Put the combined right side in normal form on [c,c']. If the
upper-face row vanishes the desired condition follows. If the
upper row is nonzero on more than ν of all pairs, pigeonhole
the normalized array and apply the upper witness argument of
section 2, varying the upper origin to annihilate the entire
left side and lower face, and using the highest upper level.
Otherwise W has the desired condition except for <=2ν/a.
This is M 3.6.4 with normalization on valid faces.

Fix c=4^(-R-3). For densities δ' from δ up to 1-c use the
positive gluing lemma of harmonic6.md, section 2, with

    ρ=c/(10R), β=ρ^2/400, κ0=c β/(1000 R^2),
    a=κ0 δ', 2γ=κ0^3 (δ')^2.

The lemma needs ε<=κ0/2^(R+8). Require p>1/(κ0 δ) so no
proper subgroup of H has density >=κ0 δ'. For some i the ideal
output from W has density at least (1+κ0)δ'. Use (A) with
b=2ν/a. Choose ν,σ,v so the loss in (A) is <=κ0 δ/2,
using δ in the denominators to set tolerances in advance.
These choices need only PR costs. Each growth step increases
density by >=κ0 δ/2. At most 1+ceil(2/(κ0 δ)) steps occur.
All coefficients are bounded by iteration of the fixed local
normalization, addition and gluing bounds. In particular the
accuracy need not be fed back into the number of rounds.
The alternate witness in each round still has PR-bounded
reciprocal density by section 2.

Once density is >=1-c take a=1/2. Directions supporting this
fraction of origins have density >=1-2c. After translation the
ideal set consists of valid cubes with those directions. At
step i remove the constraint on coordinate i by retaining a
suffix of directions if at least 3/4 of choices of coordinate i
were retained with it at the preceding stage. Suffix deficiency
grows by at most a factor 4 each time. Thus the last, empty
suffix is retained. At each step, both choices of the new input
direction must be retained for the same common upper origin,
and all upper vertices must be valid. This leaves a fraction
>=1/2-2^R ε of origins. Use (A) with γ=1/8 for R steps,
starting with error 4ν. This attains η by the same backwards
choice of tolerances. Only the fixed bound on ε in terms of s
entered. This also replaces the terminal step 3.6.6.

### Eliminating a witness

Clean the original system by 2.2.6 so the (R,R) condition holds
on the resulting system. Test these rows again as in section 2,
including upper compatibility at **all** levels before the top
gluing law. Failure gives a lower witness. Success gives λ with
degree zero modulo integers since k=R and r=R-1. Subtract its
constant residue to make λ integral, which leaves its projection
unchanged since R>r. On cubes where the top law holds,

    φ0 = φ - λ f_(R-1)

obeys an (R,R-1) condition by renormalizing and canceling the
top row. Clean again for the exceptional cubes. All trial cleanups
can be discarded if returning a lower witness, since the witness
itself has absolute density, with values on the original vertices.
Each retry decreases R and so there are at most s retries.

Choose an index of level R having nonzero coefficient a in v'.
Delete that function, move φ0 to level R-1 and divide **all**
retained functions of levels <=R, including the new φ0, by a.
Then every old function is an integer combination pointwise of
new functions of no higher level. The new coefficients at the
same level are constant. In particular for the deleted function
solve a f_deleted = φ0+λ f_(R-1) minus the other old terms.
The hierarchy relations for retained functions divided by a use
only lower levels, also divided by a, with the same substitution
if needed. For R=0 delete a dependent constant and divide the
other constants by a. All coefficient costs are bounded by
sums and products of the recorded sizes and dimensions.

This drops I=sum_(j<t) (j+1) dim(level j) by one, never increasing
dimension. Higher unused hierarchy levels may be discarded.
Thus there are <=I reductions. Budget each actual cleaning at
most the requested total loss divided by 4(I+1) in density and
defect, including the last top-row cleanup, using C_(s+1) to
set its input tolerance. The upper bound on allowed ε throughout
is the minimum of the finitely many order-only bounds above.
Allow half at input and spend at most the remaining half.
All this is a fixed PR update per reduction. In particular the
growth iteration only repeats the **local** moves (A) and
translation, never a lower instance of the hierarchy theorem.

## 4. Nil-polynomial construction and a period correction

For the remaining step from derivative conditions to real
nil-polynomials use M 4.1.1 and 4.2 with the following change to
4.1.4. A nil-polynomial is F(r(x)) with a bounded group lift r
polynomial modulo the lattice, F a real filtered polynomial
of the required degree. No bound on coefficients of F itself
is imposed.

Let a=p^κ be the modulus and write P for the polynomial lift
on Z^n of the input degree-(t-1) nil-polynomial's coset
sequence. Normalize r(0)=1 by left translation (precompose
F by the inverse translation). This at most doubles the bound
on the lift. Take p>s as there. In M 4.2.7 replace the new
modulus a^2 with **a^(s+1)**.

Indeed, the inference that the dual evaluations
ev_(P(x)^(-1)) are periodic modulo the dual integral lattice
at period a is unjustified. For G=R, Γ=Z, P(x)=x/p, κ=1,
t=s=3, evaluate on the integral basis polynomial binomial(X,2).
Changing x=1 by p gives a nonintegral difference. Even with
the scalar polynomial lift λ'(x)=x/p the product in that
argument for x=1 and increment p^2 need not be integral,
since p binomial(-1/p-p,2) has denominator p. This refutes
that period calculation, not the inverse theorem.

To repair it, each coordinate Y of ev_(P(x)^(-1)) is an
ordinary real polynomial of total degree <=t-1 by the weighted
coordinate description in M 4.2.1. On a Z^n it takes integral
values by normalization. Expand Y(a z) in multivariate binomials
with integer coefficients by finite differences. Consequently
a^(t-1) Y(x) is integral on Z^n. Indeed at p the factorials are
units and the powers of a clear all denominators. At every
other prime l, x_i/a is l-integral, hence so is its binomial
of any order, by approximating modulo arbitrarily high powers
of l with integers.

Each nonconstant binomial coefficient of λ' is in (1/a) Z
by taking differences in one coordinate by a and descending
in total degree. Here a divides binomial(a,j) for 1<=j<=s.
Thus λ'(x+y)-λ'(x) belongs to a^s Z for y in a^(s+1) Z^n
by the binomial addition formula. The product with each Y(x+y)
is integral, as required for the lattice difference of the path

    (P, λ', ev_P - ev_id, 0)

in 4.2.7. All later cube identities in 4.1.4 use only this
descent, the scalar and group lifts, and the integral lattices.
In particular the auxiliary v can still be chosen in the unit
box by triangular reduction on p. 85. More precisely, writing
λ' for the scalar polynomial lift, impose

    s(P^(-1),v) = (λ'-λ) (ev_(P^(-1))-ev_id)  mod Υ,

with s here denoting the dual translation action and Υ its
integral lattice. This cancels the last coordinate contribution
(λ-λ') (ev_(P^(-1))-ev_id) in the coset comparison. The scalar correction on
p. 86 still works because λ-Λ has degree <=s+1-t on each cube
and Λ is integral by M 3.3.5(iv). The restriction in 4.1.5
allows any extension exponent κ'>=κ. Start with the lift on
the grid reduced modulo the larger modulus p^κ', then use the
smaller modulus a throughout, in particular x/a in **both**
coordinates of the translated polynomial path on p. 88.

### Uniform costs of the constructions

Here are details for checking that the qualitative group
constructions of M Appendix C, 4.2 and 5.4 have jointly PR
costs. Start from degree, generator count and integral
commutator bound m (increase m to dominate all local inputs).
Use only the usual continuous polynomials on real groups.

* Ordered coordinate multiplication and inverses are triangular
  rational polynomials of weighted degree <=i at weight i.
  One obtains bounded rational coefficients from the integral
  commutator data by the descending input-weight recursion in
  harmonic6.md section 3 and truncated BCH. These are PR
  computations, including the coordinate conversions. A bound
  on generator word length gives a PR coordinate bound. For a
  word of length-cost L use the formal product of generator
  exponentials truncated at m. The sum of absolute coefficients
  at length j is <=L^j/j! regardless of the number of factors.
  Apply truncated log then Dynkin projection and the recorded
  brackets. Conversely bounded ordered coordinates give bounded
  word cost by summation. On bounded boxes coordinate polynomials
  with bounded coefficients have PR Lipschitz bounds, by taking
  sums of monomial bounds for partial derivatives. For the
  right-invariant word metric, compare along each short left
  generator step, bounding intermediate coordinates by increasing
  the initial length-cost by two. For distances >=1 use twice
  the sup bound.
* In M 4.2.1 and the groups of polynomial maps used in 4.2
  and 5.4, bases consist of weighted binomials in the input
  coordinates in a single output generator at a time. There
  are <=m(m+1)^m basis elements for input and output sizes
  <=m. Multiplication, shifts, dual shifts and evaluation
  coefficients are obtained by multiplying coordinate
  polynomials and changing basis by differences on the grid
  0 through m in each variable. For group outputs solve in
  increasing output weight by removing the already determined
  filtration-ordered subproduct Q_(<i') via Q_(<i')^(-1) p at pass i',
  rather than piecemeal out of order. In M 4.1.5 and 4.2.1, when G_bullet
  is non-abelian (step >= 2), the weight-0 quotient G'_0 / G'_1 is itself
  non-abelian; preserve increasing output weight i' within filtration
  weight 0 (lexicographic (w_filt, w_out) basis order, as inherited from
  M (C.10)) so that G'_0 retains a valid Mal'cev fundamental domain.
  This needs <=m passes. Thus evaluation
  on bounded inputs and the structure constants are PR-bounded.
  Integrality of a coordinate vector for lattice-valued maps
  follows in the same order by integer differences. In a
  semidirect product of the cited constructions the displayed
  product formulas employ these operations and scalar addition
  and multiplication. To check M C.5(iv), multiply and invert
  unit generators with these formulas and recover ordered
  coordinates by successive weights. In the proper subgroups
  discard weight-zero generators of the ambient construction.
  All such word calculations use bounded inputs, even when a
  polynomial *orbit* has unbounded coefficients.
* For M C.21 reduce a lift of a j-cube in increasing weight,
  rounding its upper-face exponents modulo integers. Moving
  a factor past another contributes only to higher weights.
  There are <=4^j faces so a reduced cube has vertex word cost
  <=4^j times the dimension. In the corrected 4.2.7 construction
  one can require the corrections in both V slots to lie in V1
  by working in that subgroup from the start. Indeed the path
  above has this property and all its cube lifts from Z^n do.
  The scalar correction is a further bounded integral cube.
  Hence all correction coordinates are bounded by the word
  estimate. In 4.2.3-4 and 4.2.8, translates of a basis
  polynomial of polynomial degree (weight) i differ from it by a combination of
  lower weight with PR-bounded integer coefficients at bounded
  lattice translates (note that M Claim 4.2.8 indexes e_(i,j) by
  filtration weight i_M = (t-1)-i; the indexing here uses polynomial
  degree i = (t-1)-i_M consistently). Left translation coefficients paired
  with an evaluation-dual index of positive weight i' have
  degree <=i-i', by expanding multiplication in weighted
  coordinates. Keep every scalar coefficient of the original
  F **inside** the lower hierarchy functions, as in 4.2.3,
  rather than charging it to integer row size. This proves
  the required uniform costs for the hierarchy in 4.1.4.
* For 4.1.5 the rescaled path is decomposed as P0 times a
  lattice-valued polynomial map, where P0 has basis coordinates
  in the unit box. The lift used on p. 88 involves only the
  reduced translates, reduced evaluations, P0 at arguments
  in the unit cube, and the original bounded lift. Each has
  PR cost by the same estimates. The resulting real polynomial
  observable can again have unbounded coefficients. To check
  that the reduced translate in this construction has no
  weight-zero part, work in the lexicographic (w_filt, w_out) basis order
  of G' (keeping increasing output weight inside the non-abelian weight-0
  quotient G'_0 / G'_1): the translate differs from the original
  integral map by an element of the weight-one group. Its
  weight-zero coordinates are thus integral and vanish on
  reduction. At the input origin all nonconstant binomial
  basis functions vanish. Hence its reduced evaluation there
  is precisely the unit-box representative in the base
  group, as required in the cancellation on M p. 88.

At the recursion (s,t) in 4.1.1 use section 3 above to obtain
the projected law on a subsystem. Approximate each top hierarchy
function in parallel at (t-1,t-1), exactly for constants.
Remove their vertex exceptions, using total loss bounded by
C_(s+1)(D η1) if each misses η1, with D the dimension **before**
reduction. The reduced dimension is <=D. Lift to the common
extension of exponent (s+1)κ. Subtract the nil-polynomials
of 4.1.4. The entire top row cancels by the projected law.
Concatenate the lower hierarchies and use a single second
recursion at (s,t-1). Levels t=0 give constants by M 3.3.9
and averaging as in M 4.1.3. Translate by an element in the
kernel of reduction and restrict via 4.1.5. Averaging gives
the same agreement error on restriction.

For clarity on tolerances, fix root values E = E(s_root) and
d = s_root(s_root+1)/2 + s_root + 1 at the root of section 4 and pass
(E, d) down to all descendants (including (t-1, t-1) calls). Take E the
minimum of the PR order-only defect thresholds through s_root+1,
including those of 3.3.9, below one tenth. Start below E/4,
and spend at most E/(4d) on defect per node on any path, guaranteeing
that total defect stays below E/2 along every root-to-leaf path.
At a node of requested vertex error η spend <=η/4 for the
projected-law cleaning and <=η/4 for the combined child
deletions by choosing η1 as above, each also paying at most
E/(8d) defect. Request η/4 in the second child. These choices
precede any recursive output. Lifting inverse images preserves
cube parameters and densities. The depth is <=d by the index
decreases, so the binary recursion rule applies, including
prime lower bounds. Combined with section 1, taking η less
than half its agreement density, this gives the PR variant
of the approximate polynomial theorem M 1.3.3 used next.

## 5. One character graph suffices

This replaces M sections 5.3 and the averaging over centers in
5.4, retaining the explicit algebra in 5.4.2. Denote by S(x,y)
the mean multiplicative s-difference of f, with x in H^(s-1)
and y in H. Let s>=2. The last-coordinate Fourier transform
t(x,χ) is the squared Fourier magnitude of a multiplicative
(s-1)-difference. By M 5.1.1,

    t>=0,   sum_χ t<=1,   mean_x sum_χ t^2 >= a=Y^(-2^(s+1)).

So for a fraction >=a/2 of x, choose one χ(x) with t>=a/2,
since the sum of squares is at most the maximum. By M 5.1.3
this partial χ is an approximate polynomial of degree s-1
with parameter at least

    z=(a^2/4)^(2^(s+2^s+10)),

using a larger exponent than there. Identify the characters
with (1/p)Z/Z. By M 5.2.1 it has a real lift which is an
approximate polynomial of parameter >=z/(2*3^(2^s)) when
p>2*4^s*3^(2^s)/z. By sections 1-4 one real nil-polynomial
φ=F(r(x)) agrees with this lift on a set of density b with
PR-bounded reciprocal. In particular pφ(x) is integral on
that set.

We recall precisely how to get a single nilsequence U(x,y).
Use M 5.4.7-9 on G'=R times G with polynomial F'(t,g)=p t F(g)
of weight <=s. Expand F'=F0+F1 in the integral binomial basis,
F0 with coefficients in [0,1), F1 integral on the lattice.
Let W consist of polynomials on G' of weight <=s with filtration
W_i of weights <=s-i. In the semidirect product with law

    (g,w)(h,v)=(gh, w(h .)+v)

take the proper part G' times W_1 with its induced lattice.
Here w(h .) means u -> w(h u). This order matters. Successive
actions by h then k give w(h k .), so this is associative
even on noncommutative groups. In particular we reverse the
input translation printed on M p. 103. Both translations have
the same weight and integrality bounds.
The map (x,y) with g=(y/p,r(x)) goes to the coset of

    (g, F1(g .)-F1).

This is polynomial as in M 5.4.8, or by lifting the base orbit
to the integer grid, applying conjugation by (id,F1), and using
that conjugation preserves lattice and the positive filtration.
Use the observable exp(2πi(F0(g)+w(id))) multiplied by tents
max(0,1-|t|) and the product over ordered coordinates of G
of max(0,1-10|coordinate-center|). Periodize over right
translates by the G' lattice, as on M p. 105. The W_1 lattice
is invisible by integrality. At each input at most one G
translate contributes by triangular coordinates, and the R
weights sum to one. In particular this gives a 1-bounded U.
The Lipschitz cost is PR for bounded centers by section 4.
Specifically, in the unperiodized term the W_1 coordinate need
not start bounded. If one point is in the support, first use
a common right translation by a W_1 lattice vector to bring
that coordinate at this point into its unit box. This leaves
the term unchanged at both points. Apply the short-step bound
of section 4 there. Periodizing costs at most four terms for
the union of the two supports, with distances unchanged.

For agreement x and center within 1/(40(1+dim G)) in each
coordinate of r(x), M (5.11) now gives for **every** y

    U(x,y)=c(x) exp(2πi φ(x) y),    1/2<=c(x)<=1.

Indeed translation in the R coordinate by an integer adds
an integer multiple of pφ(x) to the phase, up to evaluation
of F1 on lattice elements, and the coordinate tents together
give at least 3/4. Grid the bounded lift box at this spacing.
Pick one center giving this identity on a fraction b' with
PR-bounded reciprocal by pigeonhole.

The key now is positivity on **all other x**. Define

    B_v(x,y)=Re(U(x,v+y) conjugate(U(x,v))).

The average over v has nonnegative Fourier coefficients in y,
the symmetrized squared magnitudes. S is real and has symmetric
nonnegative last-coordinate spectrum. On the chosen agreement
set the inner product in y of S with this average is >=a/8.
Every other contribution is nonnegative. Fix v with

    mean_(x,y) S(x,y) B_v(x,y) >= b' a/8.

Thus one real 1-bounded nilsequence of degree s works. Its cost
uses a product of just two copies, with affine substitutions.

Apply M 5.5.1 at p>s with B_v. It gives a real product g of
L=(s!)^(s-1) affine restrictions with

    ||f g||_(U^s) >= (b' a/8)^L.

Each factor is 1-bounded. Invoke the inverse statement for s-1
once with this reciprocal bound rounded up, then multiply its
test by g. Product dimensions and Lipschitz bounds cost at most
the sums of those of the inputs and structural complexity is
bounded by the maximum. The s=1 base uses a Fourier character
by Parseval. This is an s-step iteration of a fixed PR input
update followed by an s-step accumulation of output costs.
This completes the growth extraction.

## 6. An explicit, deliberately coarse envelope

This section accounts for the **proposed proof**, including its
prime thresholds, using the F_j of rate7.md. A finite algorithm
for computing a useful correlation is not intended. I get

    F_1000(max(65536,s,Y))

as an upper bound in the claim. The slack of several hundred
indices is to make the ledger insensitive to how the elementary
conversions are grouped.

Here are details on bounding loops. Increase the current allowance
x>=65536 to cover all inputs to a block, including reciprocals of
positive thresholds. Use monotone bounds and retain all earlier
allowances. Parallel estimates are uniform estimates for **each**
output. When combining objects charge separately for the number
combined. We never charge the number of sampled cubes, coefficients
of F, the modulus, or integer orbit coefficients to x. Inequalities
on p are charged by charging their right sides.

1. An elementary update below can use F_2. For clarity, each
   scalar sum, product, factorial, exponentiation, max,
   reciprocal threshold rounding, or multiplication by a
   numerical constant <=65536 costs at most three successive
   exponentiations to base two. In the rounding case take a
   dyadic threshold between half and all of the specified
   tolerance. A sum over a bounded family can be priced by its
   count times its uniform bound. The elementary formulas below
   each use fewer than 1000 such operations, so fit in F_1,
   leaving another level for concatenating blocks of 1000 of
   these formulas. For rational coefficient and dense polynomial
   arithmetic a separate check is given below.
2. If a step has bound F_j with j>=2, a block of at most F_j(x)
   sequential steps from x has bound F_(j+2)(x). Indeed even
   the second iteration of F_(j+1) has enough iterations of
   F_j. This rule charges the loop count at **entry**. A bound
   depending on an intermediate output is handled by starting
   a new block there. A concatenation of at most 1000 blocks
   of the same cost likewise increases the level by at most two.

Here are the elementary numerical updates, grouped so their
bounds can be read without unresolved order-dependent constants.

* For section 1 the cleaning at desired loss η can use input

      z=(η/(4(k+1)4^k))^(2k)/(8^k k!).

  Charge one such choice for each required tolerance, or use
  their minimum. The robust splitting uses this once with η the
  smaller of desired loss and d/4, divided by 1+ceil(2/d).
  No loop over the prime enters. Each of the choices δ,d,h,
  sample count L (take the floor plus one), function count,
  Cheeger threshold after sampling and child defect costs one
  elementary formula. Child dimension is bounded by
  (2+ceil(2K/d))(1+child dimension bound), and coefficient
  bound by the sum of the old and child bounds. This costs
  F_2 per entry or return, and there are <=4s+10 including
  initial cleaning. Section 1 fits F_4.
* In section 2 take m=2^(-10(k+1)^2) and keep the initial
  defect <=m/100. For z1, the last cleaning, and
  C_j(j sqrt(w)), require each <=min(η,m)/100.
  Use the preceding inverse for C, twice in succession for
  the last cleaning, dividing out the face count and vertex
  correction factor. For sqrt(w),sqrt(z) also impose <=m/100.
  Square the resulting tolerances and divide by the stated
  factors to obtain z. These are five backward choices with
  at most two C inversions each. Take minima. Norms can use
  2^(k+1) times the old sup norm plus the dimension. In
  particular, when the top row equals a projection almost
  everywhere, the sup bound for the projected row everywhere
  costs at most another 4^k by (3.15). Normalization can use
  the displayed per-round factor raised to (k+1)^2 times
  initial total norm, after charging 2^k for vertices. The
  witness sizes use twice the larger of the two array bounds,
  and reciprocals the array count divided by the tested
  density, raised to 2^R. These sums, powers and choices
  for all j<=k use F_2, taking the worst case in parallel.
* In section 3 use the system-defect allowance
  E=2^(-100(s+3)^3), which satisfies the restrictions above,
  including ε<=κ0/2^(R+8) and the final (3.3.9) tests.
  Charge the initial smallness and cleanup requirements for I
  and section 4 separately by the elementary inverse for C.
  For one attempt at height R, c,ρ,β,κ0 and the worst-case
  lower bounds on a,γ all have reciprocal <=F_2(x) by the
  displayed formulas. Use (A) backwards by imposing the stated
  bound γ times desired accuracy divided by 10(1+D 4^k),
  also imposing ν<=a b/4 for the input error b from translation.
  For simultaneous face trimming to tolerance ν use lower face
  errors <=ν/(2(1+D 4^k)) and reserve ν/2 for the pretrim
  error. One such step and one normalization each fit F_2.
  A trial uses at most 100(s+2)^3 such step blocks outside
  growth, covering backward and forward passes on all levels,
  final gluing, cleaning, witness tests and update of arrays.
  The growth count 1+ceil(2/(κ0 δ)) at the start of this
  trial, even multiplied by 100 to allow separate normalization,
  translation, witness and gluing estimates, is <=F_2(x).
  The sum of both counts is also <=F_2(x) by direct substitution
  (they use fewer than 100 scalar operations). Thus one trial
  fits F_4. All new witness densities and coefficients are in
  that allowance. At most (s+2)(I+1) trials and final tests
  need be made, as I does not grow. Combining rows on deletion
  costs at most the product of the norms converted to total
  norm, plus the scaling by |a|, and is included as a step.
  Thus section 3 fits F_6.

For section 4, we spell out a separate safe bound for operations on
a group of size parameters <=x, with **one** polynomial-map space
or dual formed from these inputs.

* Rational BCH conversion in dimension and degree <=x costs
  F_2 as detailed in harmonic6.md section 3. This includes
  conversion of ordered logarithms, products, and the inverse
  triangular system. The additional absolute array estimate
  for arbitrary words uses at most (x+1)^(x+1) formal words,
  each with at most 2^x decompositions in the truncated log,
  and <=x bracket operations per word. Each bracket costs
  <=2x^3 scalar operations. Initial scalar magnitudes cost
  <=(1+x)^x from the absolute coefficient sum. Even
  2^(x^10) scalar operations on coefficients using +,-,*, or
  rational division can be priced by iterating H -> 4H^2 for
  heights H>=2, at most (4H)^(2^(2^(x^10))) in total from H.
  With real inputs use only absolute value estimates, without
  real divisions. This fits F_2 as well.
* Before a polynomial-map space operation charge its dimension
  <=x(x+1)^x, all copies of lower hierarchy functions (at most
  the square of this basis count per original observable), and
  any sums of dimensions for the group in question. This is
  one elementary update. Restart with x bounding **all**
  dimensions. Translating at bounded coordinates, evaluating
  the basis, expanding group products in the polynomial basis
  and taking dual actions now require at most x rounds of
  removal of output weights. In one round use the ordinary
  grid {0,...,x} in each of <=x variables, with <=(x+1)^x
  evaluations per coordinate and <=(x+1)^x summands per
  difference. Each evaluation of an ordered polynomial word
  uses <=x basis factors. Scalar binomials use <=2x+2
  arithmetic operations per variable once factorials have
  been taken. Group products use the BCH update. Lower
  coefficients are extracted by grid differences in lexicographic
  (w_filt, w_out) order, removing the already determined filtration-ordered
  subproduct Q_(<i') via Q_(<i')^(-1) p at pass i' before
  extracting higher output weights. This works on the grid since
  multiplication and translation preserve the filtered
  degree bounds. To bound coefficients as functions of an
  additional argument, take grid differences also in that
  argument, allowing another factor (x+1)^(2x) per grid
  extraction. In particular, these grids suffice for the
  translation matrix in M 4.2.8. For an evaluation on an
  arbitrary bounded real box one can instead substitute the
  absolute coefficient bounds at the input radius.
* To compute semidirect commutator coordinates, use four
  factors, with inverses where required, in the stated group
  laws (for M 4.1.5 use translated polynomial maps on the
  **additive** grid). To restore ordered coordinates remove
  generator powers in ascending weights in <=x further
  passes. The actions are unipotent in this order. The
  polynomial-valued slot uses the grid procedure just given.
  In the scalar and evaluation slots use sums, products and
  the same translation matrices. Integral input generators
  yield integral output coordinates. To price the resulting
  bounded lift and Lipschitz terms use the word estimate,
  reduced cube size <=4^(s+1) times dimension, and at most
  the basis count squared times a coefficient bound for
  combinations. Derivatives of ordinary coordinate polynomials
  on a bounded box cost the coefficient sum times the degree
  and (1+radius) to the degree, with an additional factor
  of 8 for the complex exponential. No unbounded group
  coefficient appears in any of these numerical operations.
* Counting a grid entry, sum, scalar computation, or BCH update
  as F_2, the last two bullets can use at most 2^(x^20)
  such updates **from the restart**, even serializing all
  coordinate indices. Indeed the numbers of commutators and
  matrix entries each cost <=x^3, ordered and polynomial
  removal each have <=x passes with <=x factors per pass,
  and even ten nested pairs of the above grid summations
  cost <=(x+1)^(40x). A fresh conversion on a newly built
  group can restart again. Thus a conversion fits F_4, or
  F_6 including the dimension restart. At each entry or
  return we use fewer than 100 conversions. These include two dual slots
  and one group action in M 4.1.4, a polynomial group and
  translation action in 4.1.5, or an observable space and
  translation action in 5.4. Each uses formation, bounded
  lifts, products, correction coordinates and output bounds.
  The parallel combination over at most D hierarchy
  components uses sums of dimensions and coefficient costs.
  There is no recursion on nilmanifold constructions within
  these conversions.

Consequently, at one entry or return of section 4, including
a section 3 reduction, parameter choices and concatenations,
F_10 suffices. The traversal uses <=2^(d+2) entries and returns
up to a factor 4 allowing between-child steps. This is <=F_10(x)
at entry since d=s(s+1)/2+s+1. Hence F_12 suffices for section 4.

In section 5 the graph threshold z, prime condition, agreement
density from section 1, grid of centers bounded by
(2+ceil(100(1+dim G)(1+coordinate bound)))^(dim G), factorial
product count and new inverse threshold use elementary updates.
Combining sections 1 and 4 with the observable conversion above
and these updates fits F_16 per level, including products formed
on return. There are <=4s+4 such entries and returns, so F_18
suffices by these allowances. Taking F_1000 therefore leaves
substantial room. All bounds here are on the parameter recurrences
of the proposed analytic proof, not on the execution time of the
finite tests.

## 7. Consequence and scope of verification

Together with rate7.md and the v5-v6 finite reductions this gives
the inverse-Ackermann error 40/B(p) for arbitrary three-line
markings at every prime with B(p)>=65536, if the proposed proof
is accepted. Indeed for y>=b>=65536 one has F_1000(y)<=F_b(y),
so the claimed result rules out I whenever F_b(y)<p. It gives
no practical starting prime. The use of published nilmanifold and cube results,
the repairs above, and the lower-order recursion are mathematical
arguments subject to review. The finite verification is deliberately
separate. Inverse7's Python checks the period obstruction, repaired
denominator examples, isolating shifts through dimension eight and
autocorrelation identities by exact group-ring coefficients.
It also tests order of composition in the noncommutative
semidirect product on the integer Heisenberg group.
It does not check the infinite proof or certify the inverse theorem
in Lean. No statement for growing list size or for finite
characteristic follows here.

Note on minor cosmetic typos verified harmless in M (arXiv:1811.00718v2):
the cited proofs in M sections 5.1, 5.2, and 5.5 remain completely sound
with the exact constants used above despite minor printing slips in M's
text (omitting (-1)^|omega| and C^|omega| in intermediate displays of 5.1
while supplying them via ||T_y||_(U^s)^(2^s); writing ||R||_(U^s)^(2^s)
for ||R||_(U^s) in 5.2; omitting minus signs in the statement of Claim
5.5.3 that are present in its proof and in Lemma 5.5.2; writing ||f||_2
for ||f||_2^2 in 5.5; and writing convexity for concavity of z^(1/k)).
