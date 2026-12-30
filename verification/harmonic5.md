# A finite inverse-theorem reduction for all markings

**Status.** The graph step below has fully specified bounds even on
nonabelian polynomial orbits, with independent noise and a small but
fixed density of edits. The reduction for arbitrary colorings needs
an envelope for external higher-order Fourier constants. It gives a
rate relative to those constants. I do not have an absolute numerical
closed-form rate in p alone. In particular the dependence of those
constants on the order matters even if their dependence on accuracy
at each fixed order is excellent.

All input from v4 is the **finite** strip implication (2), its weights
and its graph definition in descent.md, with the ladder conditions of
harmonic4.md. No convergence theorem about stationary processes enters
this reduction. Both notes are in the included v4 archive. We work in
characteristic zero. For p a prime let a marking of Z/p have three
prescribed lines and a blank symbol, alpha the active proportion and
v the largest single active proportion. A vector polynomial of degree
at most D is nonzero as a pair, and at each active p-th root must lie
in the prescribed line. Common zeros are allowed.

## 1. A concrete criterion allowing noisy nilsequences

Let b >= 65536, M >= 2 be integers, eta=1/b. Define the following
ladder with T blocks. Dummy final stages are allowed.

    h=M^2+1, J=10000 b M, t=(100000 b J h)^(10 h), tau=1/t
    W=t, m=1+h(W+1), B=128mb, T=2^14 B m^2 b (64 h t^2)^2.

Start at L_0=1. In each block let l be the preceding length and put

    H_min=(2^30 h b B (l+2)(J+2)t^2)^4
    H_preceding=20000 b (W+1) H_next, R=20 H B t, S=sum of the h radii R
    C=2S+1, V=4^C, Z=2 C M (S+M)^M
    L=l (1000 h C V Z t)^40.

Write L*(b,M) for the final length. The conditions and analytic rounding
checks in profile.md apply. In particular, using its rounded strip
weights, each largest atom is at most tau^8 since H>=t^12 and
K_H(1)<=log(1+2H)/(3H).

**Model.** G is a connected simply connected nilpotent Lie group
with lattice Gamma and adapted Mal'cev basis. Use a connected rational
filtration G=G_0=G_1,...,G_s,G_(s+1)=1 of degree s<=M and group
dimension <=M. The step i of a basis vector X is the largest i with
X in Lie G_i. A jet is a polynomial sequence on the integers adapted
to this filtration. Sample the jet uniformly modulo lattice jets and
denote the sample by z. More precisely this is Haar probability on
the compact homogeneous space of the jet group JG modulo its subgroup
of Gamma-valued jets. Conditional on z, independently at each integer n
sample one of four letters with probabilities P(z(n) Gamma). For
every basis vector X impose

    TV(P(exp(u X)y), P(y)) <= M |u|.

The trivial group gives iid letters. In particular there is no
field-size parameter in the model.

**Criterion.** Suppose p>L*(b,M). For each block length L suppose
the uniform affine marking word (origin uniform, slope uniform
nonzero) can be coupled to the length-L model such that except with
probability tau, the edit indicators at a **uniform cyclic center**
have weighted sum <=eta/1000 at *each* strip stage. Here edits are
letter disagreements, and the probability includes both words and
the random center. One may use different models per block. Then

    D/p > min(alpha/2,alpha-v) - 40/b.                          (1)

This is a sufficient word-law test, not a condition on solutions of
an interpolation problem. For example it allows a pairwise independent
edit mask of marginal <=eta/2000 by the maximum-atom variance bound.
The law can also be tested by finite optimal transport if its masses
are supplied exactly. The next sections prove this result and then
obtain the needed couplings for arbitrary masks.

## 2. A shear estimate on Haar jets

Here are details of the geometry and the rate. In Mal'cev coordinates
of the second kind, a jet has, for each step-i basis direction X,
a real polynomial of degree <=i in n, expanded in the binomial
basis. These descriptions are equivalent to filtered polynomiality
by the Taylor expansion theorem for filtered groups, or by multiplying
the individual powers exp(binomial(n,j) uX) in Mal'cev order. In the
latter proof, collecting terms produces commutators of step at least
the sum of the input steps, hence the degree restriction persists.
Conversely the usual group Taylor expansion has factors
g_j^binomial(n,j) with g_j in G_j and gives the same degree restriction.
Lattice jets have precisely the integral binomial coordinates by
finite differences. Multiplication is triangular in increasing step,
so reducing coordinates successively gives a compact fundamental box.
Translation Tz(n)=z(n+1) is an automorphism preserving Haar probability.

Remove coordinate actions one at a time, in **decreasing** step i and
within each i in **increasing** j=0,...,i-1, in any order of X at
fixed (i,j). The action is left multiplication by

    c(u)(n)=exp(u binomial(n,j) X).

All already removed directions form a connected rational normal
subgroup, invariant by T and its inverse. Indeed commutators have
strictly larger step, and a monomial of degree below its step keeps
this strict deficit under commutators with any jet. Time translation
adds only lower degrees in the same direction. In the current
quotient c is a central circle action commuting with T. The period
one follows from integrality and centrality. There are at most M^2
removals. Write Q for the final quotient. T acts on Q as the identity.
All conditional expectations below use Haar disintegration. Projection
onto any of these quotients commutes with left translations on the
original space by normality and Haar invariance.

Let F(z) be the conditional probability of any specified centered
word of length C=2S+1, integrating out letter noise. It is [0,1]-valued
and Lipschitz with constant <=Z along **each** coordinate action,
including j=i, by the product bound and |binomial(n,j)| <=(S+M)^M
on that interval. Let f be the difference of conditional expectations
of F just before and just after a removal. It is bounded by 1, has
zero circle mean, and has Lipschitz constant <=2Z in the above
directions. Write f_k for its frequency k in the circle action, so
f_k(c(u)z)=exp(2 pi i k u)f_k(z). These projections commute with T,
and f_k is still 2Z-Lipschitz along the adjacent direction
a(u)(n)=exp(u binomial(n,j+1) X) by commutation. For d>=1 one has
in the current quotient

    T^d a(u)=a(u)c(du).

In the correlation integral of f_k(T^d z) against the conjugate of
f_k(z), translate z by a(1/(2dk)). The c-factor changes the sign
and the two a-factors change the integrand by <=2Z/(d |k|) altogether.
Thus the absolute correlation is <=Z/(d |k|). Orthogonality removes
cross terms. The sum of squared norms at |k|>d is <=4 Z^2/d^2 by
Parseval for difference quotients along c, dividing by the increment
and passing to the limit first on finite subsums. Summing through d
using sum_(k=1)^d 1/k <= 2 sqrt(d) gives correlation <=8 Z^2/sqrt(d).
The variance of the length-L orbit mean of f is then <=40 Z^2/sqrt L.
By the triangle inequality over layers,

    ||mean_(0<=a<L) F(T^a z) - E(F|Q)||_2 <= 7 h Z L^(-1/4).    (2)

This step charges no horizontal-character complexity or denominator.
For actual sampled window frequencies add sqrt(2C/L) to the bound
by conditional independence for disjoint windows, and C/L for cyclic
wrap. Therefore the expected TV distance of the empirical C-word law
to the model C-word law conditional on Q is at most

    V (7h Z L^(-1/4) + sqrt(2C/L) + C/L) <= tau^6.

## 3. Applying the graph with edits

Assume (1) fails and take rho=D/p. The affine word passes the frequency
test of descent.md except with probability <=4/(L tau^2) by pairwise
sampling without replacement, using tolerance tau for the active
frequency and for each single active color.

For a model sample at a uniform center, the weighted active indicator
at stage one has mean within eta/1000+tau of alpha times the total
weight by the edit hypothesis. Its variance is <=tau^8. Indeed the
evaluations of a Haar jet at two distinct times have product Haar
law. The group evaluation map onto G times G is surjective by
constant jets and linear one-parameter powers, so the projected
probability is invariant by both translations. The same variance
bound holds for weighted averages of the **conditional** activity
given any current quotient state, by conditional expectation and
invertibility of T on that quotient (at every stage). The mean
estimate for the activity itself, as opposed to its weighted mean,
costs at most twice the stated error. Consequently each such sum
falls below alpha-eta/100 with probability <=tau^6. Include both the
sampled and the conditional tests for the respective stages.

Fix the coupled words, including the model value of Q. Except with
probability <=5 sqrt(tau), all the following hold by Markov and the
preceding estimates.

* The frequency test passes, the empirical model windows have TV
  error <=tau relative to the law given Q, and the conditional
  probabilities of all active-test failures given Q sum to <=tau.
* At most sqrt(tau) of centers of the coupled words fail the edit
  test at any stage.

Conditioning here selects good data. We now take a **fresh** model
sample with law given only the fixed Q, and couple it to a uniform
empirical center by matching C-windows of the empirical model word
and this sample except with probability tau. The sampled letter
sequence is obtained by independent uniform random numbers at all
integer times. Use the shifted couplings of descent.md. Their model
marginals are unchanged because Q is invariant. At any permitted
shift each weighted discrepancy between actual empirical letters
and model letters is <=eta/1000 except on mass <=2 sqrt(tau).
The empirical index stays uniform also in the shifted couplings.

Fix arbitrary admissible deletions and bits from the graph. First
join two draws independently given their full jet. Resample the iid
random numbers one residue class at a time modulo J, realizing the
intermediate centers by conditional sampling. The weight of each
class is <=1/J+2 tau^8 by monotonicity on either side. Thus the
active test, the two discrepancy tests and endpoint survival ensure
true common mass >=alpha-eta. Failure probability after this stage
is at most 10 J (h+6) sqrt(tau).

At every next removal, draw two states related by a Haar circle
move, split into J equal steps using a representative in [0,1).
This produces independent states given the next quotient, by Haar
disintegration over the current circle. Each intermediate state
still has the correct conditional law given Q. Use independent lifts
given states. For each small move the conditional letter
distributions at all offsets differ by <=M/J. For j=0 this is the
initial Lipschitz bound projected to the quotient, using commutation
with T there. For j>0 the action at n=0 is identity on evaluations,
and the same projection and commutation give zero difference.

Apply the representative argument (3) in descent.md using these
conditional laws, with previous failure probability e for independent
joining over the current state. In detail, offset representatives
have maximally coupled model letters and are otherwise sampled by
disintegration, independently of the original endpoints conditional
on the two states. Each original and its own representative are
independent given their common shifted state. At shifted offsets
use the previous induction assertion with its reserved radii, just
as in descent.md. Write d0=(h+3)tau. Conditional on the states and
original endpoints, the common active expectation sums to at least
alpha-eta/100-M/J except on mass tau. Original bit totals are each
within 3 tau of their means on surviving endpoints. The two expected
representative bit totals differ from those means in L1 by at most
2(h+6)tau together by invertibility of T. Likewise the expected
weighted representative mismatches have total at most 2 eta/1000
plus an excess of L1 <=4 sqrt(tau). This uses invertibility again,
so that the per-offset conditional means sum to the conditional
mean of the original weighted discrepancy. The other failure charges
in (3) have total expectation <=2e+2d0. Thus the next error is at most

    J [2d0+tau+4b(2(h+6)tau+4 sqrt(tau)+2e+2d0)]
    <=100 b J (e+(h+6)sqrt(tau)).

After at most h stages this is <=(200 b J)^h (h+6) sqrt(tau)<eta^2.
At the last quotient the joining is independent uniform empirical
sampling because Q was fixed. Extra stages cannot remove relations.
Each block therefore fails with probability <=5 sqrt(tau)<eta/32,
contradicting the strip implication. This proves (1).

## 4. The external envelope

For a nondecreasing integer function G with G(x)>=2^x write G^[k]
for k-fold composition. This section uses G as a bound function,
distinct from a nilpotent group denoted by the same letter earlier.
Specify three input bounds for all x>=2. Complexity x means degree,
dimension and rationality at most x as in Candela and Sisask,
Definition 2.5, and Lipschitz constant <=x on the adapted generators
as above for a marking observable. A periodic model function on Z/p
is P(g(n) Gamma) with a polynomial g whose projection is p-periodic.
We normalize g(0) to the identity by absorbing a bounded left
translation into P, using the unit fundamental box. Precisely, if g(0)=a gamma with a in
that box and gamma in the lattice, replace g by a^(-1) g gamma^(-1)
and P(y) by P(ay).

1. **Inverse.** For p>G(x), a real 1-bounded function on Z/p of
   U^k norm >=1/x, 2<=k<=x, correlates by at least 1/G(x) with
   a real 1-bounded periodic nilsequence of complexity <=G(x),
   normalized as above.
2. **One reduction.** For p>G(x), a periodic model of complexity
   <=x failing A-irrationality, A<=x, can be replaced without
   changing its values by one of complexity <=G(x) with strictly
   smaller sum of dimensions of the filtration groups.
3. **Progression counting.** For a periodic model of complexity <=x
   with G(x)-irrational orbit, and each length 1<=L<=x, the law of
   the model with independent letter draws along a uniform affine
   line (including slope zero) is within 1/x of the corresponding
   Haar jet word law in TV.

Here A-irrationality has exactly the meaning of Candela and Sisask,
Definition 4.7. These requirements **do have** a finite joint
envelope, as explained next. They concern bounded complexity at each
invocation, although complexity varies between invocations.

* For 1 use Manners, [arXiv:1811.00718v2](https://arxiv.org/abs/1811.00718v2),
  Theorem 1.1.2, and pull the nilmap back from Z/p to Z and lift
  by Proposition C.17. Take a real part after rotation. Theorem
  1.1.2 has no log p loss in dimension, inverse correlation, complexity
  or Lipschitz bound. Allow the large-prime threshold in G. Definition
  C.18 controls each generator. Definition C.5 bounds the integral
  commutator coordinates, which bound Mal'cev rationality as a
  function of complexity. Indeed by descending step sums one recovers
  Lie brackets from the group commutators by BCH, with further nested
  brackets in strictly higher step and rational universal coefficients.
  Equivalently, perform this triangular recovery modulo successively
  deeper steps. Only finitely many such data are possible.
* For 2 use Candela and Sisask,
  [arXiv:1212.3681v2](https://arxiv.org/abs/1212.3681v2),
  Lemma B.1. In their subnilmanifold basis the new generators are
  bounded rational linear combinations of the old, giving bounded
  Lipschitz constants by the product formula for exponentials.
* For 3 one can use their Theorem 4.1 restricted to the progression
  forms. To make the dependencies clear, here is a direct argument
  using only Green and Tao's quantitative Leibman theorem
  [arXiv:0709.3562v6](https://arxiv.org/abs/0709.3562v6),
  Theorem 8.6 on **equal-sided boxes**. The orbit

      (a,u) -> [n -> g(a+nu)]

  is polynomial in the jet group. In coordinates a step-i generator
  carries binomial coefficients of n of degrees <=i, each coordinate
  polynomial in a,u of total degree <=i. This suffices for the
  filtration by generator step, by the group property of polynomial
  maps. The jet group has an adapted rational basis given by those
  coordinate directions, by triangular multiplication, and its
  bracket constants use just the original brackets and multiplication
  of binomials. The orbit projected modulo lattice jets is p-periodic
  in each input. A discrepancy >1/x in TV yields a length-L word
  probability differing by >1/(x 4^L). This test is Lipschitz with
  bounded norm depending only on x, by the same product estimate as
  for Z and equivalence with the Mal'cev metric. Indeed changing by a
  product of generator steps costs at most the sum of the costs, and
  a Mal'cev cube displacement costs at most the number of generators
  times the sup coordinate displacement.

  Apply the theorem over boxes of side mp with m arbitrarily large.
  Periodicity preserves the discrepancy. A nonzero horizontal character
  from a finite bounded set recurs on arbitrarily large boxes. Its
  composition with the orbit must have all nonconstant binomial
  coefficients integral by the smoothness bound on those boxes.
  Thus it is integer-valued, since g(0)=1.

  To see the contradiction, lift this character to a real
  homomorphism H on the simply connected jet group, integral on
  lattice jets. Take the largest i where H is nonzero on some
  direction of step i (i>=1). For 0<=j<=i the function

      xi_j(h)=H([n -> h^(n^j)]),  h in G_i,

  is an i-level character. It is integral on the lattice, kills
  G_(i+1), and kills [G_a,G_c] for a+c=i by splitting the monomial
  n^j into degrees <=a and <=c and taking the bracket of the two
  jet directions. For a=0 use constant jets. Some xi_j is nonzero.
  All their complexities are bounded in terms of x by expanding
  n^j in binomials. In g(y)=product g_l^binomial(y,l), the terms
  l>i disappear under H and those l<i have lower total degree in
  a,u. The coefficient of a^(i-j) u^j in the top degree is
  binomial(i,j) xi_j(g_i)/i!. Taking mixed finite differences of
  orders i-j and j shows xi_j(g_i) is integral. This contradicts
  G(x)-irrationality for G chosen large enough. This proves 3
  without a general counting lemma for non-flag systems.

## 5. A finite rate formula in that envelope

Define

    U(x)=G^[G^[10](x)](x)
    V(x)=U^[G^[2](x)](x)
    P(b)=V^[G^[2](b)](b).

**All-marking reduction.** For every envelope satisfying 1 through
3, p>P(b) implies (1) without any assumptions on the marking.
For example, if G were eventually bounded by F_j for some fixed j,
where F_0(x)=2^x and F_(j+1)(x)=F_j^[x](x), one could take
F_(j+6)(b) for all sufficiently large b. Indeed each of the three
displayed operations raises the index by at most two, since two
iterations of F_(j+1) dominate F_j iterated F_j^[10](x) times for
large x. This growth-class example is **conditional**. Bounds with
constants written O_s(1) do not by themselves fund this substitution.

Here are the proof and the size accounting. Start with the constant
uniform probability vector as a predictor for the four one-hot
indicator functions f on Z/p. Use mean squared Euclidean error.
In each round start with a periodic predictor of complexity <=x,
initially x=b. Carry out the following steps.

* For current complexity allowance y>=x, set

      L*=L*(b,y),  t=t(b,y),  C0=100 L* 4^(L*) t^4.

  Demand G(C0)-irrationality. If it fails, apply input 2 at
  G(C0), increasing y to G^[2](C0), and repeat on the resulting
  identical predictor. At most x(x+1) reductions occur. Freeze the
  first successful predictor P at this allowance y, with M=y and
  the corresponding ladder. Denote its complexity bound by y also
  when no reduction was needed.
* Build a refined predictor P' starting at P. While some residual
  coordinate of f-P' has U^(L*-1) norm >=1/C0, take a positively
  correlating test from input 1 at C0. Add the test divided by G(C0)
  in that coordinate, projecting pointwise to the closed probability
  simplex. This decreases error by >=1/G(C0)^2 by expanding squares
  and using that projection cannot increase distance from f.
  Also require at stopping

      E <f-P', P-P'> <= 1/(10^9 b^2).

  If this fails, use the convex update toward P with step
  1/(2 times 10^9 b^2), decreasing error by at least
  1/(2 times 10^18 b^4), since the squared diameter is 2. Recheck
  both conditions. Error starts <=2, so there are at most 2G(C0)^2
  updates in total. The refined predictor is still a normalized
  periodic nilsequence on the direct product of the factors,
  with complexity <=G^[2](C0). Indeed dimensions add, bracket
  rationalities do not increase, and the Euclidean projection
  is nonexpansive. A single generator belongs to one factor only,
  and TV distance of four probabilities is at most Euclidean
  distance. A factor of two for the initial TV to Euclidean
  conversion suffices.
* If the error decrease from P to P' exceeds 1/(10^9 b^2),
  start a new round from P' with the new bound. Otherwise, expanding
  squares and using the stopping condition gives

      E ||P-P'||^2 <= 3/(10^9 b^2).

  Stop here. This happens in at most 2 times 10^9 b^2+1 rounds.

For clarity, each use of G^[2](C0) above costs at most U(y).
For y>=b>=65536, t<=G^[3](y), T<=G^[6](y) by substitution.
For a block with l preceding, its S, C, Z, V and L are all bounded
by G^[20](max(y,l)). For example put z=G^[6](max(y,l)), which
dominates t, B, h, b, J and l. Then H_min<=z^40, S<=z^(100z),
Z<=z^(1000z^2), and the V in the block is 4^(2S+1), giving the
claimed bound. Iterating over T blocks then forming C0 and applying
G twice takes at most 20 G^[6](y)+10 <= G^[10](y) iterations of G.
Thus a round fits in V(x), and all rounds in P(b). This bounds the
required prime thresholds as well as all parameters used inside
the rounds.

Finally compare length-L affine words for each L on the frozen
ladder. Allow slope zero at TV cost 1/p. Replace the true letters
by independent draws given the progression with probabilities P'.
For a specified word the difference is at most L/C0 by telescoping
and the generalized von Neumann inequality for the L distinct
progression forms. In this particular inequality apply Cauchy-Schwarz
once per other form, translating in its kernel direction. All these
directions move the distinguished form by a nonzero multiple of the
uniform translation parameter since p>L. This gives U^(L-1), bounded
by U^(L*-1). Thus TV cost is at most 4^L L/C0.

At the same progression couple the P' and P draws maximally and
independently across coordinates. The edit indicators are pairwise
independent by two-point uniformity of the affine map, with common
mean <=sqrt(3/(10^9 b^2))<eta/2000. The weighted edit test at a
uniform cyclic center fails with probability <=h (2000 b)^2 tau^8,
by variance, since the offsets are distinct. Input 3 at C0 then
replaces the P word by the Haar jet model at TV cost <=1/C0.
Gluing these couplings costs in total less than tau in the edit
test. Section 1 now applies, giving (1).

In particular the formula uses no rate of convergence for ergodic
averages and no compactness limit of stationary laws. The missing
part of a numerical all-prime cutoff is control of the envelope
as degree and dimension grow. The test for already coupled jet
models in Section 1 is independent of that issue.

For distinct three-word lists with at least A hits per word and
inclusive degree k, the same p>P(b) gives 3A<p+2k+80p/b. Indeed
factor out all c common hits from both differences against the first
polynomial. The n exact double hits give the three lines and
D=k-c, with v<=D/p by distinctness. Hence n<2D+80p/b by (1).
Count hits as at most p+n+2c. For a full coloring the conclusion
D/p>1/2-40/b likewise requires all three scalar differences nonzero,
since otherwise the constant vector in a single target line
would invalidate that statement.

## 6. A closed special case allowing adversarial edit locations

In contrast to Section 5 there is no external envelope in the next
corollary. Take M=2 in the ladder, L*=L*(b,2) and
C0=100 L* 4^(L*) t^4. Suppose a coloring can be changed at <=p/(4000b)
arbitrary positions to a coloring for which each of the four centered
letter indicators has U^(L*-1) norm <=1/C0. Then (1) holds for p>C0.
Indeed the new affine word is within 4^L L/C0 of the iid law of its
single-site letter frequencies, by precisely the preceding
Cauchy-Schwarz calculation allowing slope zero. The fixed edit mask,
at uniform affine arguments including slope zero, is pairwise
independent, so the same variance calculation applies. Couple the
edited empirical word to the iid law after drawing the original
affine map. Requiring nonzero slope on the original side only costs
1/p. This gives the criterion with trivial group.

This hypothesis is strong but nonvacuous. For an explicit existence
range let k=L*-1 and p>2^(10 k) (10 C0)^(2^(k+1)). Assign iid
uniform letters to the p sites. For one letter centered about 1/4,
the expected 2^k-th power of the U^k norm is <=4^k/p. All cube terms
with distinct vertices have mean zero and each pair of different
vertices collides with probability 1/p. By Markov and union bound
there exists a coloring with all four norms <=1/(2 C0), which
implies the stated empirical centering condition by the triangle
inequality and domination of the absolute mean. Any edit within the
allowance remains covered. This is a sufficient class, with no claim
that these uniformity hypotheses follow merely from the color counts.

## Checks

harmonic5.py exercises shear and the time-translation quotient on
noncommuting Heisenberg jets, the exact AP sampling identity, the
mixed-difference identity, and the parameter recurrences at reduced
scales. Harmonic5.lean checks the half-turn cancellation arithmetic,
a telescoping error budget and integer ladder constants. These checks
do not certify the external analytic theorems or the full proof in Lean.
