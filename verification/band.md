# Bandwidth and arbitrary punctures

**Asymptotic theorem over the cyclotomic field.** Uniformly over all
partial three-colorings of the prime cycle, the least degree of a
nonzero interpolation pair is within $o(p)$ of the elementary upper
bound. The proof uses genuine Fourier bandwidth, the two-transitive
affine Galois action, and a structure theorem of Frantzikinakis.
See cutoff.md for a terminating finite-window search.

## 1. Statement

Let p run through odd primes. Mark n of the sites $\zeta_p^j$ by
three distinct lines in a two-dimensional vector space, leaving
all other sites blank. Use the rational lines $F=0$, $G=0$, $F-G=0$
by a fixed projective change of coordinates. Put $v=\max_i n_i$
for the largest class. Write d for the least degree cap on a nonzero
polynomial pair satisfying these constraints over $\mathbb Q(\zeta_p)$.
Both values may vanish at a site. A constant projective ratio is
allowed in the definition of d. The theorem is
$$
       \min(n/2,n-v)-o(p)\le d\le\min(\lfloor n/2\rfloor,n-v).       \tag{1}
$$
The upper bounds follow by dimension and by a constant direction times
a vanishing product, respectively. For every fixed $\eta>0$ the lower
bound with error $\eta p$ holds for **every** marking for all
sufficiently large primes. The degree-feasibility matrix is over
the cyclotomic field, so scalar extension to the complex numbers
does not change d.

For a pair with all three polynomials $F,G,F-G$ nonzero the cap D
is at least v by root counting, hence
$$
                          2D\ge n-o(p).                              \tag{2}
$$
Indeed if $v>n/2$ this is immediate. This is the version used for
three distinct messages. The order of normalization in (2) is p,
so a relative estimate in n requires a positive density of marks.

## 2. The analytic uniqueness property

For $0<r<1/2$ let a band-limited sequence on the integers have
square-summable values and Fourier transform supported in $[0,r]$
on the unit circle, using a negative sign for the transform.
It has the entire extension
$$
 f(z)=\int_0^r e^{2\pi itz}\widehat f(t)\,dt .
$$
After multiplication by $e^{-\pi irz}$ its modulus is bounded by
$C e^{\pi r|\Im z|}$ by Cauchy-Schwarz. The determinant of two
such pairs, similarly centered, has that bound with $2r$.
The centering exponential preserves zeros.

Use symmetric densities on the integers. A nonzero entire function
bounded by $C e^{\pi b|\Im z|}$ cannot vanish on a set of lower
density greater than b. Center Jensen's formula at a real nonzero-value
point. The mean log modulus at radius L is at most $\log C+2bL$.
If a subset of integer zeros has lower density greater than $a'>a>b$,
the Jensen integral of the zero count divided by the radius is at
least $2aL-O(1)$, since moving the center a bounded amount loses
only a bounded number of integer sites and the count eventually exceeds twice a times the radius. This is impossible.

In particular, suppose two marked sequences admit nonzero pairs of
bandwidth r, with active density $\alpha>2r$ in the first sequence.
If they disagree at upper density strictly below $\alpha-2r$, the
determinant vanishes identically. The pairs have the same meromorphic
projective ratio. For a single sequence admitting such a pair define
its prediction Y at an integer by canceling the lesser order of
vanishing of its two entries and taking the resulting projective line.
Keep the three distinguished lines as three symbols and code every
other value by a fourth symbol. This sequence is unambiguous by
the determinant argument applied at zero disagreement.

The same separation holds for **predictions**. If two such Y sequences
differ at upper density less than $\alpha-2r$, they are identical.
At any active site of the first where predictions agree, either one
pair vanishes, or the first has its prescribed direction and the
second has that very direction. An agreement of two fourth symbols
at an active site forces the first pair to vanish. Thus the determinant
again has zeros of density greater than $2r$.

## 3. Getting a nonzero pair in a stationary limit

Suppose (1) fails by a positive fraction on some sequence of primes.
Pass to limits $d/p\to d_*$, $n/p\to\alpha$, $v/p\to v_*$ and
$n_i/p\to\alpha_i$. Fix $d_*<r<\min(\alpha/2,\alpha-v_*)$.

Use uniform affine reindexing $j=b+ai$ in the exponent field,
$a\ne0$. Along a subsequence take a cylinder limit of the random
mark sequences, extended periodically to the integers. Finite
alphabets and a diagonal subsequence suffice. Call the resulting
process X. Its law is invariant under shift and under subsampling
$i\mapsto ki$ for each fixed positive integer k, since eventually
$p\nmid k$. In the terminology of Frantzikinakis it is strongly
stationary. At every two distinct sites its symbols are independent,
since the finite samples were without replacement. Thus frequencies
of each symbol on both rays equal the specified limiting proportions
almost surely. For instance apply the variance bound to lengths
$j^2$, use Borel-Cantelli, and sandwich between consecutive squares.
This does not require ergodicity of X.

Every affine reindexing has a pair of degree d. In fact if the
old pair is evaluated at $\zeta^{b+ai}$, apply the coefficient
automorphism $\zeta\mapsto\zeta^{a^{-1}}$ to the equations and
rescale the variable by $\zeta^{b/a}$. The three lines are rational.
Take the space of all complex pairs satisfying the constraints with
frequencies $0,\ldots,\lfloor rp\rfloor$. Its dimension is at least
$\lfloor rp\rfloor-d+1$ by multiplying by successive powers of the
variable. Coefficient and sample dimensions agree by injectivity.

Use the orthogonal projection onto this space in the two copies of
the p-site sample space with counting norm. Averaged over the order
and a uniform choice of the two coordinates, its diagonal at zero
has expectation at least $(\lfloor rp\rfloor-d+1)/(2p)$ by translation
invariance. Keep the corresponding column of the projection. It
has norm at most one. Center the p indices at zero and extend the
column by zero beyond them. Joint subsequential limits exist in
the product of the coordinate disks and symbol spaces. They retain
the local equations. The limiting squared norm is at most one by
testing finite sums, and the diagonal entry has positive expectation.
Thus a nonzero limiting pair exists with positive probability.

The limiting columns are band-limited. The discrete band projection
kernel at a fixed offset j tends by Riemann sums to
$\int_0^r e^{2\pi ijt}\,dt$. On nonzero centered offsets its modulus
is at most $1/(2|j|)$ by the geometric series and the sine chord.
For any fixed output site the part of the projection outside cyclic
distance L has norm against a unit column at most
$(\sum_{j>L}1/(2j^2))^{1/2}$. Passing the finite-window identities
to the limit and then sending L to infinity gives the continuous
Fourier projection identity on $\ell^2$. In particular the stationary
law of the symbols gives positive probability to the existence of a
nonzero band-limited pair. The auxiliary column itself need not
be stationary.

## 4. A rigid factor of the limiting process

Use N. Frantzikinakis, [The structure of strongly stationary systems,
Theorem 6.6](https://arxiv.org/abs/math/0403453) (theorem numbering
in version 1). Almost every shift-ergodic component of a strongly
stationary system is isomorphic to the product of a Bernoulli system
and a totally ergodic inverse limit of nilsystems. The definition
applies here by the coordinate-zero algebra and the stride invariances
proved above. The decomposition refers to the **symbol law**.
It makes no independence claim about the columns of the projections.

The event of admitting a nonzero band-limited pair is measurable.
Indeed take the weakly compact metrizable unit ball in the band
subspace, impose all site constraints and require the modulus of a
specified entry at an integer to be at least $1/j$ for some positive
integer j. Each projection to the symbol space is compact. A countable
union gives the event. To test for a predicted line at an integer use
also a specified common vanishing order, a lower bound on the first
nonzero derivative vector and the line constraint on this vector.
These evaluations are continuous linear functionals by the Fourier
integral. Taking countable unions gives measurability. Shift invariance
of existence and equivariance of Y follow by translating the entire
extensions.

Choose an ergodic component on which existence holds almost surely,
the symbol frequencies hold almost surely and the quoted product
representation applies. This is possible by positive probability and
invariance. Work henceforth on this component. Put
$\Delta=\alpha-2r>0$. Two typical realizations whose X names differ
at upper density below $\Delta$ have identical predictions by Section 2.
Also, distinct predicted names themselves have disagreement of upper
density at least $\Delta$. Both statements hold for **every pair**
in a common full-measure set, which matters for singular couplings.

### Finite-stage reduction

Represent the component by an iid two-sided process B and an independent
inverse limit Z. The case of a trivial factor is allowed. Approximate
$X_0$ with error probability $<\Delta/4$ by a finite-valued function
of one finite-stage nilfactor $Z_j$ and a finite block of B. Such
cylinder functions approximate by generation of the product sigma
algebra. By the ergodic theorem, on a full set the error density along
the shift is $<\Delta/4$. Two points in this set with the same
$Z_j$ point and Bernoulli coordinates agreeing outside any finite
interval have identical predictions. Their approximating names differ
at only finitely many positions.

For every positive integer L, take two conditionally independent copies
given $Z_j$ and the coordinates of B outside $[-L,L]$. They satisfy
this comparison almost surely. Hence the conditional law of $Y_0$
is a point mass. Consequently $Y_0$ is measurable with respect to
$Z_j$ alone. For example, given $Z_j$, it is independent of every
finite Bernoulli block by taking L large enough, and it is already
measurable given $Z_j$ and all of B. Thus $Y_i=f(T^i z)$ on the
finite nilsystem $Z_j=G/\Gamma$, $Tz=az$, for a finite-valued f.
Under its invariant Haar probability, almost all base points admit
a typical lift by disintegration. Keep that full set, so the second
separation statement applies to every two of their f names.

### Descent on the nilpotent group

Here G is a nilpotent Lie group with a discrete cocompact subgroup
$\Gamma$. It need not be connected. Define $H_0=G^\circ$ and
$H_{j+1}=[G,H_j]$ as the group generated by these commutators.
All are connected, since for each fixed g the commutators with the
connected $H_j$ form a connected set containing the identity.
Nilpotence ends the series at the trivial group. We prove in reverse
order that f is invariant modulo null sets under each $H_j$.

Assume invariance under $H_{j+1}$. For a fixed $u\in H_j$ and almost
every z, simultaneously for all integer i,
$$
                        f(T^i u z)=f(u T^i z),
$$
because the discrepancy is left multiplication by $[a^i,u]=a^iua^{-i}u^{-1}$.
By ergodicity, the disagreement density between the f names of
$uz,z$ equals $\Pr[f(uz)\ne f(z)]$ almost surely. This probability
tends to zero with $u\to1$, by continuity of translation in $L^1$
(approximate the finitely many indicators by continuous functions
on the compact space). For each u sufficiently near the identity
it is below $\Delta$. Separation now forces equality of the names
almost surely and hence invariance. A neighborhood generates the
connected group $H_j$. This argument takes null sets separately for
each group element and requires no closedness of the commutator groups.

The $G^\circ$ orbits are open, hence form a finite partition of the
compact space. They are permuted by T, so total ergodicity leaves
only one orbit. An almost everywhere translation-invariant function
on this transitive homogeneous space is constant almost everywhere.
Indeed integrate the invariance over Haar measure on $G^\circ$ with
a strictly positive integrable density and use Fubini. The image at
each point is equivalent to the homogeneous volume measure, as the
stabilizers are discrete. Thus the prediction is constant along
almost every trajectory.

## 5. Contradiction and consequences

If the constant symbol is a distinguished line, at least
$\alpha-v_*$ of the sites are active with a different line.
For the fourth symbol all active sites disagree. At every such site
both entries of the band-limited pair vanish, since a nonzero vector
would give the prescribed direction. This forces a nonzero entry to
vanish at density at least $\alpha-v_*>r$, contradicting Section 2.
This proves (1) and (2).

For full markings, $D/p\ge 1/2-o(1)$ uniformly for three nonzero
differences. In particular every constant strictly below $1/2$,
including $4/9$, holds for all sufficiently large p. The proof needs
no invariant of a class partition. For partial markings the correct
normalization is by n when $n/p$ stays bounded below, and the additive
error in (2) is uniform even without that restriction.

For three distinct messages of degree at most k, let s count sites
where all three fit the word and let n count sites where exactly two
fit. Divide two differences by the common product of the s site
factors. The three nonzero differences now have degree at most
$D=k-s$ and satisfy the n marks. Thus, uniformly in s and n,
$$
                 3A\le p+n+2s\le p+2k+o(p).                        \tag{3}
$$
No hypothesis on $1-n/p$ is needed. With limiting rate
$R\in(1/4,1)$, every fixed agreement fraction strictly above
$(1+2R)/3$ excludes a third fit for sufficiently large primes.
The endpoint is strictly below $\sqrt R$, since
$(2\sqrt R-1)(\sqrt R-1)<0$. At rate $1/2$ this gives every fixed
agreement fraction above $2/3$. This is a list-at-most-two statement.
Exact equality remains open in this argument. See higher.md for the extension to every fixed list size.

This argument uses complex analytic bandwidth, an external structure
theorem, and subsequence compactness. A separate argument in cutoff.md gives a computable
modulus for (3) without a practical complexity bound. The finite certificate and the effective
cubic estimate use different arguments.

