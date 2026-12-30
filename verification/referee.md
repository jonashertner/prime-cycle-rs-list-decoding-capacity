# Referee checks on the stationary dimension proof

I checked the arguments in the original band, higher and cutoff notes.
I found no counterexample or missing hypothesis that invalidates the
characteristic zero conclusion for **each fixed list size**. Below I
give the most delicate deductions explicitly, including a second route
to the needed dynamical representation. Both routes use substantial
theorems from ergodic theory. This is a mathematical review, with no
claim of formal verification, priority or a computed cutoff.

## 1. Which process is strongly stationary?

Take a uniform affine map $i\mapsto b+ui$ with $u\ne0$ modulo $p$.
In characteristic zero a matrix of rational site constraints at
cyclotomic points has the same rank over the cyclotomic field and
over any extension. Applying $\zeta\mapsto\zeta^{u^{-1}}$ to the
equations at $b+ui$ and rescaling the polynomial variable by
$\zeta^{b/u}$ preserves the degree cap and nullity. Plain permutation
of a band of sampled values would fail to justify this step.

Only the law of the **letters** is used for the structural input.
Its cylinder limit is stationary and unchanged under $i\mapsto qi$
for each positive integer $q$, since $p\nmid q$ eventually. This
is exactly Definition 3.1 and the sequence space criterion following
it in [Frantzikinakis, version 1](https://arxiv.org/abs/math/0403453v1).
The coordinate algebra generates under all shifts. Theorem 6.6 there
is stated for almost every shift ergodic component and gives a direct
product of a Bernoulli system and a totally ergodic pro-nilsystem.
Section 6.1 allows a nilpotent Lie group with a discrete cocompact
subgroup. The projection column used in compactness has no such
invariance requirement. Applying strong stationarity anew to a single
shift component would be unjustified.

There is a useful weaker route. On **every** strongly stationary law
and for a letter indicator $g$ at zero, the projections
$$
 E(g\mid\mathcal I_{T^q}),\qquad E(g\mid\mathcal I_T)
$$
have the same $L^2$ norm. Indeed the two empirical averages have the
same law at every finite length by dilation. Their limits are nested
orthogonal projections and hence agree almost surely. Shift and take
a countable intersection. All residue classes of every modulus have
the same limiting letter frequencies along almost every trajectory.
This property passes to almost every member of any decomposition as
a mixture of stationary laws. In the prime limit, the letters
sampled at two distinct positions have the joint distribution
of two draws without replacement before passage to the limit. Thus
the limiting two positions are independent and the empirical variance
for each indicator is at most $1/(4N)$ at length $N$. The limiting
frequencies are the same deterministic vector on almost every component.
For the cutoff proof, component dependent frequencies obeying the
specified caps suffice.

## 2. A weaker structural input with a separate derivation

It suffices that the law on a finite alphabet be a mixture of laws
realized as factors of products of a two-sided iid process and an
**ergodic** inverse limit of nilsystems. Here is an independent
derivation, to isolate the dependence on the cited Theorem 6.6.
This section may be skipped when using that theorem.

Use [Host and Kra, Annals of Mathematics 161 (2005)](https://doi.org/10.4007/annals.2005.161.397),
especially Lemma 4.3, Corollary 4.4, Section 4.6, Theorem 10.1 and
the argument of Section 12. On an ergodic system their increasing
factors $Z_s$ are inverse limits of nilsystems. Their seminorm
$\|f\|_{U^{s+1}}$ vanishes precisely for bounded $f$ with
$E(f\mid Z_s)=0$. We use real functions.

For clarity, the following version with signed nonzero distinct
integers $a_1,\ldots,a_s$ follows from the same argument even when
powers of $T$ are nonergodic. If $|f_i|\le1$, put
$$
 A_N=\frac1N\sum_{n=1}^N\prod_{i=1}^s T^{a_i n} f_i .
$$
For each $j$ the bound
$\limsup_N\|A_N\|_2\le C_{\mathbf a}\|f_j\|_{U^{s+1}}$
suffices. For $s=1$ the square of the limiting norm is the average
of $\int f_1 T^{a_1 h}f_1$ in $h$ by the mean ergodic theorem.
Cauchy-Schwarz and the average of the squared correlations give the
bound with $C_{\mathbf a}=|a_1|^{1/4}$. For $s>1$, apply Hilbert space
van der Corput to the summands. In each averaged correlation at
lag $h$, subtract $a_l n$ from the exponents with $l\ne j$.
The $l$th product is then independent of $n$ and bounded by one.
The induction bound for the remaining $s-1$ slopes $a_i-a_l$
controls the absolute limiting upper bound by
$C\|f_j T^{a_j h} f_j\|_{U^s}$. Average over $h$ and use the
power mean inequality with exponent $2^s$. The seminorm recursion is
$$
 \lim_{H\to\infty}\frac1H\sum_{h=1}^H
 \|f T^h f\|_{U^s}^{2^s}
 =\|f\|_{U^{s+1}}^{2^{s+1}} .
$$
It follows from the cube definition and the mean ergodic theorem as
in Section 12 of Host and Kra. The nonnegative average restricted to
steps $a_j h$ costs at most a factor $|a_j|$ before taking the
$2^s$ root, using shift invariance for a negative sign. This gives
the asserted bound after taking the last square root.

Consequently projecting the inputs to $Z_s$ changes $A_N$ by
$o_{L^2}(1)$, by telescoping and scaling. The projected averages
converge in $L^2$ by approximation on a single finite nilsystem with
bounded continuous functions. For these functions apply Theorem B.3
as stated in Host and Kra to the translation
$(t^{a_1},\ldots,t^{a_s})$ on the product nilmanifold, starting at
each diagonal point. Here $t$ is the translating element. Bounded
convergence and the uniform telescoping $L^2$ estimate give the
general case. Thus each limit belongs to $L^2(Z_s)$.

Now work on the original possibly nonergodic law $\mu$. These averages
converge there by the $L^2$ Cauchy criterion on its ergodic components
and bounded convergence. Fix a single Borel representative for each of the countably many
limits with rational cylinder inputs, and let $\mathcal D_0$ (written
$\mathcal D$ below) be the uncompleted Borel invariant sigma
algebra generated under shifts by these fixed representatives,
so a Borel version of $p_g = E_\mu(g\mid\mathcal D_0)$ restricts
cleanly to $Z_\infty(\mu_\omega)$ without null-set-completion ambiguity. More explicitly it is closed under $T$ and $T^{-1}$,
with no requirement that individual functions be fixed by $T$.
This family of generators is countable. For almost every component
all these limiting functions restrict to functions on
$Z_\infty=\bigvee_s Z_s$. Indeed for each generator one can pass to
a subsequence having summable squared $L^2(\mu)$ errors and then use
componentwise convergence. Arbitrary bounded inputs still give limits
in $L^2(\mathcal D)$ by uniformly bounded cylinder approximation.

Let $\tau_q$ be the stride map. Pullback by $\tau_q$ maps
$L^2(\mathcal D)$ into itself, since on the generators it multiplies
every slope and outside shift by $q$ and replaces cylinder inputs by
cylinder inputs. For $g$ an indicator of the letter at zero, write
$p_g=E_\mu(g\mid\mathcal D)$. The pullback is isometric and fixes $g$,
so $p_g\circ\tau_q$ attains the same best approximation error as $p_g$
in this subspace. Hence $p_g\circ\tau_q=p_g$.

For distinct integer positions $b_i$ this gives
$$
 \int\prod_i T^{b_i}g_i\,d\mu
 =\int\prod_i T^{b_i}p_{g_i}\,d\mu .
$$
In each telescoping term dilate all positions by $n$, which preserves
the integral, then shift by $-nb_j$ to put the difference
$g_j-p_{g_j}$ at zero. Average over $n$. The remaining factors
have distinct nonzero slopes and their average converges in
$L^2(\mathcal D)$. Orthogonality gives zero, also for an empty product.

Thus the original law is obtained by drawing a base point with law
$\mu$ and, at each time independently given the base, sampling the
letter with probabilities $p_g(T^i x)$. Disintegrate the **base**
over its shift ergodic components. On almost every such component
the probabilities are $Z_\infty$ measurable, by countability of the
generators. An independent sequence of uniform variables realizes
these draws. Each resulting output law is ergodic because the iid
factor is weakly mixing and the base component is ergodic. This proves
the weaker representation. No simultaneous choice of nilmanifold
coordinates over the component parameter is needed. One can define
the mixtures first using the measurable functions $p_g$ on the
original base and then work one component at a time.

## 3. Stationary trace and the endpoint issue

Use the section spaces $S_a(U)$ of the higher list proof for
constraints $U_i\subseteq\mathbb C^m$. Set $S_0=0$ and let $S_1$
be all square summable admissible sequences. For a closed covariant
family $V$ use $D(V)=E\operatorname{tr}P_V(0,0)$. If $J$ is the
partial isometry of a bounded covariant operator, then
$$
 E\sum_j \|J(j,0)\|_{\rm HS}^2
 =E\sum_j \|J(0,-j)\|_{\rm HS}^2 .
$$
Each summand matches by stationarity and nonnegativity permits the
infinite sum. These are the initial and final dimensions. Regularize
an operator $A$ by $A(A^*A+\epsilon I)^{-1/2}$ and take strong limits
for measurable polar decomposition. Alternating projections handle
intersections. This calculation needs stationarity only, including
on the auxiliary space with a moving grid. Trace zero forces the
whole projection to vanish almost surely by checking the countable
unit basis and shifting the diagonal.

Write $d(a)=D(S_a(U))$. For $0\le a<b\le1$ projection from $S_b$
onto the frequency strip $(a,b]$ has kernel $S_a$, so
$$
 0\le d(b)-d(a)\le m(b-a).
$$
This settles continuity at the endpoints too. For any constant
complex subspace $W$ write
$c(W,U)=\dim W-\dim(W\cap U)$. Imposing the constraints on the
$W$ valued band costs at most $E c(W,U_0)$. On the ergodic models
of Sections 1 or 2, with equal progression frequencies as there,
the full identity is
$$
 \boxed{\displaystyle d(a)=\max_W\{a\dim W-E c(W,U_0)\}}
 \qquad(0\le a\le1).
 \tag{A}
$$
Include $W=0$. The upper bound still needs the following argument.
On a mixture one must average componentwise maxima, unless the
frequency vectors agree.

## 4. Testing the rank increments

The annihilator $U^\perp$ here is bilinear. The orthogonal complement
of the pointwise projection range **inside its target** consists of
sequences in the Hermitian complements with frequencies $[a,1]$.
Conjugation converts this to $S_{1-a}(U^\perp)$. This proves
$$
 d_U(a)-d_{U^\perp}(1-a)=ma-E\operatorname{codim}U_0 .
 \tag{B}
$$
Moreover any primal and dual sections have identically zero bilinear
product. Its Fourier density is a convolution on the real line
supported on $[0,1]$, with all integer Fourier coefficients zero.
The density is absolutely continuous, so there is no ambiguity from
the endpoints. Thus the meromorphic ranks satisfy $t+t^\vee\le m$.
Projection of the countable unit basis and taking linear spans gives
a dense test family. A nonzero minor is detected at a rational real
argument and persists under small perturbations of the sections.
Common orders of zeros in the maximal minors can be removed by taking
the first nonvanishing derivative vector. This yields a continuous
plane $P(x)$ at all real $x$ by closedness of the Grassmannian.
The construction is measurable and tuple independent by analytic
continuation. The plane as a whole is determined by its rational
values. These considerations justify treating equality of two whole
planes as a measurable invariant event on a joining.

For $h=1/b<a$ and $a<1$ the inequalities to check are
$$
 ht_U(a-h)\le d_U(a)-d_U(a-h)\le ht_U(a).
 \tag{C}
$$
In the upper bound the shift moves a uniform $z\in[0,b)$ by $-1$
modulo $b$. Sampling at $x=z+bn$, stored at $\lfloor x\rfloor$, is
bounded by Parseval on the entire shifted unit grid. The trace of
its target is $t_U(a)/b$, since site zero is occupied with probability
$1/b$ and all occupied fibers have that rank.

For a sample kernel vector put $F_j=\widehat f(t+jh)$, $0\le t<h$,
$0\le j<b$, and $c=\exp(2\pi i h z)$. Fourier uniqueness on $[0,h]$
gives $\sum c^j F_j=0$ almost everywhere. Solving
$F_j=G_{j-1}-cG_j$ from $G_{-1}=0$ forces $G_{b-1}=0$. If
$t+jh>a-h$, all the $F_l$ for $l>j$ vanish, so backward substitution
gives $G_j=0$. The quotient has finite $L^2$ norm by this finite
recursion. The multiplier $\exp(2\pi i h x)/c-1$ is covariant and
on integer sites takes finitely many nonzero values for each
nonintegral $z$. It preserves the constraints in both directions,
has closed range fiberwise, and identifies $S_{a-h}$ with this
kernel up to an irrelevant scalar. The inverse norms need no
uniform bound in $z$. Polar decomposition now gives the upper bound.
Subtract the dual upper bound at $1-a+h$ in (B) and use
$m-t_{U^\perp}(1-a+h)\ge t_U(a-h)$ for the lower one.

The ranks on an ergodic base are deterministic at any fixed width.
Both integer valued monotone functions admit a common dense union of
open intervals of constancy, with only finitely many exceptional
points. At any width $a$ in such an interval choose $h$ as above
with $a-h$ in the same interval. Both increments are exact by (C),
so (B) forces $t+t^\vee=m$. This step uses two widths at a time and
requires no simultaneous uncountable choice of typical outcomes.
The dual plane is then the entire annihilator. Since
$S_a(U\cap P)=S_a(U)$, every dual for $U\cap P$ annihilates $P$
identically, and conversely any dual for $P$ is a dual for
$U\cap P$. Applying (B) twice gives
$$
 d_P(a)=d_U(a)+E c(P(0),U_0).
 \tag{D}
$$
Also $S_a(P)$ has precisely span $P$, by containment of the primal
sections and annihilation by the complementary dual span.

## 5. Singular couplings and descent

Assume $t>0$ and use an ergodic joining with another whole plane $Q$
of the same law as $P$. If $P\ne Q$ almost surely, then the sections
of $U\cap Q$ have meromorphic rank at most $t-1$ since each belongs
to both spans. By (C) their dimension at $a$ is bounded above by
$d_U(a-h)+h(t-1)=d_U(a)-h$. Imposing $U$ on the $Q$ sections instead
gives a lower bound $d_P(a)-E c(Q(0),U_0)$. Thus by (D)
$$
 E\big[c(Q(0),U_0)-c(P(0),U_0)\big]<h
 \quad\Longrightarrow\quad P=Q\ \text{almost surely}.
 \tag{E}
$$
The test is one sided. For the plane from a second copy $V$ of $U$
it suffices that $m\Pr(U_0\ne V_0)<h$. An average over a general
joining would be insufficient, since a small component with large
disagreement could be hidden.

Realize the letters on the ergodic product in Section 1 or 2.
Approximate $U_0$ in probability to error $<h/(4m)$ using one finite
nilfactor and a Bernoulli block of length $l\ge1$. With the weaker
representation, approximate first on $Z_s$ for a large $s$ and then
on a finite stage of that factor. Couple the two lifts independently
given the common nilfactor, and resample each iid coordinate
independently with probability $0<\theta<h/(4ml)$. On almost every
ergodic component of this coupling both single-copy marginals and
the joint iid process including the resampling flags retain their laws.
This follows from extremality of each ergodic marginal. Equality of
the common nilfactor also persists. The union bound gives disagreement
less than $2h/(4m)+l\theta<h/m$ on each such component, regardless
of any remaining dependence. Hence the planes agree by (E). Integrating over the ergodic
decomposition yields $P^{(1)} = P^{(2)}$ almost surely under the full
resampling coupling.

For a fixed finite block condition on the positive probability event
that all its coordinates were resampled. The first copy's law is
unchanged. Given its outside iid coordinates and the common nilfactor,
the first lift and inside coordinates are then independent of the
second copy. Equal independent variables in a standard Borel space
are constant almost surely under the conditional law. Hence the first
plane is measurable given the common nilfactor and the outside iid
coordinates. This holds for all finite blocks. It implies conditional
independence of the plane from every finite iid block given the
nilfactor. Since it is already a function of the nilfactor and the
whole iid process, it is measurable given the nilfactor alone.

Write this factor as $G/\Gamma$ with translation by $t_0$.
Starting from $H_0=G^\circ$, put $H_{j+1}=[G,H_j]$. Each is
connected since commutators with any fixed element form a connected
set through the identity and finite products generate the subgroup.
Nilpotence gives termination. If the plane function is invariant
modulo null sets under $H_{j+1}$, then for each fixed $u\in H_j$
its translate $Q(z)=P(uz)$ is equivariant, by commuting $u$ past
each integer power of $t_0$ modulo $H_{j+1}$. It has the same law.
The finite sum over letters $W$ of the $L^1$ translation differences
of $c(P(z)(0),W)$ tends to zero as $u$ tends to the identity.
This bounds the absolute cost difference in expectation even when
$U_0$ is dependent on $z$. Apply (E) on the original ergodic base
for each such $u$. A neighborhood generates $H_j$. This argument
uses a separate null set for each $u$, without requiring a
simultaneous pointwise statement.

The open $G^\circ$ orbits form a finite partition of the compact
space. On each orbit the invariant plane function is almost everywhere
constant, by integrating translations against a positive integrable
Haar density and using Fubini. The pushforward from any point is
equivalent to volume on its orbit because the stabilizer is discrete.
Ergodicity makes the permutation of the orbits a single cycle, say
of length $q$. Total ergodicity would give $q=1$.

For arbitrary $q$ the integer plane sequence is periodic with a random
phase in a fixed cycle $W_0,\ldots,W_{q-1}$ of $t$ dimensional planes.
Writing $\pi$ for the component letter frequencies, Section 1 gives
$$
 E c(P(0),U_0)
 =\frac1q\sum_{j=0}^{q-1}\sum_V\pi_V c(W_j,V).
$$
Indeed average along the trajectory residue by residue. There is a
small extra issue in this weaker route. For varying integer fibers
one cannot simply write $d_P(a)=ta$. The required **upper bound**
follows by applying (C) to the frozen constraint process $P$ at
widths at most $a$. Every section of $S_b(P)$ for $b\le a$ belongs
to $S_a(P)$, so its rank is at most $t$. Step down from $a$ by equal
steps $1/N$ until a remainder in $(0,1/N]$ is left. Its dimension
is at most $m/N$. Letting $N$ grow gives $d_P(a)\le ta$.
Now (D) bounds $d_U(a)$ by the average of the expressions
$a\dim W_j-\sum_V\pi_V c(W_j,V)$, hence by the maximum in (A).
Rank zero is immediate.
Continuity from Section 3 and the finite set of integer cost profiles
extend (A) to all widths. This completes the independent route.

## 6. Can dimension escape in the finite limit?

Let $\nu_p(k)$ be the dimension of the finite polynomial solution
space at $0\le k<p$. Evaluation is injective. For each affine
reindexing let $R$ be the sample space projection, choose
$l\in\{1,\ldots,m\}$ uniformly and independently, and take
$v=R e_{0,l}$ and $z=v_l(0)$. Translation invariance and the rank
preservation of Section 1 give
$$
 E z=\frac{\nu_p(k)}{mp},\qquad \|v\|^2=z\in[0,1].
$$
Pad the centered cyclic interval by zero. Along a subsequence with
$k/p\to a$ and convergent letter proportions, retain the index $l$,
letters and columns in the joint weak limit on a compact countable
product. The sample equations are closed. Finite sums show
$\|v\|^2\le z$, with equality potentially lost. At any fixed offset
the band kernel tends to $\int_0^a e^{2\pi ixt}\,dt$ for integer
offset $x$. At nonzero centered cyclic distance $j$ the modulus is
at most $1/(2j)$ by summing the geometric series. Thus the tail
against a unit column beyond distance $M$ is at most
$(\sum_{j>M}1/(2j^2))^{1/2}$ by Cauchy-Schwarz. Pass to the limit
first on fixed windows, then let $M$ increase. The limiting column
belongs to $S_a(U)$, including at $a=0$ and $a=1$.

For the limiting section projection $P_S$,
$$
 z^2=|\langle v,P_S e_{0,l}\rangle|^2
 \le z\langle P_S e_{0,l},e_{0,l}\rangle .
$$
This gives the needed diagonal inequality even for $z=0$. The index
remains independent of the letters, which determine $P_S$. After
averaging it follows that every subsequential limit of
$\nu_p(k)/p$ is at most the stationary trace. By (A) and the common
letter frequencies $\pi_V$ this trace equals
$$
 \max_W\left(a\dim W-\sum_V\pi_V c(W,V)\right).
$$
In the other direction restricting the polynomial coefficients to
$W$ gives the exact finite lower bound
$$
 M_p(k)=\max_W\left((k+1)\dim W-\sum_i c(W,U_i)\right).
$$
There are finitely many profiles $(\dim W,(c(W,V))_V)$ for the
fixed alphabet and ambient dimension. Thus $M_p(k)/p$ tends to
the same maximum on the selected subsequence. A putative positive
normalized discrepancy along any sequence would survive extraction,
which proves the claimed uniform $o(p)$ for all cap and letter choices.
No union of exceptional null sets indexed by all complex subspaces
is taken.

Set $\delta_p=\min_{W\ne0}\sum_i c(W,U_i)/\dim W$. Dimension gives
$d\le\lfloor\delta_p\rfloor$ for the first nonzero degree, allowing
$d=p$. If $d\le\delta_p-\epsilon p$ along a subsequence, use
$k=d+\lfloor\epsilon p/2\rfloor$. Multiplying a minimal vector by
successive powers yields at least $k-d+1$ independent vectors while
$M_p(k)=0$ for all sufficiently large $p$. This contradicts the
nullity estimate. Merely finding a one dimensional kernel without
enlarging the cap would give no such contradiction.

For the three lines, $\delta_p=\min(n/2,n-v)$ where $v$ is the
largest color count. With each of $F,G,F-G$ nonzero, root counting
also gives $D\ge v$. This recovers $2D\ge n-o(p)$ in all cases.
It also provides a check on the separate scalar proof. In that
proof Jensen's integral has upper slope $2b$ for a centered function
bounded by $C\exp(\pi b|\Im z|)$, while integer zeros of lower
symmetric density greater than $b$ force a larger slope. Apply it
to determinants with $b=2r$ and single entries with $b=r$. Equality
of two fourth symbols at an active site forces the first pair to
vanish there. Thus the claimed separation applies also to pairs
drawn from a singular coupling on the full set where the analytic
conditions hold.

## 7. Fixed lists and degree normalization

For a sublist $J$ put $D(J)=\sum_i(|S_i\cap J|-1)_+$. A macroscopic
violation for a fixed $L$ permits a fixed $c$ between the limit of
$k/p$ and the limiting full duplicate count divided by $(L-1)p$.
The latter is at most one. Choose a minimal sublist with
$D(J)>(|J|-1)cp$ and pass to a fixed size $m+1$. Singletons have
zero duplicates. Subtract the first message, so the $m$ differences
form a nonzero polynomial vector satisfying the equality constraints.

For each $t$ dimensional $W\ne0$ restrict the coordinate forms
including the zero form to $W$, and prepend $1$ to each. Their span
has dimension $t+1$ since subtracting the zero form's vector recovers
the coordinate restrictions. Group by last nonzero basis coordinate
using a basis chosen from this family. There are $t+1$ nonempty
proper groups $J_g$. On any nonempty hit subset, selecting one
representative per occupied group gives linearly independent vectors.
Subtracting one selected vector shows that the rank of all differences
on the subset is the augmented rank minus one. Hence
$$
 \sum_i c(W,U_i)\ \ge\ D(J)-\sum_g D(J_g)
 > mcp-(m-t)cp=tcp.
$$
Empty hit sets contribute zero to both sides of the site comparison.
The first degree formula gives $d\ge cp-o(p)$, contradicting $d\le k$.
The finitely many sublist sizes and hit patterns depend only on $L$.
Consequently for each fixed $L\ge2$ the error in
$$
 \sum_i (|S_i|-1)_+\le(L-1)k+o(p),\qquad
 LA\le p+(L-1)k+o(p)
$$
is uniform over words, cap and distinct messages. This proof gives
no uniformity in growing $L$, no conclusion at an exact agreement
threshold and no algorithm for producing the list.

## 8. A separate check on the fixed list transfer

The passage through affine automorphisms requires characteristic zero.
For the controlled reduction of the higher list proof, fix the same
integer equations defining each letter before and after reduction.
Suppose their row squared lengths are at most $B$ before inserting
the monomials. At a chosen primitive root in characteristic
$\ell\ne p$, rank cannot increase on reduction, so the first degree
$d_\ell$ is at most $d$. If $d=0$ this suffices. Otherwise at cap
$d-1$ the selected nonzero square minor has all $md$ columns.
Changing the basis in each block to $(X-1)^j$ shows its absolute
norm is divisible by $p^{md(d-1)/2}$. Hadamard bounds that norm
above by $(Bd)^{md(p-1)/2}$.

At each root in the orbit generated by Frobenius and inversion,
the same reduced first degree occurs. Inversion uses
$f(X)\mapsto X^e f(X^{-1})$ at the chosen cap $e$ on every entry.
Any solution of degree $d_\ell<d$ yields $d-d_\ell$ independent
kernel vectors at cap $d-1$. Since all columns were retained,
the minor loses at least this much rank. Each distinct Frobenius
orbit represents one prime above $\ell$ with residue degree equal
to its orbit size. Local elimination makes at least $d-d_\ell$
rows divisible by the uniformizer. Thus the norm is also divisible
by $\ell^{b_0(d-d_\ell)}$, with $b_0=|\langle-1,\ell\rangle|$
modulo $p$. Counting the same Frobenius orbit twice when inversion
stays in it would give an invalid extra factor.

If $\ell^{b_0}\ge p^{C(p-1)}$ with fixed $C>0$, then $d\le p$
and taking logarithms gives
$$
 d-d_\ell\le
 \frac{md}{2C}\left(\frac{p-d}{p-1}+\log_p B\right)
 \le\frac{mp}{8C}+o(p).
$$
For list constraints $B=2$ suffices. In a putative violation of
the bound $(L-1)(k+(L-1)p/(8C))+o(p)$ for total duplicates,
choose $c$ as in Section 7 with lower endpoint raised by
$(L-1)/(8C)$. The selected sublist then has
$d_\ell\ge cp-mp/(8C)-o(p)>k$, since $m\le L-1$. This verifies
the conditional loss, with no unconditional conclusion about
small characteristic.

## 9. Scope of the rational cutoff

The original two-coordinate cutoff is a termination argument.
For $0<\eta\le1$ and $M=\lceil4/\eta\rceil$, a violation
$n-2D\ge\eta p$ has $v\le D$ and falls in the bin
$a=(\lfloor MD/p\rfloor+1)/M$. Since $D/p\ge a-1/M$, it satisfies
$n/p\ge\alpha_0=2a+\eta-2/M>2a$. Thus only bins with
$\alpha_0\le1$ need testing. The chosen rational spectral bound
$\lambda$ has positive slack on both sides, so refined elementary
series bounds suffice.

For radius $M'$ and $p>2M'$, after demodulation the frequencies
may be half integral multiples of $1/p$. Their **differences** are
integral multiples of $1/p$, so the full block orthogonality used
for the Laplacian norm remains valid. The stencil of order $s$
uses only sites of the given window on its restricted output.
The weights sum to less than one after accounting for the
$\lambda^{2s}$ estimate. Hence the local quadratic form is at most
$2z$ on a projection column. The expected sum of the two local
diagonal upper bounds is at least $r-a$ by rank amplification.
Sampling without replacement gives the stated variance bound and
the affine order satisfies each listed stride identity.

In the reverse direction, restricting vectors to smaller windows
can only decrease the quadratic form, so the diagonal upper bounds
decrease with window size. On an unbounded sequence of feasible
windows the limiting law retains the lower expectation bound at
every fixed radius. Bounded convergence gives positive probability
that at least one diagonal bound stays positive. On that event take
unit form vectors with the corresponding central coordinate bounded
away from zero and pass to a diagonal limit. This is a nonzero
admissible square summable vector satisfying
$\|\mathcal L^s f\|_2^2\le s(s+1)\lambda^{2s}$ for all $s$.
Any positive Fourier mass on a region with multiplier at least
$\lambda+\epsilon$ contradicts these bounds as $s$ grows.
Remodulating places the support in a fixed band of width
$b<\alpha_0/2$. The one-sided frequency tests and Birkhoff give
component active density $\alpha\ge\alpha_0$ and largest color
frequency $v_*\le a$. Formula (A) gives zero dimension there since
$b<\min(\alpha/2,\alpha-v_*)$. The zero trace property rules out
the positive probability event. Existence is measurable by the
section projection and the countable unit basis.

Finally a finite rational row matrix whose column hull misses the
nonnegative orthant has a strictly separating nonnegative functional.
Approximate it by nonnegative rational coefficients and clear
denominators. This justifies the exhaustive multiplier search in
the ideal unbounded resource model. The original two-coordinate
search gives no practical runtime estimate or numerical threshold,
and its implementation alone does not certify arbitrary list sizes.
The separate small prime enumerations and computer certificates
are outside the scope of this review.
