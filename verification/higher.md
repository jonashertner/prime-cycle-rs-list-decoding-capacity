# Fixed list sizes through a stationary dimension argument

**Scope.** This extension of band.md works in characteristic zero
and gives the qualified finite-characteristic estimates at the end.
All error terms below are uniform for fixed dimensions and fixed finite
constraint alphabets. The argument provides no effective starting prime.

## The result

Let $p$ tend to infinity through primes. Fix an integer $L\ge2$.
Let $L$ distinct polynomial messages of degree at most $k<p$ over
the cyclotomic field or over the complex numbers be compared with
any word on the full p-cycle. Write $S_i$ for the set of messages
hitting at site i. Then
$$
 \sum_i (|S_i|-1)_+\ \le\ (L-1)k+o(p).
$$
In particular $LA\le p+(L-1)k+o(p)$ if each member hits at least
A times. At limiting rate R, any fixed agreement $R+\epsilon$
with $\epsilon>0$ excludes L fits whenever
$L\epsilon>1-R$. The proof concerns list size only.

## Stationary dimension

Work on an ergodic probability space with invertible time shift T.
Each site i carries a subspace $U_i$ of $\mathbb C^m$, determined
by the state at time i. In the application only finitely many
subspaces occur. For $0<a<1$ let $S_a(U)$ consist of the square
summable vector sequences with Fourier support $[0,a]$ satisfying
$f(i)\in U_i$ for every i. Use the entire extensions of band.md.
Translation on the base translates the constraints and the sections.
For a measurable covariant family of closed subspaces V write
$$
 D(V)=\mathbf E\operatorname{tr} P_V(0,0),
$$
where $P_V$ is the orthogonal projection and the argument selects
the site block. Set $d_U(a)=D(S_a(U))$. These dimensions are unchanged
under passing to any stationary extension of the base.

Here are details of the dimension calculus. For any measurable
covariant family of bounded operators, the dimension of the
orthogonal complement of its kernel equals that of its closed
range. Apply polar decomposition and sum the squared entries of
the partial isometry in the block column at zero. Stationarity
makes the expectation equal to that of the row sum at zero,
by shifting each summand. All uses of this identity are for
uniformly bounded operators. The partial isometry is measurable
by regularizing the inverse square root on the initial space.
Projections on intersections are measurable by alternating projections.
Consequently imposing a family of extra equations costs at most
the dimension of its target, using the operator on the old space
and zero on its orthogonal complement.

Use $U^\perp$ for the pointwise **bilinear** annihilator.
Project the bandwidth-a space to the Hermitian complements of
the $U_i$ pointwise. The orthogonal deficiency of the range inside
that target consists of the sequences in the target with Fourier
support $[a,1]$. Complex conjugation carries these to
$S_{1-a}(U^\perp)$. Thus
$$
 d_U(a)-d_{U^\perp}(1-a)=ma-\mathbf E\operatorname{codim}U_0.       \tag{1}
$$

Let $t_U(a)$ be the rank of the family of entire sections over
the field of meromorphic functions, and P its meromorphic span.
Equivalently take the largest non-identically-zero minor on
finitely many sections. These data are measurable. Project the
countable standard basis onto the section space to obtain a
dense spanning family, and test its minors at a countable dense
set of real arguments. Evaluation and derivative evaluation at
each fixed argument are bounded on the band by the Fourier integral.
Choose a tuple with a nonzero maximal minor. Its vector of all
maximal minors defines P in projective coordinates. At a common
zero cancel the common order by taking the first nonzero derivative
vector. This gives a continuous plane $P(x)$ at every real x,
independent of the tuple by analytic continuation. The values of
every section belong to these planes. The rank is almost surely
constant by ergodicity. The plane can be encoded by its values
at rational arguments, with time shift acting by translation.
At rank zero take the zero plane.
For variable real x all these operations are jointly measurable.
Evaluation is continuous in x and in the section norm, as follows
from the integral. The order of the first nonzero derivative vector
is a countable measurable choice. Thus the moving grid below also
gives measurable target spaces and operators.

Every section of $S_{1-a}(U^\perp)$ annihilates P identically.
Indeed its bilinear product with any primal section has Fourier
density supported on $[0,1]$ by convolution, and all its integer
samples vanish. Uniqueness of Fourier coefficients gives zero
identically. In particular
$$
 t_U(a)+t_{U^\perp}(1-a)\le m.                                      \tag{2}
$$

## Exact bandwidth increments

For $h=1/b<a$ with b an integer,
$$
 h t_U(a-h)\ \le\ d_U(a)-d_U(a-h)\ \le\ h t_U(a).                   \tag{3}
$$
To prove the upper bound add an independent uniform phase
$z\in[0,b)$ moving by $z\mapsto z-1\bmod b$. Impose zeros on
$z+b\mathbb Z$. Store each sample at the integer immediately
below its argument. This is a covariant bounded operator because
sampling on the full translate of the integers is isometric by
Parseval. The target is supported on one residue class modulo b
with values in the corresponding $P(x)$, so has dimension
$t_U(a)/b$.

Its kernel on the section space is exactly
$(e^{2\pi i h x}-c) S_{a-h}(U)$, $c=e^{2\pi i h z}$, almost surely.
Indeed for $0\le t<h$ write $F_j=\widehat f(t+jh)$,
$0\le j<b$. Vanishing of the grid samples is equivalent by
Fourier uniqueness on that interval to
$\sum_j c^j F_j=0$ almost everywhere. Solve
$F_j=G_{j-1}-cG_j$ starting with $G_{-1}=0$. The sum forces
$G_{b-1}=0$, and backward substitution forces $G_j=0$ when
$t+jh>a-h$. This gives the claimed division, with square-integrable
quotient. The multiplier has no integer zero for nonintegral z,
so all pointwise constraints survive. Multiplication is covariant
up to a unit scalar under shift. Multiplying it also by the phase
$1/c$ makes it covariant, with the same image and zero kernel.
All statements about the range here are fiberwise. For each fixed
nonintegral z, the multiplier on the integers takes only finitely
many nonzero values, so the image is closed. The polar decomposition
identity needs no uniform bound on inverse norms as z varies.
The dimension identity proves the upper bound. Apply it to the
dual at $1-a+h$ and use (1),(2) for the lower bound.

Take any open interval of widths where both ranks in (2) are
constant. Such intervals exist inside every nonempty open interval
since both ranks are monotone in their respective bandwidths and
integer-valued. On it (3) gives exact increments for h as above.
Applying (3) also to the dual and using (1) gives equality in (2).
Fix $a-h,a$ inside this interval, and write $t=t_U(a)>0$.
Then the dual span is exactly the annihilator plane of P, as
meromorphic spaces and at every real argument by continuity.

Write P also for its sequence of integer planes. We have
$$
 d_P(a)=d_U(a)+\mathbf E\operatorname{codim}_{P(0)}(P(0)\cap U_0).
                                                                    \tag{4}
$$
Indeed imposing $U\cap P$ gives exactly the original sections.
The dual sections for $(U\cap P)^\perp$ therefore annihilate P
identically, by the bilinear argument. They are exactly the dual
sections for $P^\perp$. Subtract (1) for these two constraints.
Moreover $S_a(P)$ has meromorphic span P. It contains the primal
sections and annihilates the entire complementary dual span.

## Stability and the stationary factor

Suppose U and Q are jointly stationary on an ergodic base, with Q
having the law of the whole translated plane P. Use only the
integer fibers for constraints. Since $S_a(Q)$ has span Q almost
surely, if the two meromorphic planes differ almost surely then
$S_a(U\cap Q)$ has rank at most $t-1$. Thus by (3)
$$
 d_{U\cap Q}(a)\le d_U(a-h)+h(t-1)=d_U(a)-h.
$$
On the other hand, imposing U on the Q sections costs at most
$\mathbf E c(Q,U)$ where $c(Q,U)=\operatorname{codim}_{Q(0)}
(Q(0)\cap U_0)$. By (4) it follows that
$$
 \mathbf E[c(Q,U)-c(P,U)] < h\quad\Longrightarrow\quad P=Q
 \text{ almost surely}.                                           \tag{5}
$$
Equality of the whole planes is invariant. In particular for an
ergodic joining of two copies U,V, if $m\Pr[U_0\ne V_0]<h$,
take Q to be the plane from V. Then (5) applies since
$\mathbf E c(Q,V)=\mathbf E c(P,U)$.

Now assume the base is a product of a Bernoulli process B and a
totally ergodic inverse limit Z of nilsystems, and the constraints
come from a finite alphabet. Approximate $U_0$ within error
$h/(4m)$ by a function of one finite stage $Z_j$ and a block
of l Bernoulli coordinates. Couple two copies by taking independent
Z lifts given $Z_j$, and couple the Bernoulli coordinates by
independent resampling with probability $0<\theta<h/(4ml)$ at
each position. Use a block of size at least one. In almost every
ergodic component of this stationary joining the marginals are
the original ones by ergodicity. Likewise the Bernoulli pair has
its original joint law there since it is iid. The two approximants
differ with probability at most $l\theta$. Therefore (5) makes
the two planes identical almost surely.

This forces P to be measurable given $Z_j$ alone. To see this,
condition on $Z_j$ and on the first B copy outside any fixed finite block, and
on the event that every coordinate in the block is resampled.
That event has positive probability and is independent of the
first copy. Given these data, the block of the first copy and its
extra Z coordinates are independent of the entire second copy by
construction. The first plane is then independent of the second
and equal to it almost surely. Thus the first plane is measurable
given $Z_j$ and the outside coordinates. As the block grows this
implies measurability given $Z_j$, by independence of the Bernoulli
coordinates or the conditional tail law.

Descend on the nilpotent group of $Z_j$ as in band.md, Section 4.
Explicitly, let $G_0=G^\circ$, $G_{i+1}=[G,G_i]$. Suppose P is
already invariant modulo null sets under $G_{i+1}$. For $u\in G_i$
the plane $Q(z)=P(uz)$ is then equivariant under time shifts,
since u commutes with the shift modulo $G_{i+1}$. It has the same
law as P and lives alongside U on the original ergodic base.
For every possible letter W, the finite-valued function
$z\mapsto\operatorname{codim}_{P(z)(0)}(P(z)(0)\cap W)$ is
continuous under translation in $L^1$. Summing over the finite
alphabet gives $\mathbf E|c(Q,U)-c(P,U)|<h$ for u close to the
identity. By (5) P is invariant under these u, hence under the
connected group $G_i$. Reverse induction and total ergodicity
as in band.md give a deterministic plane function P. Its integer
fibers are then all the same fixed complex t-plane W by equivariance.
Consequently $d_P(a)=ta$ by Fourier projection on W. In particular
$$
 d_U(a)>0\quad\Longrightarrow\quad
       \mathbf E\operatorname{codim}_W(W\cap U_0)<ta.                \tag{6}
$$
Here a is an interior width as above.

## Returning to the prime cycle

Suppose the claimed list inequality fails by a fixed positive
fraction along a sequence. Pass to fixed $R=\lim k/p<1$ and
choose $R<c<1$ with the duplicate sum greater than $(L-1)cp$.
Take a minimal violating sublist among sublists of size at least
two and pass to a subsequence of
fixed size $m+1\ge2$. Denote its hit sets at the sites again by
$S_i$, now restricted to that sublist. Subtract the first message,
so the remaining m form a nonzero vector satisfying the rational
subspace constraints $U_i$ equating the entries indexed by $S_i$,
with entry zero treated as the fixed zero function.

For any fixed complex t-plane W with $t>0$, restrict the $m+1$
coordinate forms to W, including the zero form. Prefix each form
with a constant one. The resulting vectors span dimension $t+1$.
Choose a basis among them and group by last nonzero coordinate in
that basis. There are exactly $t+1$ nonempty groups. The rank on
a nonempty subset is at least the number of occupied groups by
triangularity, and its rank minus one is the rank of the differences.
Hence the total codimension on W is at least the total duplicate
count minus the within-group duplicate counts. Each group is proper,
so minimality bounds the latter sum by $(m-t)cp$. Thus
$$
 \sum_i\operatorname{codim}_W(W\cap U_i)>tcp.                        \tag{7}
$$

Use the same random affine reindexing, cylinder limit and projection
columns as in band.md, Section 3, with m entries. All arguments
there use only rationality of the constraints, except that here
the diagonal lower bound is $(\lfloor a_0p\rfloor-k+1)/(mp)$ for
any fixed $R<a_0<c$. A nonzero band solution of width $a_0$
therefore exists with positive probability. By the same strong
stationarity theorem, choose an ergodic component with existence
almost surely and with all symbol frequencies equal to their limits.
Thus (7) becomes $\mathbf E\operatorname{codim}_W(W\cap U_0)\ge tc$
simultaneously for every W, by the finite alphabet. Take an interior
width $a\in(a_0,c)$ for which (6) holds. Positive dimension follows
from existence since a stationary projection of trace density zero
vanishes at all sites almost surely. Now (6) contradicts (7),
proving the result.

## The underlying minimum formula

More generally, fix m and a finite alphabet of rational linear
subspaces of $\mathbb C^m$. Assign an arbitrary such constraint
$U_i$ to each site $\zeta_p^i$. Write d for the least degree of
a nonzero polynomial m-vector satisfying all constraints, allowing
degree p. Then
$$
 d=\min_{0\ne W\subseteq\mathbb C^m}
       \frac{\sum_i\operatorname{codim}_W(W\cap U_i)}{\dim W}
       +o(p).                                                       \tag{8}
$$
The minimum exists by finiteness of the possible integer profiles.
The upper bound even holds with the floor of the displayed minimum,
by dimension counting on W-valued polynomials. If the lower bound
fails by a fixed fraction, pass to a limit of $d/p$ and choose c
strictly between that limit and the limiting normalized minimum.
Then (7) holds for every nonzero W. The same projection argument
with $k=d$ yields exactly the contradiction above. Here rational
coefficients are used for the affine reindexing. Linear rank allows
passage from complex solutions to cyclotomic ones.

## Finite characteristic with controlled loss

For each letter fix integer equations defining its space, and let
B be a positive integer bounding the squared Euclidean lengths of
their rows. At characteristic $\ell\ne p$ interpret those very
equations at one primitive p-th root. Write $d_\ell$ for the new
minimum and $b_0$ for the size of the subgroup generated by
$-1,\ell$ in $\mathbb F_p^*$. For $d>0$,
$$
 d_\ell\le d,\qquad
 p^{m d(d-1)/2}\ell^{b_0(d-d_\ell)}
                   \le (Bd)^{md(p-1)/2}.                            \tag{9}
$$
Indeed rank cannot increase upon reduction. At degree cap $d-1$
take a nonzero square minor of size md. The rows have squared
norm at most Bd at every complex embedding. Changing powers to
$(X-1)^j$ in each of the m column blocks forces the displayed
power of p in its absolute norm. At each of the $b_0$ conjugate
or reversed roots, multiplying a minimal finite-field solution
by successive powers gives at least $d-d_\ell$ independent kernel
elements. The local rank-loss argument of transfer.md, Section 1,
gives the remaining factor, proving (9). If $d=0$ then $d_\ell=0$.

For any fixed $C>0$ under $\ell^{b_0}\ge p^{C(p-1)}$, (9) yields
$$
 d-d_\ell\le
 \frac{m d}{2C}\left(\frac{p-d}{p-1}+\log_p B\right)
 \le \frac{mp}{8C}+o(p).
$$
The second step uses $d(p-d)\le p^2/4$ and fixed B. For the list
application $B=2$ suffices. The resulting bound is
$$
 \sum_i (|S_i|-1)_+\le (L-1)\left(k+\frac{(L-1)p}{8C}\right)+o(p).
$$
Otherwise take a fixed c strictly between the limiting normalized
quantity $k/p+(L-1)/(8C)$ and the limiting duplicate count divided
by $(L-1)p$, on a subsequence with strict gap. Minimal-sublist
selection gives (7). Then (8) forces $d\ge cp-o(p)$ and (9)
gives $d_\ell\ge cp-mp/(8C)-o(p)>k$ since $m\le L-1$, impossible.
This result has no effective starting prime and makes no claim for
arbitrary small characteristic.

## Whole nullity profile

The same argument gives more than the first degree. Let $\nu_p(k)$
denote the complex kernel dimension at cap $0\le k<p$. Uniformly
over these k and all markings from a fixed finite rational alphabet,
$$
 \nu_p(k)=
 \max_{W\subseteq\mathbb C^m}
 \left((k+1)\dim W-\sum_i\operatorname{codim}_W(W\cap U_i)\right)
 +o(p),                                                            \tag{10}
$$
where W may be zero. The dimension count gives the lower bound
with no error.

To check the upper bound, take a subsequence with all letter
proportions converging and $k/p\to a<1$. Apply the projection
column extraction of band.md using these k and a uniformly chosen
coordinate l. Keep l in the limit, independent of the letter
process. If v is the limiting column and $z=v_l(0)$, then
$0\le\|v\|^2\le z\le1$ by the projection identity before the limit
and finite partial sums after it. Since v belongs to the limiting
section space, Cauchy-Schwarz against the projection of the unit
vector at $(0,l)$ gives $z^2\le z(P_{S_a(U)})_{0l,0l}$.
Consequently $\limsup \nu_p(k)/p$ is at most the averaged stationary
dimension (choose the subsequence attaining the limsup).

On each typical ergodic component choose regular widths decreasing
to a. For each such width b, either the dimension is zero or (4)
and the descent give the exact dimension
$b\dim W-\mathbf E\operatorname{codim}_W(W\cap U_0)$ for some
constant W. By monotonicity the dimension at a is at most the
maximum of these expressions at a, including W zero. The maximum
is continuous in bandwidth and proportions since only finitely many
integer profiles occur. Proportions agree on almost every component.
This proves the claim, also for $a=0$ by vanishing bandwidth.
For $a=1$ use the full interpolation dimension
$\sum_i\dim U_i$ as upper bound and take $W=\mathbb C^m$ in (10).
The subsequence argument gives uniformity.

