# An effective half bound from short windows

**Characteristic zero, structured colors.** This result concerns
degree caps on pairs, with arbitrary common zeros. It includes the
sixth-root exception of v2. It does not assume the centered corrections
are nonzero, and does not assume that a reduced Padé pair lifts.

Take any integer $s\ge3$ and put
$$
 \delta=2^{-s},\quad l=s+8,\quad b=1024l+1,\quad
 H=2^{2s+23}l^2,\quad R=2Hl,\quad M=2R+1.
$$
Let $h\mid p-1$ be divisible by three. Split the values of an
order-$h$ character $\chi$ into three groups of equal size. Color
$x\in\mathbb F_p$ by the group containing $\chi(f(x))$, where
$f$ is a rational function over $\mathbb F_p$ with at most $t$
distinct finite zeros and poles altogether over the algebraic closure.
At each such exceptional site in the prime field choose any color.
For each prime $a\mid h$ require some finite zero or pole to have
order not divisible by $a$. Then
$$
 \boxed{\quad p\ge (t+1)^2 h^{3M}
 \quad\Longrightarrow\quad D> (1/2-2^{-s})p.\quad}           \tag{1}
$$
Here a nonzero pair of polynomials over the complex numbers of degrees
at most $D$ must take the assigned three projective directions at the
sites $\exp(2\pi i x/p)$. Both entries may vanish. Any three distinct
directions work by a fixed change of basis.

For fixed $h,t$, (1) gives an effective error
$O_{h,t}(p(\log\log p)^{3/2}/\sqrt{\log p})$. Indeed if $s$ is
the largest usable integer, failure at $s+1$ bounds $\log p$ by
a constant times $4^s(s+9)^3$, and validity at $s$ bounds $s$ by
a constant times $\log\log p$. The cutoff in (1) is very large.
Section 5 gives smaller cutoffs specifically to beat $11/27$.
All theorems about primes in this file take $p$ prime. The analytic
window lemma itself works at composite lengths too.

## 1. Window lemma

For a cyclic word of length $p>M$, choose a center uniformly and
read the $M$ consecutive letters from offset $-R$ to $R$. If this
law is within $\delta/16$ in total variation of independent uniform
ternary letters, then $D>(1/2-\delta)p$.

Here is the proof. Assume the contrary. Write
$U(z)=(F,G)(\exp(2\pi i z/p))$ for the polynomial pair, using
coordinates in which the three directions have slopes the three cube
roots of unity. Distinct unit representatives have absolute determinant
$\sqrt3/2$. We will find many centers where changes in a small
middle interval hardly affect the directions, except at sites that
can each be charged to a root. This conflicts with independent letters.

### Strip bookkeeping

Use the horizontal strip $|\Im z|<H$. Its positive Green function
with pole at zero, normalized to singularity $-\log|z|$, is
$$
 G_H(z)=\log|\coth(\pi z/(4H))|.
$$
This follows from the disk map $\tanh(\pi z/(4H))$. In particular
$G_H(x+iy)\le G_H(x)$ by the formula for the squared modulus.
Let $K(x)=G_H(x)/(\pi H)$, with $K(0)=+\infty$.
It decreases on the positive ray and has integral one. More precisely
its Fourier transform at angular frequency $\xi$ is
$\tanh(H\xi)/(H\xi)$ with continuous value one at zero. To see
this, transform $-\Delta G_H=2\pi\delta_0$ in the real direction.
The even solution vanishing at $\pm H$ has value
$\pi\tanh(H\xi)/\xi$ on the midline by its derivative jump there.

Write $\mathcal B_i$ for strip harmonic measure acting on boundary
data at real $i$. Use periodic boundary data and ordinary convolution
on the line with periodically repeated input. We use the following
facts about the strip. A scalar exponential polynomial $V(z)$ in
$\exp(2\pi i z/p)$ obeys
$$
 \mathcal B_i\log|V|-\log|V(i)|
    =\sum_{V(z)=0,\ |\Im z|<H} G_H(z-i)
$$
if it has no boundary zeros and $V(i)\ne0$. Zeros count with
multiplicity, including all periodic copies. Subtract their Green
potentials from the harmonic extension defect. The difference is
harmonic with zero boundary data on the compact periodic cylinder,
and the sum converges away from poles by exponential decay. For an
upper bound on $\log|V(i)|$ we may keep only a subset of zeros and
replace boundary data by any continuous majorant, even with boundary
zeros, by the same maximum principle. For a finite set of zeros we
may use all periodic copies or weaken the estimate by dropping copies.

Choose a scalar unit functional $v$ and let $V=vU$. Almost every
choice has $V\not\equiv0$ and no zeros on the strip boundary unless
the pair has common boundary zeros. To avoid that proviso, in all
boundary arguments factor the polynomial gcd out of $U$ first,
using the residual vector for log **ratios**. A scalar factor with
boundary zeros gives the same equality above at interior nonzeros.
Indeed its finitely many boundary singularities per period are
integrable logarithms. Moving a boundary root from strictly outside
to the boundary gives convergence in boundary $L^1$ by the local
bound by a constant plus $|\log|x-x_0||$, and hence convergence of
the harmonic extensions at every interior point. The same limiting
argument or a decreasing continuous majorant works for the inequality.
The residual vector never vanishes simultaneously. Its boundary
directions form a finite union of smooth curves per period, of area
zero on the projective line.

Put
$$
 Y_i=\mathcal B_i\log(\|U\|/|V|)/(\pi H).
$$
One choice of $v$ has $p^{-1}\sum_i Y_i\le 1/(2\pi H)$ over integer
sites. Indeed for a uniform complex unit functional and any fixed
nonzero vector the squared projection fraction is uniform on
$[0,1]$ (normalize two independent standard complex Gaussians).
Thus the expected logarithm is $1/2$, and the integrands are nonnegative.
Fix such a choice. Let $\nu$ put a unit mass at the real part of each
root of $V$ inside the strip, with repetitions. It is periodic with
at most $D$ masses per period. At each site with no root projection
within $1/4$ we have
$$
 C_i=\frac{\mathcal B_i\log\|U\|-\log\|U(i)\|}{\pi H}
        \le Y_i+(K*\nu)(i).                                      \tag{2}
$$
This follows from the scalar formula and $\|U(i)\|\ge |V(i)|$.
No uniform lower bound for $\|U(i)\|$ is needed.

### Low defect and few roots at the same centers

Let $a(t)=\nu([t-b/2,t+b/2])/b$ and $w=K*a$. Their period
averages both equal $\rho=\nu([0,p))/p\le 1/2-\delta$.
For $c=1/2-\delta/2$ and $\psi=(c-w)_+$ we claim
$$
                 \int a\psi\le\int w\psi\le c\int\psi .           \tag{3}
$$
Integrals are over one period. Indeed the inverse multiplier for
$K$ is $H\xi\coth(H\xi)$. The partial fraction expansion of
$z\coth z$ gives it as
$$
 1+2\sum_{j=1}^\infty
      \left(1-\frac{(\pi j/H)^2}{(\pi j/H)^2+\xi^2}\right).
$$
The multiplier subtracted in the parentheses is convolution by the
even probability density $J(x)=(\pi j/(2H))e^{-\pi j|x|/H}$.
Each integral $\int (w-J*w)\psi$ is nonpositive by symmetrizing,
since $(w(x)-w(y))(\psi(x)-\psi(y))\le0$. The partial sums applied to
$w$ converge to $a$ in $L^2$ by Fourier domination by the absolute
Fourier coefficients of $a$. This proves (3).

In particular at most $5/6$ of the $\psi$-mass lies where
$a\ge3/5$. Since $\psi\le1/2$ and its mean is at least $\delta/2$,
a uniform real center $t$ has probability at least $\delta/6$ of
$w(t)<c$ and $a(t)<3/5$ simultaneously.

### One cost bound on the entire middle interval

Let $j$ be the nearest integer to $t$, resolving ties arbitrarily.
Take the middle $b-2$ sites centered at $j$. Their distance to $t$
is at most $b/2-1$. Exclude any of these sites within $1/4$ of a
root projection. On $a(t)<3/5$ there are fewer than $3b/5$
excluded sites because they charge distinct roots inside the defining
interval of $a(t)$. Put $K_0(x)=\min(K(x),K(1/4))$. At all retained
sites, $K*\nu=K_0*\nu$. For every $|i-t|\le b/2$,
$$
 (K_0*\nu)(i)\le w(t)+(U_b*\nu)(t),\qquad
 U_b(x)=K_0((|x|-b/2)_+)-K_0(|x|+b/2).
$$
This compares the largest capped value to the smallest capped value
in the averaging interval. Direct integration gives
$\int_{\mathbb R} U_b\le2bK(1/4)$. Thus the mean over $t$ of
$(U_b*\nu)(t)+\sum_{|i-t|\le b/2} Y_i$ is at most
$$
 bK(1/4)+b/(2\pi H)
 \le b(4l+1)/(3H) < \delta^2/1000 .
$$
Here $\coth z\le1+1/z$ for $z>0$, $\log(8H)\le4l$ and
$b\le1025l$. All logarithms without subscripts are natural.
Markov's inequality excludes probability at most $8\delta/1000$
for this sum exceeding $\delta/8$. Hence with probability greater
than $\delta/8$, the block admits a retained set missing fewer
than $3b/5$ middle sites, with
$$
                         C_i<1/2-3\delta/8                         \tag{4}
$$
at every retained site. Round to integer centers. A fraction greater
than $\delta/8$ of centers have at least one such certificate, since
rounding preserves the uniform distribution. Fix one per such center.

### Common exterior forces a prediction

Compare two certified windows with the same letters off their
middle interval. At any common retained middle site $i$, if the
letters are different, translate the two pairs to put that site
at zero and take their cross determinant. It is nonzero there with
absolute value $\sqrt3/2$ times the two vector norms. It vanishes
at all integer offsets $n$ with $2b\le |n|\le R-b$. Applying
the strip inequality to this determinant with the product of the
boundary norms as majorant gives
$$
 C_i+C'_{i}\ge \sum_{2b\le |n|\le R-b}K(n)
                       - \frac{\log(2/\sqrt3)}{\pi H}.              \tag{5}
$$
The right side exceeds $1-\delta/4$. Indeed the sum dominates
$2\int_{2b}^{R-b}K(x)\,dx$. The omitted center contributes at most
$4b(1+\log(8H))/(3H)<\delta^2/250$, by integrating
$\log(1+4H/(\pi x))$. The tails contribute at most
$4\exp(-(R-b)/H)\le4\cdot2^{-l}$, since for $x\ge H$ we have
$\log\coth(\pi x/(4H))\le4e^{-x/H}$. Finally $1/(3H)<\delta/64$.
This contradicts (4).

Thus for a given exterior all certified windows use the same letter
at each middle location where retained. Complete these predictions
arbitrarily at never-retained locations. Every certified middle
word is within Hamming distance $3b/5\le5(b-2)/8$ of this one word.
Under independent uniform letters and conditional on the exterior,
Hoeffding's inequality bounds the probability of this ball by
$\exp(-(b-2)/288)<\delta/64$, since $2/3-5/8=1/24$.
This test set is a union of exterior-dependent balls. Its empirical
probability exceeds $\delta/8$, contradicting the total variation
hypothesis. This proves the window lemma.

## 2. From characters to windows

For offsets $-R,\ldots,R$ consider the law of $M$ character values
from a uniform starting point, filling exceptional sites by some
corresponding character values. Any nontrivial Fourier coefficient
of this law is a normalized character sum on
$\prod_i f(X+i)^{k_i}$ with $0\le k_i<h$ and some $k_i\ne0$.

This rational function is not an $h$-th power up to constants.
Choose a prime $a\mid h$ such that the minimum $a$-adic order of
the $k_i$ is below that of $h$. Divide the exponents by this
common $a$-power and work modulo $a$. In an additive translation
orbit of a finite root or pole of order nonzero modulo $a$, the
nonzero multiplicities have a cyclic gap of length greater than
$M$, since $p>Mt$. Cut the orbit inside this gap to unwrap it.
Convolution with the reversed exponent word of length $M$ is
nonzero over $\mathbb F_a$ by the product of the first nonzero
entries, with no wraparound. Restoring the common power proves
the assertion.

Clear negative orders modulo $h$ by multiplying by an $h$-th
power to get a polynomial with at most $Mt$ distinct roots and
at least one multiplicity not divisible by $h$. The usual Weil
multiplicative character sum bound gives magnitude at most
$(Mt-1)\sqrt p$ before normalization, and restoring the exceptional
entries costs at most $2Mt$. Thus Fourier inversion bounds total
variation from independent uniform character values by
$3Mt h^M/\sqrt p\le3M h^{-M/2}<\delta/16$. The last estimate uses
$M\le 2^{M/4}$ for $M\ge16$. Grouping values into three equal
classes only decreases total variation. This proves (1).

## 3. Sixth roots, errors and propagation

For $p=6q+1$ let $x\ne0$ have label given by
$x^q+\mu x^{-q}$ in $\mathbb F_p$, with $\mu$ a nonsquare in
the cyclic group of sixth roots. The three fibers pair the roots
$s$ and $\mu/s$. These are balanced groups for $h=6,f(X)=X$.
The proof concerns interpolation at **cyclotomic** arguments.
It requires no lift of their numerical values from $\mathbb F_p$.
An affine change of exponents preserves feasibility by a cyclotomic
automorphism after sending the three directions to rational lines.

For any coloring, if there are $e$ wrong or missing marks then
multiplying the pair by their vanishing product costs at most $e$
degrees. For the sixth-root family one can do better. Ignore the
center and count $e$ exceptions among the $6q$ noncentral sites.
If $D+e<3q$, the primitive projective ratio fits **every**
noncentral marking.

Indeed one may first choose a cyclotomic solution by linear algebra
on the correct subset, using rational target directions. For every
sixth power in the exponent field its Galois action preserves all
six cosets. The original and conjugate solutions have at least
$6q-2e>2D$ shared correct marks. Their cross determinant is zero,
so after gcd removal the ratio is invariant under these coefficient
automorphisms. Correctness of the ratio is consequently constant on
each coset. If it misses $w$ cosets, the canceled degree $a$ has
$a+e\ge wq$. A constant ratio is impossible since it misses at least
$4q$ sites. Each color has at most $D-a$ correct sites of the
primitive ratio by the polynomial root bound. Hence
$D+e\ge(w+\lceil(6-w)/3\rceil)q$, which is at least $3q$ if
$w\ge1$. This proves the claim. The center costs at most one extra
degree. Thus for possibly corrupted marks
$$
 D\ \ge\ \min\{3q-e,\ D_{\rm full}-1\},
$$
where $D_{\rm full}$ is the minimum homogeneous degree with all
the nominal marks and any chosen center. The same proof works for
the three cosets of the cubic character.

## 4. Small-prime falsification

Before calculating the constants, sixth.py tested every applicable
prime from 7 through 307 by exact split-prime rank. At each one the
minimum degree on the $p-1$ noncentral sites is **exactly**
$(p-1)/2$. Upper bounds are by the number of unknowns. Lower bounds
use the row reduction in the script. Divide each of the two entries
by the forced products for its own zero color and impose equality
on the remaining color. Full column rank modulo a split prime
implies it in characteristic zero. All nonsquare choices of $\mu$
are equivalent because rescaling the sixth roots changes $\mu$ by a
square. The sweep makes no claim of exact half degree beyond 307.

## 5. A smaller finite cutoff via closed walks

The following direct bounds on $D/p$ hold strictly whenever
$p\ge T^2$, with a full coloring including any center.

| Colors | $T$ | Lower bound | Filter coefficients |
|---|---:|---:|---|
| Cubic character | $10^8$ | $4092/10000$ | $6,10,10,10,10,10,6$ |
| Sixth-root pairing | $3\cdot10^{11}$ | $4082/10000$ | $6,10,10,10,10,10,6$ |
| Sixth-root pairing | $2\cdot10^{14}$ | $4179/10000$ | $6,8,9,8,8,9,8,6$ |

Use the first three sections of v1 character.md in the pinned v2
archive for the Jackson comparison and independent moments.
Here are all changes to the argument. Let $P$ project onto frequencies
$1,\ldots,m$, $m=(p-1)/2$, let $S=2P-I$ and let $C$ be diagonal
with entries the three cube-root slopes. If $D<m$, a pair
$F=CG$ on the sample grid gives $m-D$ independent kernel vectors
in the range of $P$ for $(I-P)CP$, by shifting $G$ up by frequencies
$1,\ldots,m-D$. Nonzero $G$ is forced by the nonzero-pair condition
and the degree bound. Hence the block rank $r\le D$, also true if
$D\ge m$. Use this block directly, so the commutator rank $2r$
does not incur a Hankel conversion loss.

A sixth-root slope can be assigned as follows. Identify $x^q$ in
the order-six group with a complex character $u$ of order six,
and $\mu$ with $v$. On $u^3=1$ use $u^2$. On $u^3=-1$ use
$(v/u)^2$. Thus it is
$$
           (u^2+u^5+v^2 u^{-2}-v^2u)/2 .
$$
Its nontrivial powers modulo three each have character expansion
of absolute coefficient sum two with no constant term. For cubic
character slopes the corresponding sum is one.

Put $n=2^{30}$ in the Jackson comparison. The path length $2k$
is at most 14 here, so $4kn<p$. Path contributions balanced
modulo three remain exactly one before step weights. On an unbalanced
path combine all visits to the same integer offset first. As in v1,
odd and even positions correspond to disjoint offsets. There is
at least one nonzero exponent modulo three. After expanding the
corresponding powers, every resulting product has a nontrivial
character at some distinct offset, and Weil bounds the discrepancy
in the average over starting positions by
$$
              2k\,a^k/\sqrt p,\qquad
     a=1\text{ for cubic and }a=4\text{ for sixth}.
$$
Indeed each term costs at most $(2k-1)/\sqrt p+2k/p$ with the
center corrected, and $2k\le\sqrt p$.

For **all** closed $2k$-step paths together, the absolute step
weights sum to at most the secant number $E_{2k}$. Drop the
Jackson multipliers of absolute value at most one and allow
all odd steps with weight $2/(\pi |j|)$. The returning weight
is the constant coefficient of the $2k$-th power of the series
$$
 \frac{2}{\pi}\log|\cot(\theta/2)|.
$$
Indeed first damp the coefficients by $v^{|j|}$ for $0<v<1$.
The resulting series is $(2/\pi)\log|(1+ve^{i\theta})/
(1-ve^{i\theta})|$. The returning weights converge by monotonicity,
while the integrals converge by domination for $v\ge1/2$ by a
constant times $1+|\log |\sin\theta||^{2k}$. At uniform angle the
limiting variable $Z$ has moment generating function
$$
  \mathbb E\exp(wZ)=\frac2\pi\int_0^\infty
              \frac{u^{2w/\pi}}{1+u^2}\,du =\sec w,
              \qquad |w|<\pi/2 ,
$$
by $u=|\cot(\theta/2)|$ and Euler's beta integral.
Consequently the moments are the integers computed by reciprocal
cosine series in sixth.py.

Let $B_0=1$, $B_3=2/15$, $B_6=1286/5775$, others zero through 7,
from the independent model in v1. For each filter $(w_i)$ in the table
apply $|\sum w_i z^i|^2/(\sum w_i)^2$ to the unitary $SC^*SC$.
The eigenvalue-one fraction is $1-2r/p$ by the commutator argument.
Combining with the two v1 smoothing errors bounds it above by
$$
 \frac{\sum_{i,j} w_i w_j L_{|i-j|}}{(\sum_i w_i)^2},
 \qquad
 L_k=B_k+2k\left(6/n+4/T^2+E_{2k}a^k/T\right).
$$
Both sixth.py and Strip.lean check these inequalities with exact
arithmetic. They check the stronger numerical comparisons for
$D_{\rm full}-1$ to cross $11p/27$ in every row and $5p/12$ in
the last row. They do not formalize the analytic proof.

## 6. Scope

The window test supplies a quantitative improvement on the sixth-root
exception, the cubic character and much broader character colorings.
For general markings the needed near-product law is a **hypothesis**.
For example an interval coloring has no such property in its original
order. The window lemma can also be used after a fixed affine
reindexing, but existence of a suitable reindexing is not assumed.
No all-coloring rate, unrestricted finite-field transfer, or decoding algorithm
is inferred from this lemma.

## 7. Consequences for the v2 reduction

In the notation of v2 take $p=6q+1$, $g=n-2D$, and suppose the
primitive exponent map after coordinate changes is the sixth-root
pair $(X^{2q}+\mu,X^q)$. The number $\beta$ of wrong surviving marks
obeys $\beta\le D-2q$. With $e$ counting omissions or disagreements
off the center, we have
$$
              D+e\le D+p-n+\beta\le4q+1-g .
$$
If $g>q+1$, Section 3 applies. At $p\ge4\cdot10^{28}$ the last
filter gives $D\ge D_{\rm full}-1>5p/12$, contradicting
$2D=n-g<p-(q+1)$. Hence **$6g\le p+5$ for arbitrary omissions**
on this reduced family at that cutoff. On the full cycle, the
middle filter similarly gives $D>11p/27$ for $p\ge9\cdot10^{22}$
because $D\le11p/27$ would give $g\ge5p/27>q+1$.

## 8. Polynomial characteristic transfer for symmetric markings

The following concerns the **characteristic** $\ell$, not the size
of an extension. Assume $p\mid \ell^a-1$ and use a primitive
$p$-th root in the field of that size. Keep the same marking by
three directions on the exponents. The directions are interpreted
projectively over the new field. They can be changed to
$0,1,\infty$ independently in each characteristic.

Suppose $m$ is an integer such that the characteristic-zero
matrix of the homogeneous marking equations has full column rank
at degree $m-1$ ($2m\le p$). Let $B\le\mathbb F_p^*$ be a subgroup
preserving the coloring up to permutations, including any blanks.
Write $b=[\mathbb F_p^*:B]$. Every nonzero solution of degree at
most $D$ in characteristic $\ell\ge p^c$, $c>0$, satisfies
$$
          c(p-1)(m-D)\le b\,m(p-m).                              \tag{6}
$$
It is harmless to mark no center. This allows $b=1$ for the cubic
character and $b=3$ for the sixth-root pairing. Indeed the two
multipliers $1,-1$ in the group of sixth roots both preserve the
pair partition as an unordered partition. In general a union of
cosets of index $h$ has $b\le h$.

To prove (6), assume $D<m$ and choose a nonzero $2m$-column
minor over $\mathbb Z[\zeta_p]$. The upper bound on the absolute
norm is $(2m)^{m(p-1)}\le p^{m(p-1)}$ by Hadamard, using the rational
equations with coefficients $0,\pm1$. In both column blocks replace
$X^j$ by $(X-1)^j$. This unimodular change shows that the determinant
is divisible by $(1-\zeta_p)^{m(m-1)}$, hence its norm by
$p^{m(m-1)}$.

For the other prime work in an unramified $\ell$-adic extension
containing the lift of the specified primitive root, which exists
by Hensel's lemma since $\ell\ne p$. The norm is the product over
all substitutions of the lifted root by its nonzero powers. For
each of the $|B|$ substitutions from $B$, the rank of the entire
matrix drops by at least $m-D$ in the residue field. Indeed the
field solution remains available after a relabeling of the three
directions and a permutation of sites, and its first $m-D$ monomial
shifts are independent. This also forces nullity at least $m-D$ on
the selected square minor. Row reduction over the valuation ring
shows divisibility of each of these determinants by $\ell^{m-D}$,
by making that many rows vanish modulo $\ell$. All other factors
are integral. Thus
$$
 p^{m(m-1)}\ell^{(p-1)(m-D)/b}\le p^{m(p-1)} ,
$$
which yields (6).

For the quantitative example take $s=7$, $t=1$, and
$p\ge4h^{3M}$ with $h=3$ or $6$ as appropriate. Take
$m=\lfloor63p/128\rfloor$. It is valid even without the center,
by multiplying any putative solution by $X-1$. Since
$m(p-m)\le p^2/4$, for $c=3b$ we have
$$
 D/p\ge63/128-1/p-p/(12(p-1))>11/27
$$
for $p\ge1000$. Thus for sufficiently large $p$ **every**
cubic-character partition has this lower bound in characteristic
$\ell\ge p^3$ and every sixth-root pairing in characteristic
$\ell\ge p^9$. For smaller explicit cutoffs the same argument with
$m=\lfloor4092p/10000\rfloor$ gives $c=144$ for cubic at
$p\ge10^{16}$, and with $m=\lfloor4179p/10000\rfloor$ gives
$c=72$ for sixth at $p\ge4\cdot10^{28}$. Here one may use
$p\ge10^6$ in the rounding loss. These are **structured markings**.
This does not establish a uniform polynomial transfer across all
markings, nor a bound for embeddings in extension fields of small
characteristic.

As a finite check, sixth.py uses the first split prime at least $p^3$
for each of the 29 small primes in Section 4. It tests (6) at $c=3$
with the independently certified characteristic-zero rank inputs from
a smaller split prime. In 27 cubic cases the tested cap reaches the
size of a whole color class, so the test is nontrivial even after
ordinary root counting. For the sixth-root test at $c=3$ the bound
is weaker than root counting. This check also verifies the predicted
index three directly on the finite partitions.
