# A terminating, unpriced cutoff search

The compactness proof does not by itself give a numerical starting
prime. Here is a way to convert its contradiction into a search for
**finite rational certificates**. The search is uniform and terminates
for each fixed rational slack. No useful running time or computed
starting prime for the universal asymptotic result is claimed.

## What the certificate excludes

Fix rational $0\le a<\alpha_0/2\le1/2$. Exclude a nonzero pair
of degree $d\le ap$ when $n\ge\alpha_0p$ and every marked color
has size at most $ap$. Full density with $a=4/9$ is one example.
For a uniform bound $n-2D<\eta p$ for three nonzero differences
take $M=\lceil4/\eta\rceil$ and bin $D/p$ by
$j=\lfloor MD/p\rfloor+1$. Test
$$
        a=j/M,\qquad \alpha_0=2a+\eta-2/M\le1.
$$
Every violation is in one of these finitely many bins, since
$v\le D$ and $\eta>2/M$. Here $0<\eta\le1$.

Put $r=(a+\alpha_0/2)/2$ and choose a positive rational $\lambda$ with
$$
   2-2\cos(\pi r)<\lambda<2-2\cos(\pi\alpha_0/2).
$$
The script uses the alternating series for the two arctangents in
$\pi=16\arctan(1/5)-4\arctan(1/239)$ and then the alternating
cosine bounds. The arctangent identity follows from the tangent
addition formula with the angles in the first quadrant. The bounds
used for cosine have arguments between 0 and 2, where the omitted
tail terms decrease. In particular this step uses no real oracle.

## Local upper bound from the discrete Laplacian

Write $\mathcal Lf(i)=2f(i)-f(i-1)-f(i+1)$.
For each word w on $[-L,L]$ define a positive rational quadratic
form on two-coordinate vectors satisfying its marks,
$$
 Q_w(f)=\sum_{|i|\le L}\|f(i)\|^2+
   \sum_{s=1}^L \frac{\lambda^{-2s}}{s(s+1)}
        \sum_{|i|\le L-s}\|\mathcal L^s f(i)\|^2.
$$
Use vectors over the complex numbers, with a real rational Gram
matrix in the natural site bases. The coefficients of the s-th
stencil are alternating binomial coefficients up to a global sign,
by taking the s-th power of $2-X-X^{-1}$. Let
$$
 B_j(w)=\min\left(1,2\sup_{f\ne0}\frac{|f_j(0)|^2}{Q_w(f)}\right),
 \qquad B(w)=B_1(w)+B_2(w).
$$
For a coordinate functional v the supremum is $v^tQ_w^{-1}v$
in the indicated bases.

Suppose $p>2L$ and a violating pair exists. Use the projection
of band.md at cap $\lfloor rp\rfloor$. For either central coordinate
let z denote its diagonal and f the corresponding projection column.
Demodulate the column by multiplying at i by
$\exp(-\pi i\lfloor rp\rfloor i/p)$ on the full integer line using
the periodic extension of the original samples. Its central entry
is still z, and its squared norm on any p consecutive sites is z.
The new frequencies are in $[-r/2,r/2]$. They are orthogonal on
any p consecutive sites because their differences are multiples
of $1/p$. Applying $\mathcal L^s$ multiplies each component by
$(2-2\cos(2\pi t))^s$ at frequency t, so its squared norm on such
a block is at most $\lambda^{2s}z$. Demodulation preserves the marks.
Thus $Q_w(f)\le2z$ and $z\le B_j(w)$, including the zero case.
Taking expectations for the random affine order gives
$\mathbf E B(w)\ge r-a$ by the projection trace.

## Rational tests

Take nonnegative probabilities on the $4^{2L+1}$ words, summing to one.
Impose the following linear conditions.

1. Equality of the marginals on the first and last $2L$ positions.
   For $2\le h\le L$ and $b=\lfloor L/h\rfloor$ require identical
   marginals for $(i)_{-b\le i\le b}$ and $(hi)_{-b\le i\le b}$.
2. For each symbol, put $u=a$ for a color and $u=1-\alpha_0$
   for the blank. For each $1\le k\le L$ and the observed frequency
   x of that symbol on $[0,k-1]$, impose
   $\mathbf E[(x-u)_+^2]\le1/k$.
3. Require $\mathbf E B\ge r-a$.

Every violation supplies these probabilities. In step 2 sampling
two different positions without replacement gives variance
$\mu(1-\mu)(p-k)/(k(p-1))$ for x, with true frequency $\mu\le u$.
Step 1 uses invertibility of every listed stride modulo p.

## Why the search terminates

If windows with unbounded L were feasible, use a diagonal subsequence
of their centered marginals. The limit is strongly stationary.
Step 2 and the ergodic theorem give the upper frequency caps almost
surely. For each fixed smaller window, B there is at least B on
any larger one, by restriction and positivity. Thus its decreasing
limit has expectation at least $r-a$. On a set of positive probability
one coordinate has a positive limiting bound. Extract a diagonal
subsequence of local vectors normalized to $Q_w\le1$ with that
central coordinate bounded away from zero. The limit is a nonzero
square-summable marked pair on the whole line with the bound
$\|\mathcal L^s f\|_2^2\le s(s+1)\lambda^{2s}$.
By Parseval the Fourier support must have $2-2\cos(2\pi t)\le\lambda$.
It is contained in a centered interval of width strictly less than
$\alpha_0/2$. Remodulate to a band starting at zero. Take a typical
ergodic component admitting such a pair. There $\alpha\ge\alpha_0$
and $v_*\le a$. The separation and descent argument of band.md
applies since the width is smaller than both $\alpha/2$ and
$\alpha-v_*$. This is impossible.

Write each row as expectation of a rational function of the finite
word being nonnegative, using both signs for equalities. Infeasibility
means the convex hull of the columns of this row matrix misses the
closed nonnegative orthant. Strict separation of a compact convex set
from that orthant gives a nonnegative combination of rows negative at
every word. Rational approximation and clearing denominators give
nonnegative integer multipliers. The script dovetails over window
radius and total multiplier weight. Any returned pair L and multiplier
list can be checked by summation alone once the matrix has been
built. Thus $2L+1$ suffices as a starting prime for the bin. Use
the maximum over bins. This is an existence and termination proof
for an algorithm, with exponential window size before even considering
the separation search. The quick replay exercises the exact primitives,
not the full search.
