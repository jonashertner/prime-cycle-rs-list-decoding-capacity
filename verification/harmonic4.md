# Local comparison across chains of windows

This note proves two finite analytic lemmas. The first compares
projective directions through intermediate windows even at centers
where one or both entries have zeros. The second finds a block where
multiple strip estimates hold, with room for auxiliary measures which
can vary monotonically with scale. The lemmas use no stochastic
assumption on the marking. Their application to a marking still
requires constructing the indicated chains.

## Notation

Use a vector $U(z)$ of two polynomials of degree at most $D$ in
$\exp(2\pi i z/p)$, not both zero. The cyclic period is $p$. An
active letter prescribes a line at an integer, allowing the zero
vector there. Normalize the three lines to have slopes the three
cube roots of unity. For vectors use Euclidean norm and projective
distance $d(U,U')=|\det(U,U')|/(\|U\|\|U'\|)$. At simultaneous
zeros take the projective direction by continuation. This metric
satisfies the triangle inequality by writing it as the operator norm
of the difference of the two rank-one orthogonal projections.

Fix $0<\eta\le1/100$, $0\le\rho$, $2\rho+20\eta\le\alpha\le1$.
Use positive integers $H,R,J$ satisfying
$$
 H\ge (100/\eta)^2,\qquad
 20H/\eta\le R\le\exp H,\qquad \log J\le\eta H.
$$
Here log is natural. Let $\mathcal B_z$ be harmonic extension from
the boundary of $|\Im z|<H$. Define
$$
 K_H(x)=\frac{1}{\pi H}\log\coth\frac{\pi |x|}{4H},\qquad
 \kappa=(64JH)^{-1},\qquad
 M(x)=K_H(\max\{\kappa,|x|-1/8\}).
$$
Use $K_H(0)=+\infty$. The even decreasing $K_H$ has integral one.
Indeed the Green function at a pole zero is
$G_H(z)=\log|\coth(\pi z/(4H))|$ by the strip-to-disk map.
The integral follows either by the exponential series for the log
or from the Fourier transform $\tanh(H\xi)/(H\xi)$ of $K_H$ at
angular frequency $\xi$. The latter follows by solving the transformed
Dirichlet problem for $-\Delta G_H=2\pi\delta_0$.

Take a scalar unit projection $V=vU$ which is not identically zero.
Let $\nu$ count the real projections of all its complex zeros, with
multiplicities and periodic copies. It has at most $D$ masses per
period. Use the normalized analytic vector
$$
 U^H=U\exp(-Z),\qquad \Re Z=\mathcal B_z\log\|U\|.
$$
The conjugate harmonic function exists on the simply connected
strip. There is no need to make it periodic. The norm of $U^H$
is at most one by subharmonicity. Boundary zeros cause no problem.
One can factor the common polynomial gcd. The log of a boundary
root factor has an integrable logarithmic singularity, and moving
the zero to the boundary from outside gives convergence of the
boundary logs in $L^1$ per period. Its harmonic extension is
therefore its log modulus inside. Common factors cancel in ratios.

At integer $i$ put
$$
 Y_i=\mathcal B_i\log(\|U\|/|V|)/(\pi H),\qquad
 E_i=\mathop{\rm mean}_{|z|\le 1/8}\log(\|U(i+z)\|/|V(i+z)|)/(\pi H),
$$
with uniform planar area in the disk mean. For a uniform complex
unit $v$, each of these has expectation $1/(2\pi H)$ since a
normalized squared projection is uniform on $[0,1]$. This follows
by normalizing two independent complex standard Gaussians. The
exceptional zero projections can be ignored. Call the center good if
$$
                  2Y_i+(M*\nu)(i)\le\rho+\eta.                 \tag{1}
$$
A good center is retained when $E_i\le\eta$ and no scalar root
projects within $1/4$ of $i$.

## Lemma 1. Chain comparison

Use at most $J$ edges in a chain of good centers. Translate each
center to zero, with its own vector and scalar projection. All
heights and parameters in a chain are the same. For each edge put
$D_*(z)=\det(U^H(z),U'^H(z))$ in these translated coordinates.
One may use either of the following hypotheses on that edge.

* For $1\le |n|\le R$ assign weights $m_n\in\{0,1,2,3\}$. For
  $m_n\ge1$ require $|D_*(n)|\le e^{-1000H}$, and for $m_n\ge2$
  also require $|D_*'(n)|\le e^{-1000H}$. For $m_n=3$ in addition
  require $|D_*''(n)|\le e^{-1000H}$. Require
  $\sum m_n K_H(|n|+1)\ge\alpha-\eta$. In particular exact
  common active labels suffice for weight one.
* There are actual zeros of $D_*$ in the disks $|z-n|\le1/8$ of
  total weighted mass at least $\alpha-\eta$, with weight
  $K_H(|n|+1)$ per zero and repeated zeros counted to their order.
  An identically zero determinant is allowed.

Then the endpoints satisfy
$$
            d(U(z),U'(z))\le e^{-\eta H}
     \quad\text{on at least }3/4\text{ of }|z|\le1/8.            \tag{2}
$$
Here and below the two vectors in an endpoint formula are those
at the ends of the entire chain. If both endpoints are retained,
their active letters cannot differ.

### Proof of the edge estimate

We prove $|D_*(z)|\le2\exp(-\pi H(\alpha-\eta))$ throughout the
central disk. Put $b_n(z)=\tanh(\pi(z-n)/(4H))$. On the strip
this has modulus at most one. More generally the modulus of a strip
Blaschke factor with pole of the Green function at $w$ is the disk
pseudohyperbolic distance between the images of $z,w$. With
$\lambda=\pi/(4H)$, its negative log equals
$$
 \frac12\log\frac{\cosh(2\lambda\Re(z-w))+\cos(2\lambda\Im(z+w))}
 {\cosh(2\lambda\Re(z-w))-\cos(2\lambda\Im(z-w))}.
$$
This follows by the addition formulas for hyperbolic functions.
If $|z|\le1/8$ and $|w-n|\le1/8$, both cosines are at least
$1-\lambda^2/8$. Also
$(1-\lambda^2/8)\cosh(3\lambda/2)\ge1$.
Thus the negative log is at least $\pi H K_H(|n|+1)$.
Dividing a bounded analytic function by a finite product of
Blaschke factors at its zeros preserves the sup norm bound, by
the disk maximum principle on radii tending to one. This handles
the second hypothesis.

In the first case put $B_n=\prod_{a\ne n} b_a^{m_a}$ with the
product over the weighted offsets. Since
$2\sum_{j\ge1}K_H(j)\le1$,
$|B_n(n)|\ge e^{-3\pi H}$. Also $|B_n'(n)|\le1$ and
$|B_n''(n)|\le2$ by Cauchy. Subtract an interpolant
$$
             I=\sum_{n:m_n>0} B_n(c_n+d_n b_n+e_n b_n^2),
$$
where $c_n=D_*(n)/B_n(n)$. Take $d_n=0$ for weight one, otherwise
$d_n=(D_*'(n)-B_n'(n)c_n)/(\lambda B_n(n))$. Take $e_n=0$
unless $m_n=3$, in which case
$$
 e_n=\frac{D_*''(n)-B_n''(n)c_n-2\lambda B_n'(n)d_n}
              {2\lambda^2B_n(n)}.
$$
Here $b_n''(n)=0$. All other summands vanish to the required order
at $n$. Direct substitution gives
$|c_n|\le e^{-(1000-3\pi)H}$,
$|d_n|\le4H e^{-(1000-6\pi)H}$ and
$|e_n|\le128H^2e^{-(1000-9\pi)H}$, whence
$\|I\|_\infty\le2R(1+4H+128H^2)e^{-(1000-9\pi)H}\le e^{-950H}$.
Divide $D_*-I$ by the full product, then restore $I$. This proves
the edge estimate with the claimed factor two.

Some uses of this interpolation step are worth making explicit.
If (2) holds at a neighbor for two vectors at an earlier height
$H'$ with $\eta H'\ge 2000H$, the current normalized determinant
is at most one on that neighbor's disk and at most $e^{-\eta H'}$
on three quarters of it. The subharmonic disk mean of its log
bounds the center value by $e^{-1000H}$. If one normalized vector
has norm at most $e^{-1001H}$ at the neighbor this also suffices.
If both do, the derivative bound follows by the product rule and
Cauchy's estimate on a disk of radius one. Small normalized norm
at a smaller height persists at any larger height by the harmonic
majorant comparison for $\log\|U\|$.

### Projective comparison and retained endpoints

The strip Green identity for $V$ bounds
$$
 -\log\|U^H(i+z)\|
 \le \mathcal B_{i+z}\log(\|U\|/|V|)
       + \sum_{V(w)=0,\ |\Im w|<H} G_H(i+z,w).
$$
Here the second argument indicates the general two-point Green
function above. The identity follows by subtracting all Green
potentials with periodic copies on the cylinder. The sum converges
away from its poles by exponential decay, and the residual is
harmonic with zero boundary values. The first term is at most
$2\pi H Y_i$ for $|z|\le1/8$ by Harnack in the unit disk. For
$|\Re w-i|>1/8+\kappa$, the Green function is at most
$\pi H M(i-\Re w)$ by replacing both cosines by one. For closer
projections the same bound holds outside $|i+z-w|<2\kappa$.
Indeed in the cosh formula its denominator is bounded below by
$2\sinh^2(\lambda\Re(i+z-w))+2\sin^2(\lambda\Im(i+z-w))$,
which by itself loses a small factor in the imaginary direction.
To avoid that loss, discard the disk
$|i+z-w|<2\kappa$. If the real separation is less than $\kappa$,
the imaginary separation is at least $\sqrt3\kappa$. The formula
then gives the desired bound since
$\sin(\sqrt3\lambda\kappa)\ge\sinh(\lambda\kappa)$ for $0<x=\lambda\kappa=\pi/(256JH^2)<10^{-18}$,
using $\sin(\sqrt3 x)\ge\sqrt3 x-(\sqrt3 x)^3/6 > x+x^3/3\ge\sinh x$
(so $\sin(\sqrt3 x)$ exceeds $\sinh x$ by a factor of $\sqrt3$).
The sine is increasing throughout the possible range of absolute
imaginary arguments, which is below $\pi/2$.

There are at most $H$ nearby roots per center by (1), since
$K_H(\kappa)\ge1/H$. The relative area discarded for all centers
is at most $(J+1)H\cdot256\kappa^2<1/4$. Outside that set
$\|U^H\|\ge e^{-\pi H(\rho+\eta)}$ for every center. Summing
the chordal distances along the chain gives the bound
$2J\exp(-\pi H(\alpha-2\rho-3\eta))\le e^{-20\eta H}$
on the surviving area, proving (2) with room to spare.

For a retained endpoint the scalar projection has no zero on the
central disk. Thus the disk average of $\log\|U^H\|$ exceeds
its center value by at most $\pi H E_i$, by harmonicity of
$\log|V|$ and $\Re Z$. Apply the disk mean inequality to the
log of the endpoint determinant. Its average is the sum of
the two log-norm averages and the average log projective distance.
The latter is at most $-15\eta H$. Subtract the two center
log norms to get a center distance at most $e^{(2\pi-15)\eta H}$,
strictly below $\sqrt3/2$. This proves the retained assertion.

## Lemma 2. A simultaneous block with controlled costs

Suppose $D/p\le\rho$. Sample a periodic vector, then a uniform scalar
projection and a uniform integer origin modulo its period. The law
of the vector before this last translation is arbitrary. Use $m\ge1$
periodic measures, the first being $\nu$. Every other measure is
nonnegative and has mass at most $p$ per period. A measure may change
with block index, provided the changes along the ladder are monotone
in one direction for that measure. In particular one may count the
integer sites satisfying
$$
             \|U^1(i)\|\le\exp(-2000H)
$$
with $H$ increasing with block index. One can use different measures
for the different heights of a block, each counted among the $m$. All measures are specified
before sampling the integer origin.

Take $0<\tau\le\eta/32$, and $h\ge1$ strip heights per block.
Set
$$
 B=128m/\eta,\qquad q_0=\tau^2/(64h),\qquad
 T\ge 2^{14}B m^2/(\eta q_0^2).
$$
Choose integers $L_0,\ldots,L_T$ with $L_{i-1}$ dividing $L_i$.
For each $i=1,\ldots,T$ write $l=L_{i-1}$ and $L=L_i$.
Choose $h$ triples $H,R,J$ as in Lemma 1, for each of which
$$
 H\ge 2^{16} h/(\eta\tau^2),\qquad R\ge20HB/\tau,\qquad
 L\ge16 R/\tau,\qquad
 B(4l+8)\log(128H^2J)\le\tau H/8.                              \tag{3}
$$
One can increase $L_i$ arbitrarily after choosing that block's triples.
All data on this ladder are deterministic.

There exists an index $i$ for which the following holds with probability
at least $\eta/32$. In the block of $L$ consecutive integers starting
at the random origin, use cells $[j-1/2,j+1/2)$ and take their union
as the block for real measures. Every measure has block density at
most $B$, and $\nu$ has block density at most $\rho+\eta/8$.
On a common set of at least $(1-\tau)L$ centers $j$, simultaneously
for every measure and every height, the two convolutions with
$$
  M(x),\qquad
  W(x)=\mathbf 1_{0<|x|\le R}\ K_H(|x|+1)
$$
differ from the corresponding block density by at most $\tau$.
On those centers also $2Y_j\le\tau$ and $E_j\le\tau$ at each
height. Thus (1) holds there. Among these centers at most
$(\rho+\eta/8)L$ fail retention. This count uses that the
quarter-neighborhoods are disjoint and contained in the real block.

### Proof

Use the convex function $f(x)=x^2$ on $[0,2B]$, continued linearly
with slope $4B$. For each measure take expected $f$ of the density
on a random block of length $l$, minus the same expectation at
length $L$, using the measure at index $i$ for both terms. This
nonnegative gap equals the expected average over the $l$-cells
of the long block of
$$
          f(x)-f(y)-f'(y)(x-y),
$$
where $x,y$ denote cell and block density. This follows by uniformity
of the translated origin. The sum of the gaps over the ladder is
at most $8B$ per measure. In fact the telescoping initial energy is
at most $4B$ by the mean intensity bound. The absolute contribution
of changes is at most $4B$ by the Lipschitz bound and the sum of
the expected average variation. Monotonicity makes that last sum
at most one even with changes of averaging length, by stationarity.

Choose an index with sum of gaps over the $m$ measures at most
$8Bm/T$. With probability at least $\eta/8$ the long block has
first density at most $\rho+\eta/8$ by Markov, since its expected
density is at most $\rho$ and the threshold is at most one.
The probability any long density exceeds $B$ is at most $m/B$.
When $y\le B$, for $e=q_0/(2m)$ the absolute difference $|x-y|$
is at most $e$ plus the displayed convex remainder divided by $e$.
For $x>2B$ the remainder is at least $B|x-y|$ by the tangent
extension, and otherwise it equals $(x-y)^2$. Thus outside
additional probability $32Bm^2/(Tq_0^2)$ the sum of average absolute
density differences is at most $q_0$.

Scale each small cell of each measure to have mass $ly$, inserting
uniform measure if necessary. Use this proxy only inside the block.
The sum of total variation errors (mass of the absolute difference)
inside is at most $L q_0$. For a single atom at any real position,
the sum of $M$ over all integer centers is at most
$1+4K_H(\kappa)\le2$, by comparing the two decreasing tails with
integrals. This bounds the sums for $W$ as well. Consequently
excluding at most $8h q_0 L/\tau$ centers suffices for the convolution
errors from the interior changes to be at most $\tau/4$ for both
kernels. Here one estimate with the majorant $M$ controls both.

For the proxy, discard the first and last $R$ centers, at most
$\tau L/8$ in all. Moving mass within a small cell costs displacement
at most $l$. Comparing with uniform measure of density $y$, the
proxy convolution by $M$ is bounded above by
$y(1+(2l+1)K_H(\kappa))$. Indeed replace $|x|$ by
$(|x|-l)_+$ in $M$ and integrate. For $W$ a lower bound is
$$
 y\left(2\int_{l+1}^{R+1} K_H(x)\,dx-2lK_H(\kappa)\right).
$$
Use source distances $|x|\le R-l$ and lower bound the kernel by
$K_H(|x|+l+1)$, discarding distances $|x|\le l$ to allow the
excluded zero. Since $W\le M$, these two estimates suffice.
We have
$$
 K_H(\kappa)\le \log(128H^2J)/(3H),\quad
 \int_0^a K_H(x)\,dx\le a(1+\log(1+2H/a))/(3H),\quad
 2\int_R^\infty K_H(x)\,dx\le4e^{-R/H}
$$
for $a>0$, by $\coth x\le1+1/x$ and
$\log\coth(\pi x/(4H))\le4e^{-x/H}$ for $x\ge H$.
Using (3), both proxy bounds are within $\tau/4$ of $y$ on
the required side.

For the original contribution outside the block, on interior
centers only distances greater than $R$ matter. Averaged over
the origin, the expected tail of $M$ there is at most $16e^{-R/H}$
for each measure. Indeed each translated unit cell has expected
mass at most one, and one can sum the decreasing exponential bound
over the cells. To avoid a factor of the number of heights, take a supremum.
For each measure at one interior center the sup over the heights
of the tail outside the block is bounded in expectation by
$16e^{-R_{\max}/H_{\max}}$ using the largest height $H_{\max}$
and largest radius $R_{\max}$ in the block. In fact discard the
boundary using this largest radius just once. For $x>R_{\max}$
the bound $4e^{-(x-1/8)/H}/(3H)$ increases up to $H_{\max}$.
The expected sum of tails over the measures, taking the sup
before expectation, is at most $16m e^{-20B/\tau}
\le\eta\tau^2/2^{12}$ by $e^x\ge x^3/6$.
Also the expectation of $\sum_H(2Y_j+E_j)$ is at most
$h/H_{\min}\le\eta\tau^2/2^{16}$. Markov applied to the sum
of these two types of nonnegative errors shows that, outside
probability $\eta/64$, they exceed $\tau/4$ together at fewer
than $\tau L/2$ centers. Combining the bounds gives the stated
probability and exceptional fraction.

