# A terminating cutoff procedure for every fixed list size

Fix $L\ge2$ and a positive rational $\eta$. For distinct polynomials
of degree at most $k<p$ in characteristic zero, let $S_i$ be the set
of messages agreeing with a received word at $\zeta_p^i$. The procedure
in [search.py](search.py) returns an integer $P$ and finite rational
certificates implying, for every prime $p\ge P$,
$$
 \sum_i (|S_i|-1)_+ < (L-1)(k+\eta p).
 \tag{1}
$$
In particular $L$ messages each with at least $A$ agreements require
$LA<p+(L-1)(k+\eta p)$. The termination proof uses the stationary
dimension identity (A) in [referee.md](referee.md). Checking any
returned finite certificate uses rational arithmetic and the finite
implications below. The search has no practical complexity guarantee.

## 1. From a violating list to a finite set of tests

Use $M=\lceil4/\eta\rceil$ and $j=\lfloor Mk/p\rfloor$. Write
$$
 a=(j+1)/M,\qquad c=j/M+\eta.
$$
Then $k/p<a<c\le k/p+\eta$. It suffices to consider $0\le j<M$
with $c\le1$, since there are at most $(L-1)p$ duplicates.
For a sublist $J$ let $D(J)=\sum_i(|S_i\cap J|-1)_+$. A violation
of (1) gives a minimal sublist of size $m+1\ge2$ with
$D(J)\ge mcp$. Two distinct messages agree at most $k$ times, so
$2\le m\le L-1$. Relabel this sublist by $0,\ldots,m$ and now let
$S_i$ denote its hit sets.

For every partition $\mathcal P$ of the labels into $t+1\ge2$
nonempty blocks, put
$$
 q_{\mathcal P}(S)
 =\frac{(\#\{B\in\mathcal P\mid B\cap S\ne\varnothing\}-1)_+}{t}.
$$
The score lies in $[0,1]$. Sitewise its numerator is the duplicate
count less the sum of all within-block duplicate counts. Minimality
gives $D(B)\le (|B|-1)cp$ for each proper block, including singletons.
Thus
$$
 \sum_i t q_{\mathcal P}(S_i)
 =D(J)-\sum_{B\in\mathcal P}D(B)\ge mcp-(m-t)cp=tcp.
 \tag{2}
$$

Subtract message zero from every message. The result is a nonzero
polynomial $m$-vector of degree at most $k$. At site $i$ its value
belongs to $U(S_i)$, where $U(S)$ equates the coordinates indexed by
$S$ and coordinate zero means the fixed value zero. An empty set or
singleton gives the full space and zero scores, so these letters
can all be encoded as the empty set. The remaining letters have
size at least two. The alphabet has $2^{m+1}-(m+1)$ members.

Here is why all complex subspaces are covered by finitely many scores.
For a fixed $t$ dimensional $W\subseteq\mathbb C^m$ with $t>0$,
restrict the coordinate forms, including zero, to $W$ and prepend
a constant coordinate $1$ to each. They span dimension $t+1$ by
subtraction of the augmented zero form. Choose a basis from this
family. Group each label by the last nonzero coordinate of its
augmented form in that basis. This gives exactly $t+1$ nonempty
blocks. On any nonempty $S$, one augmented form from each occupied
block is an independent family by triangularity. All the differences
on $S$ have rank equal to the augmented rank minus one, by subtracting
one form. Thus the corresponding partition satisfies
$$
 \dim W-\dim(W\cap U(S))\ge t q_{\mathcal P}(S)
 \quad\text{for every letter } S,
 \tag{3}
$$
also for the empty set. A single partition works for every letter
once $W$ is fixed.

## 2. A rational spectral threshold up to width one

For each pair $a,c$ above let $r=(a+3c)/4$. Use a rational
$\lambda$ with
$$
 B(r)<\lambda<B(c),\qquad B(x)=2-2\cos(\pi x).
$$
For $0\le x\le1/2$ enclose $\pi$ by alternating arctangent sums in
$16\arctan(1/5)-4\arctan(1/239)$, using the tangent addition formula
and the first quadrant. With angles enclosed in $[0,2]$, monotonicity
of cosine and its alternating Taylor bounds give lower and upper
bounds on $B$. In the cosine series the omitted terms decrease for
the truncations used. For $x>1/2$ use $B(x)=4-B(1-x)$, including
the endpoint $x=1$. This avoids uncertainty near the turning point
of cosine. Refine until the upper bound at $r$ is strictly below
the lower bound at $c$ and choose a dyadic rational strictly between
them. Strict monotonicity of $B$ on $[0,1]$ ensures termination.

## 3. A finite Gram matrix bounding trace

Let $N\ge1$ and let $w$ be a word on $[-N,N]$. On admissible vectors
$f(i)\in U(w_i)$ use the quadratic form
$$
 Q_w(f)=\sum_{|i|\le N}\|f(i)\|^2+
 \sum_{s=1}^N\frac{\lambda^{-2s}}{s(s+1)}
           \sum_{|i|\le N-s}\|\mathcal L^s f(i)\|^2 ,
 \qquad
 \mathcal L f(i)=2f(i)-f(i-1)-f(i+1).
$$
At each position use the disjoint indicator vectors of the free
coordinate blocks as a basis. There is one singleton for each
coordinate outside the hit set and, if the hit set is nonempty
and omits zero, one indicator of that entire set. A hit set
containing zero pins its hit coordinates to zero. The scalar Gram
matrix uses the stencil $((-1)^j\binom{2s}{j})_{j=0}^{2s}$ up to
a global sign. Its entry for positions $i,j$ is multiplied by
$|D\cap E|$ for basis blocks $D,E$ at those positions to form the
matrix $Q$ of $Q_w$. It is rational and positive definite on the
free coordinates.

For each free block $D$ at the center let $e_D$ be its unit indicator
and $d$ its basis index in $Q$. Compute the rational number
$$
 H_N(w)=\sum_D\min\left(1,\ 2|D|(Q^{-1})_{dd}\right).
 \tag{4}
$$
The empty sum is zero. Indeed the supremum of
$|\langle f(0),e_D\rangle|^2/Q_w(f)$ for $f\ne0$ is
$|D|(Q^{-1})_{dd}$. In this basis the functional picks out the
coefficient at $d$ multiplied by $\sqrt{|D|}$. The normalization
therefore requires no irrational arithmetic in (4).

Suppose $p>2N$ and a violating sublist exists. Use the uniform
affine order $i\mapsto b+ui$ with $u\ne0$ modulo $p$. The rational
constraints admit a nonzero cyclotomic solution at cap $k$ by matrix
rank, even if the original messages have more general coefficients.
Apply $\zeta_p\mapsto\zeta_p^{u^{-1}}$ to the equations at $b+ui$
and rescale the variable by $\zeta_p^{b/u}$. The new order admits
the same degree cap. Multiplication by successive powers gives a space
of dimension at least $d-k+1$ at cap $d=\lfloor rp\rfloor$. Sampling
is injective since $d<p$. Take the orthogonal projection $R$ onto all
such sample vectors.

At site zero take the projection column for the unit input $e_D$
at that site. Its diagonal $z$ equals the squared norm of the column.
Demodulate by $\exp(-\pi\mathrm i d i/p)$ at integer site $i$ on the
periodic extension of the samples. Frequencies now lie in
$[-r/2,r/2]$ and remain orthogonal over any $p$ consecutive positions
because their pairwise differences are integral multiples of $1/p$.
The central diagonal is unchanged and the marks persist. At frequency
$x$ the Laplacian multiplier is $2-2\cos(2\pi x)\le B(r)<\lambda$.
Thus the squared norm of the $s$th Laplacian power on a full block
is at most $\lambda^{2s} z$. Restricting to the local stencil and
using $\sum_{s\ge1}1/(s(s+1))=1$ gives $Q_w(f)\le2z$. Hence
$z\le\min(1,2|D|(Q^{-1})_{dd})$, including when $z=0$.

The central block of $R$ kills the orthogonal complement of the
admissible space at zero. Its trace is therefore the sum of these
diagonals, even though the chosen basis depends on the central letter.
The distribution of the ordering is translation invariant, so
$$
 E H_N(w)\ge E\operatorname{tr} R(0,0)
 \ge (d-k+1)/p\ge r-a .
 \tag{5}
$$

## 4. The rational feasibility problem

Put probabilities on all words of length $2N+1$, nonnegative with
sum one. Impose the following rows, with expectations under those
probabilities.

1. Require $E[H_N-(r-a)]\ge0$.
2. For each nontrivial partition with $t+1$ blocks impose
   $E[t(q_{\mathcal P}(w_0)-c)]\ge0$. For every $1\le l\le N+1$
   let $x$ be the sample mean of that score on $[0,l-1]$. Require
   $E[(c-x)_+^2]\le V(c)/l$, where $V(c)=1/4$ for $c\le1/2$ and
   $V(c)=c(1-c)$ otherwise.
3. Equate the marginals on the first and last $2N$ positions. For
   $2\le h\le N$ put $b=\lfloor N/h\rfloor$ and equate the ordered
   marginals at $i$ and $hi$ for $-b\le i\le b$. Each equality
   gives two opposite inequality rows.

The affine law satisfies all tests when $p>2N$ and the sublist
exists. For the second test the population mean $\mu$ of each score
is at least $c$ by (2). Since values are in $[0,1]$, population
variance $\sigma^2\le\mu(1-\mu)\le V(c)$. Two different sampled
positions have covariance $-\sigma^2/(p-1)$ by two-transitivity,
so
$$
 E[(c-x)_+^2]\le E[(x-\mu)^2]
 =\frac{p-l}{l(p-1)}\sigma^2\le\frac{V(c)}l .
$$
The third test uses the invertibility of every listed stride.

## 5. Why some finite radius is infeasible

Suppose arbitrarily large radii are feasible for a fixed $m,a,c$.
Take a cylinder limit of the centered marginals along a subsequence.
The shift and stride tests make the limiting finite alphabet process
strongly stationary. For each fixed partition the square shortfall
bound persists for every sample length. Birkhoff and bounded
convergence give mean at least $c$ on almost every shift ergodic
component, simultaneously for the finite set of partitions.
By (3), on each such component the expected codimension in any
$t$ dimensional $W$ is at least $tc$.

Restriction of an admissible vector to a smaller centered window
can only decrease $Q_w$. The normalized center directions stay
fixed. Consequently $H_N$ decreases along nested windows and is
bounded by $m$. For each fixed smaller radius its expectation in
the limit is at least $r-a$ by (5) and the finite rows. Bounded
convergence implies that the limiting bound is positive with
positive probability. For such a word some fixed central direction
has positive limiting bound. Choose local vectors with $Q_w\le1$
and evaluation in that direction bounded away from zero. Diagonal
compactness gives a nonzero square summable admissible vector on
the integers with
$$
 \|\mathcal L^s f\|_2^2\le s(s+1)\lambda^{2s}
 \qquad(s\ge1).
$$
By Parseval any positive Fourier mass where the multiplier is at
least $\lambda+\epsilon$ contradicts these inequalities as $s$
grows. Thus the support lies in a centered band of width
$B^{-1}(\lambda)<c$. Modulate to place it in $[0,b]$ with a
fixed $b<c$.

For clarity, the stationary input from [referee.md](referee.md)
asserts that on almost every ergodic component of this strongly
stationary law the expected site trace of the projection onto
admissible square summable sections of bandwidth $b$ equals
$$
 \max_{W\subseteq\mathbb C^m}
 \left(b\dim W-E\big[\dim W-\dim(W\cap U(w_0))\big]\right).
$$
Here $W=0$ is included. The codimension estimates make this
maximum zero. By stationarity each diagonal entry at every site
then vanishes almost surely, and the projection itself vanishes.
This contradicts the positive probability of a nonzero section.
Thus a finite infeasible radius exists.

## 6. Search, replay and limits of the examples

Orient every row to require nonnegative expectation. Infeasibility
means the convex hull of the matrix columns misses the nonnegative
orthant. Strict separation gives nonnegative row weights with
strictly negative sum at every column. Approximate by nonnegative
rationals and clear denominators. The code dovetails over positive
radius and positive total integer weight by increasing their sum.
Repeated row indices encode multiplicities. Some finite pair passes
for each of the finitely many sectors. The maximum $2N+1$ over
returned radii suffices as $P$, with $P=2$ for an empty sector list.
This is an algorithm with unbounded resources. Even writing one
dense system can be prohibitive.

The script needs only Python 3.12 and the standard library. In this
directory run the bounded tests and two small searches with

~~~sh
python3 -B search.py
~~~

Three integer arguments specify $L$, numerator and denominator of
$\eta$. For instance the second example alone can be run with

~~~sh
python3 -B search.py 4 9 10
~~~

The function `universal(L, eta)` takes a positive `Fraction` as its
second argument. It returns the cutoff and one tuple
$(m,a,c,N,\text{indices},\text{maximum})$ per sector.
`replay` regenerates the sectors and rational matrices, checks
coverage and checks every column of the proposed row combinations.
The command line runs both procedures.

| $L$ | $\eta$ | $m$ | $a$ | $c$ | $\lambda$ | Maximum column sum |
|---|---|---|---|---|---|---|
| 3 | $4/5$ | 2 | $1/5$ | $4/5$ | $3$ | $-1/20$ |
| 3 | $4/5$ | 2 | $2/5$ | $1$ | $31/8$ | $-9/20$ |
| 4 | $9/10$ | 2 | $1/5$ | $9/10$ | $7/2$ | $-13/40$ |
| 4 | $9/10$ | 3 | $1/5$ | $9/10$ | $7/2$ | $-9/40$ |

All four computed certificates have radius one, rows $(0,1)$
with zero based indices and threshold $P=3$. These deliberately
easy examples use only the trace row and the singleton partition
mean row. Indeed $H_N\le m-(|w_0|-1)_+$ already suffices.
The examples check the machinery at large slack. They give no
practical threshold at small slack. A separate radius two check
for the first row of the table gave $1517$ rows, $3125$ columns
and maximum $-1/20$ for the same pair of row indices. To reproduce
that larger check, run this in the same directory.

~~~sh
python3 -B - <<'PY'
from search import F, system, largest
rows = system(2, F(1,5), F(4,5), 2)
assert (len(rows), len(rows[0]), largest(rows, (0,1))) == (1517, 3125, F(-1,20))
PY
~~~
