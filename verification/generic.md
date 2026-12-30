# All partitions and all marked subsets through order 307

**Finite-prime theorem.** Work over the cyclotomic field, with the
projective interpolation problem and the three color size bounds of
overlap.md. For every prime p from 7 to 307, every set of n marked
exponents, and every feasible degree D, the excess satisfies
\[
                         g=n-2D\le b_p.
\]
The table lists proved upper bounds. An entry need not be attainable.

| p | $b_p$ | In particular, on the full p sites |
|---|---:|---:|
| All primes in the range except the four below | at most 4 | $D\ge(p-3)/2$ |
| 31 | 6 | $D\ge13$ |
| 89 | 7 | $D\ge41$ |
| 239 | 5 | $D\ge117$ |
| 283 | 5 | $D\ge139$ |

The generated table gives the actual profile bounds, including
$b_p=2$ for each of 7, 11, 13, 17. In particular **$27D>11p$ on
every full partition throughout the range**, without any assumption
about a character, an exceptional set or a statistic of the coloring.
The procedure checks 211572 pairs $(r,H)$ using 158550 monic
polynomial certificates. This does not assert that the maximum gap
remains bounded for larger primes.

For three distinct polynomial messages of degree at most k with A
agreements to one word on the full p sites, we get
\[
                          3A\le p+2k+b_p.
\]
Indeed remove the s triple agreements from their two differences by
division by the common site product. The exactly-two agreements give n
marks with three distinct projective values and degree bound $D=k-s$.
Each color has size at most D by the root bound. Counting hits gives
$3A\le p+2s+n$. This also covers an empty marked set. Thus one can
test any desired rate and integer threshold without dividing into
density ranges. The field here has characteristic zero. Reduction
to a particular finite field needs additional information.

## The exact one-sequence test

Use overlap.md, Sections 1 and 2. Only $g>0$ is of interest. Its
necessary Padé condition, with $H=D-d-\beta$, can be written
\[
  S_r(y)A_1(y)=B_1(y)\pmod{y^{g+2H+r}},\qquad
  S_r(y)=\left(\frac{y}{\log(1+y)}\right)^r ,
\]
with degrees at most $H,H+r$ respectively. The coefficient field is
$\mathbb F_p$. The polynomial $A_1$ is nonzero, since the precision
exceeds $H+r$. Also
\[
 1\le r,\quad H+r\le D\le(p-1)/2,\qquad
 g\le p-2(H+r),\qquad 3g\le p-6H .
\]
The last assertion uses $n\le3d+\beta\le3(D-H)$ and $n\le p$.
These necessary restrictions alone are used, even when the actual
partition would impose more. In particular $g+2H+r\le p-r\le p-1$.
The truncated series is defined by inverting
$\sum_{j=0}^{p-2}(-1)^j y^j/(j+1)$, then raising to power r.

Fix r. Write $s_i=[y^{r+1+i}]S_r$ for $0\le i<N=p-2-r$.
Comparing the coefficients of exponents $H+r+1$ through
$g+2H+r-1$ requires that
\[
                (s_{i+j})_{0\le i<H+g-1,\ 0\le j\le H}
\]
have a nonzero kernel. The kernel vector is the coefficient list of
$A_1$ in reverse order. No constant-term nonvanishing assumption was
made. This is an exact condition for existence of the indicated
Padé pair, since all the lower coefficients determine $B_1$.

## Why the short certificates cover every rectangle

Write $[x^i,x^j]=s_{i+j}$ whenever $i+j<N$, extending bilinearly.
Start at $k_0=0$. At an index l the certificate consists of a monic
polynomial U of degree l with $[U,x^i]=0$ for $0\le i<l$.
Let t be the first i from l through $N-l-1$ at which this pairing
is nonzero, with sentinel $t=N-l$ if it stays zero. The verifier
generates U and **recomputes all the pairings**. Every index l
reached has an invertible leading square of size l. This is initially
true for the empty square.

For $l\le H\le t$ in the allowed range the rectangle has a nonzero
kernel exactly when
\[
                          g\le t-H+1.
\]
Indeed, if its last row has index less than t, U gives the kernel,
padded with zeros. Otherwise $t<N-l$ by the precision bound.
Test the columns in the basis
$1,x,\ldots,x^{l-1},U,xU,\ldots,x^{H-l}U$.
The first l rows are zero on the U block and give an invertible
square on the previous columns. Rows $t-(H-l),\ldots,t$ on the
U block have zeros before the reverse diagonal and nonzero
reverse diagonal. Their first row index is at least l.
This proves injectivity. When a next index $t+1$ is needed,
applying this argument to the size $t+1$ square proves the induction.
The script checks that the covered intervals are consecutive and
end at $(p-1)/2-r$. All tests with $p\le43$ are also recomputed by
separate rectangular elimination.

The certificate generator starts at $U=1$. If the next index is
$j=t+1$, begin with $x^{j-l}U$. The previous certificate has first
nonzero moment at $l-1$, so use a scalar multiple of it to cancel
that moment if $l>0$. Then cancel moments l through $j-1$ in order
with descending shifts $x^{j-l-1}U,\ldots,U$. The resulting monic
polynomial is checked anew. A moment vector is computed by packing
coefficients into base $2^{32}$ and multiplying integers with one
polynomial reversed. There is no carry since each raw convolution
coefficient is strictly below $p^3<2^{32}$.

The maximum of the displayed gap bounds clipped by $p-2(H+r)$
and $\lfloor(p-6H)/3\rfloor$ gives $b_p$, also allowing the
trivial gap one. For the full sites we additionally round down to
odd g. The digest per prime concatenates the ascending coefficients
of the checked monic polynomials, four little-endian bytes per
coefficient, in increasing r then increasing index. The final claim
$27D>11p$ is tested separately for each p.

## What remains for arbitrary large primes

An exact sufficient condition is now a bound on the runs of zero
moments of these explicit monic polynomials. For instance a uniform
upper bound $t-l+1\le\gamma p$ at every nontrivial index, together
with the trivial gap one, implies $n-2D\le\max(1,\gamma p)$.
Any constant $\gamma<5/27$ would cross the requested full-density
threshold for all sufficiently large primes. The reduction includes
all omission patterns. A bound on these runs is **not proved** here.
