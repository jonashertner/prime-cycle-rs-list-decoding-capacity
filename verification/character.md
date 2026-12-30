# Effective spectral bound for the cubic-character Hankel matrix

**Theorem.** Let p be a prime congruent to 1 modulo 3, $m=(p-1)/2$,
and $\chi$ either cubic multiplicative character of exact order 3
on the prime field. Write
$$
 H_{ij}=\overline{\chi}(1+i+j),\qquad 0\le i,j<m .
$$
For every $p\ge 10^{28}$ the rank over the Eisenstein field is
**strictly greater than $52p/125$**, hence strictly above $11p/27$.
The proof uses the bandwidth constraint and the multiplicative
character, with no hypotheses on a lift of the partition to the circle.
This result concerns the cubic-character model only.

**Falsification first.** Every applicable prime between 7 and 307
has rank m except 31, which has rank 13. Thus one cannot simply claim
full rank. The smaller range also beats $11p/27$. There is no
finite census claim for the gap between 307 and $10^{28}$.
The character script checks the small range before evaluating
the infinite-moment identities and constants.

## 1. Nullity as an atom

Work over the complex numbers, which preserves the rank. Write
$\mathrm{tr}=p^{-1}\mathrm{Tr}$. In the sample basis use the diagonal
matrix D with entries $\chi(j)$ and entry 1 at zero. Let P project
onto the discrete Fourier frequencies $1,\ldots,m$, put $S=2P-I$,
and $M=SD^*SD$. Use the unitary Fourier transform with negative sign
in the exponential. The mixed block $PD(I-P)$ has rank r.
In Fourier coordinates it has m rows and $m+1$ columns. Keep columns
$0,-1,\ldots,-(m-1)$. The result is a nonzero scalar multiple of H
plus the constant all-ones matrix divided by p. This follows by a
variable substitution in the character sum at each nonzero frequency.
The multiplier is nonzero by Fourier invertibility, since at frequency
zero the original character with value 0 at zero has sum zero.
Thus $\operatorname{rank} H\ge r-2$.

The opposite block $(I-P)DP$ has the same rank since the two defects
of the square compression PDP have the same singular values.
Explicitly their Gram operators on the range of P are
$I-(PDP)(PDP)^*$ and $I-(PDP)^*(PDP)$.
The rank of $M-I$ is that of the commutator of S and D, hence $2r$.
For $a_k=\mathrm{tr}(M^k)$, positivity of
$|1+z+\cdots+z^8|^2/81$ on the unit circle gives
$$
  1-2\operatorname{rank}H/p
  \le 4/p + (9+2\sum_{k=1}^8(9-k)\Re a_k)/81.             \tag{1}
$$
All following inequalities are for $1\le k\le 8$.

## 2. An effective finite-range comparison

Use the period-one sign function $s(t)=1$ for $0<t<1/2$ and $-1$
elsewhere modulo one. Let
$$
 F_n(t)=n^{-1}|1+e^{2\pi it}+\cdots+e^{2\pi i(n-1)t}|^2,\qquad
 J_n=F_n^2/\int F_n^2 .
$$
Take $n=2048$. Convolve s with $J_n$ on the circle and use its samples
at the p frequencies in place of the diagonal of S in Fourier
coordinates. Denote the new contraction by $S_n$.
Here $\int F_n^2=(2n^2+1)/(3n)$ by summing squares of the triangular
Fourier coefficients. On $|t|\le1/2$,
$F_n\le\min(n,1/(4nt^2))$ by the geometric sum and the sine chord.
Splitting at $1/(2n)$ bounds $\int|t| F_n^2$ by $1/4+1/4$.
Consequently $\int |t|J_n\le3/(4n)$.
A shift by t changes at most $2p|t|+2$ signs. Averaging yields
$$
 \mathrm{tr}|S-S_n|\le 3/n+4/p .
$$
All factors in the trace products have norm at most one, so replacing
all $2k$ occurrences of S costs at most $2k(3/n+4/p)$ by telescoping
and the trace norm inequality.

In sample coordinates $S_n$ is convolution by coefficients supported
on odd steps $|h|<2n$. Write them as $c_n(h)$. Up to a common choice
of orientation they are $2i\widehat J_n(h)/(\pi h)$.
Their squared magnitudes sum to at most one by Parseval and their
absolute sum is less than 7, by $\pi>3$ and the exact upward rounded
harmonic bound in character.py. Assume $p>32n$. A closed $2k$-step
path on the cycle, lifted to integer steps, necessarily has total
step zero. Distinct visited integer offsets represent distinct residues.
Every odd path position has parity opposite every even position.
Thus the factors of D and $D^*$ occur on disjoint sets of offsets.

Replace D by independent uniform cubic roots of unity. In the expected
trace a path contributes just its step product if every offset occurs
a multiple of three times, and zero otherwise. Let $b_{k,n}$ be this
expectation. It is independent of p once $p>32n$.
In the deterministic trace the average over starting positions is a
character sum. For an unbalanced path it is the cubic character of
a polynomial with at most $2k$ distinct roots, using exponent two for
each conjugated character factor. Some root has multiplicity prime to
three by the parity separation. The classical Weil multiplicative
character bound (e.g. Lidl and Niederreiter, *Finite Fields*, Theorem
5.41) gives absolute sum at most $(2k-1)\sqrt p$ with character value
zero at the origin. Changing that value to one costs at most $2k$.
Balanced paths already have average one. Therefore the discrepancy
in the normalized trace after smoothing is at most
$$
       2k\,7^{2k-2}/\sqrt p .
$$
Indeed the last two absolute step weights sum to at most one when their
sum is prescribed, by Cauchy-Schwarz. The other $2k-2$ steps are free.

To remove smoothing in the independent model compare n and any larger
integer n' on a common arbitrarily large odd cycle. The same trace
norm estimate via S bounds the difference of the expectations by
$2k(3/n+3/n'+8/p)$. Let the cycle length grow, then let n' grow.
The limiting moments $b_k$ exist, and the total bound is
$$
 |a_k-b_k|\le 2k(6/n+4/p)+2k\,7^{2k-2}/\sqrt p.            \tag{2}
$$
This argument needs no assertion of statistical independence for the
actual character values.

## 3. Computing the limiting moments

Only k divisible by 3 can contribute, by parity and triple repetition.
At each fixed h, $\widehat J_n(h)\to1$ by the first-moment estimate.
The signed products below have no residual imaginary factor since
each path has as many forward as reverse bipartite steps. Use the
real edge weight $w(h)=2/(\pi h)$, oriented from even to odd.
Write $Z_j=\zeta(2j)/\pi^{2j}$ and
$$
 s_j=\sum_{h\text{ odd}}w(h)^{2j}=2(4^j-1)Z_j .
$$
In particular $s_1=1,s_2=1/3,s_3=2/15,s_6=1382/155925$.
These values follow from
$x\cot x=1-2\sum_{j\ge1}Z_j x^{2j}$ by the sine product.
The script uses formal series division through degree 12.

At k=3 all three even positions coincide and all three odd positions
coincide. Thus $b_3=s_3$. At k=6 each side is either constant or
split into two triples. Put $D_0=(s_3^2-s_6)/2$.
Two constant sides contribute $s_6$. Exactly one split side contributes
$40D_0$ by the twenty choices on each side and the unordered choice
of two distinct neighbors. This counts paths modulo translation of
the starting site without modding out cyclic rotation.

If both sides split, translate the smaller even vertex to 0, call the
other a positive even integer a, and the odd vertices b and c.
For a fixed labeling of these vertices there are $20^2$ position
assignments. If t edges join 0 to b, the other three edge counts are
$6-t,6-t,t$ because every vertex has degree six. Counting the assignments
by t gives
$$
 (n_1,n_2,n_3,n_4,n_5)=(12,96,184,96,12).
$$
Here t is the number of adjacencies of chosen positions in the
alternating cycle, counted in character.py. Put
$$
 g_t(a,b)=w(b)^t w(b-a)^{6-t},\qquad
 G_t(a)=\sum_{b\text{ odd}}g_t(a,b).
$$
The path product is $g_t(a,b)g_{6-t}(a,c)$. Switching $b\mapsto a-b$
gives $G_t=G_{6-t}$. Summing over ordered distinct b,c requires
division by two. The omitted diagonal summed over positive even a
is $D_0$, since it consists of all unordered pairs of distinct odd
integers. Consequently
$$
 b_6=s_6+40D_0+\tfrac12\sum_{t=1}^5 n_t
           \left(\sum_{a>0\text{ even}}G_t(a)^2-D_0\right).         \tag{3}
$$
All limits here commute with summation. Indeed
$\sum_b |g_t(a,b)|=O(1/a)$ uniformly in the smoothing.
On either region $|b|\ge a/2$ or $|b-a|\ge a/2$ remove one
power of the large denominator. The remaining absolute series is
bounded by a constant times the sum of $|b|^{-5}+|b-a|^{-5}$ by
weighted AM-GM. The product of two such bounds is summable in a.

Finally partial fractions at 0 and a give
$$
 G_t(a)=(-1)^t\left(A_t s_2(2/(\pi a))^2+
                       B_t s_1(2/(\pi a))^4\right),
$$
where $(A_t,B_t)$, in increasing order, are
$(1,1),(1,4),(0,6),(1,4),(1,1)$.
For the power $l=4,2$ the corresponding coefficient is
$\binom{5-l}{t-l}+\binom{5-l}{6-t-l}$ with invalid lower entries
zero. This follows by expanding the opposite denominator at each pole.
Odd powers cancel by symmetric summation, also for the simple poles
since translating the cutoff by a fixed even integer changes the limit
by zero. Thus the inner square sum in (3) is
$$
         A_t^2s_2^2 Z_2+2A_t B_t s_2 s_1 Z_3+B_t^2s_1^2 Z_4 .
$$
Substitution yields $b_6=1286/5775$. The exact limiting right side of
(1) is $851/5775$.

## 4. Explicit ledger and finite fields

The weights in (1) give
$\sum 2(9-k)2k=480$ and
$\sum 2(9-k)2k\,7^{2k-2}=22499059404000$ for $k=1,\ldots,8$.
Write $T=10^{14}$. At $p\ge T^2$, (1) and (2) imply
$$
 1-2\operatorname{rank}H/p
 \le 4/T^2+851/5775+5/288+
    1920/(81T^2)+22499059404000/(81T)<42/250.
$$
This is the claimed finite threshold. Taking n arbitrarily large
after the large-p limit also gives $\liminf \operatorname{rank}H/p
\ge2462/5775$ by this particular moment calculation.

For small primes use the image of $\overline\chi(x)$ equal to
$x^{2(p-1)/3}$ modulo a prime above p. A nonzero minor stays
nonzero in characteristic zero. This modular test concerns entries
in the Eisenstein ring, not an evaluation subgroup of order p in
characteristic p. At p=31 the rank lower bound 13 is exact.
Identify $5\bmod31$ with the chosen image of $\omega$. Then the
length-fourteen coefficient vector
$$
 (-1,-\omega,-1,\omega,-\omega,0,-1,1,0,\omega,-\omega,1,\omega,1)
$$
annihilates all seventeen windows of the thirty-character string
in the Eisenstein ring. Its two one-place shifts padded to length
fifteen are independent nullvectors. The script confirms all
seventeen equations in the basis $1,\omega$.

The separate finite-field columns use the order-three roots in
$\mathbb F_4$, and both embeddings with primitive roots 2 and 3 in
$\mathbb F_7$ and $\mathbb F_{13}$ respectively. The embedding in
each case sends the first nonidentity cubic value in the modular
test to the specified generator or its inverse. These ranks apply to
the Hankel matrix over every extension of the tested field.
For example 31 gives rank 12 in one embedding over $\mathbb F_{13}$,
so the characteristic-zero estimate cannot be transferred
indiscriminately to that reduction. A general sufficient transfer
test for a nonzero minor of size r is residue characteristic
$\ell>r^r$, because the nonzero absolute norm of that minor is
at most $r^r$ by Hadamard. This test is sufficient only. A claim about
a finite-field RS instance additionally requires the rank reduction
to hold there and a site field with $p\mid(q-1)$.
