# Small fields with three large agreement sets

For each prime $p\ge7$ put $k=(p-3)/2$. Sites are the subgroup
$\mu_p$ of order $p$ in a finite field. The following are sufficient
conditions on **individual primes**. Either one gives a word and
three distinct messages of degree at most $k$ each with at least
$$
                 \left\lfloor\frac{13p-19}{18}\right\rfloor
$$
agreements.

* $p=(Q^h-1)/(Q-1)$ for a prime power $Q$ and $h\ge2$.
* At least one of $2p-1,2p+1$ is a prime power.

For Mersenne primes the number of agreements reaches the universal
upper bound $\lfloor(p+k)/2\rfloor$. A separate construction gives
a full marking of optimal degree $(p+2)/3$ for these same primes.
Both conclusions hold over $\mathbb F_{p+1}$. In particular at
$p=524287$ the agreement count is $393214$ and the full degree
is $174763$. The markings are free to vary. There is no claim
about the prescribed cubic character of the exponents.

Since $13/18>1/\sqrt{2}>7/10$, an unbounded set of primes satisfying
either condition would disprove both asymptotic agreement thresholds
over unrestricted finite fields. **Infinitude is an additional
hypothesis.** These constructions give actual finite witnesses and
implications for the number theory of any proposed universal theorem.
They do not prove that one of these families is infinite.

## 1. From equal fibers to a word

Suppose a rational function of degree at most $d$ has three distinct
projective values each assumed at $d$ sites, with $3d\le p$.
A projective change of coordinates sends them to $0,\infty,1$.
The resulting numerator $F$, denominator $G$ and difference $F-G$
are all nonzero polynomials of degree at most $d$. On each of the
three classes precisely one pair of the messages $0,F,G$ agrees.
Call the other $b=p-3d$ sites blanks. This already gives $n=3d$,
so $n-2d=d$. Multiplying both entries by the product of the $b$
blank site factors allows a full marking of degree
$$
                         D=d+b=p-2d .
$$
The full marking and the word below use different multipliers.

For the word assume $d\le k$. Multiply both entries by the product
of $s=k-d$ distinct site factors. Take blanks first, then take from
the three classes as evenly as possible. Use the common value on
every triple and the repeated value on every remaining double.
Allocate untouched blanks to individual messages as evenly as possible.
If $s\le b$, each message gets at least $s+2d+\lfloor(b-s)/3\rfloor$
hits. If $s>b$, the largest remaining class costs its excluded
message $d-\lfloor(s-b)/3\rfloor$ misses. In all,
$$
 A=\min\left(
 \left\lfloor\frac{p+2k+d}{3}\right\rfloor,
 \left\lfloor\frac{2p+k-d}{3}\right\rfloor\right)
$$
is attained as the smallest agreement count. For
$(p-1)/6\le d\le p/3$ this proves the stated guarantee. When
$d=(p+1)/4$ the answer is exactly $3(p+1)/4-2=\lfloor(p+k)/2\rfloor$.
Indeed two different messages have at most $k$ common agreements,
so their total number of agreements is at most $p+k$.

## 2. A projective space with a prime number of points

Let $E=\mathbb F_{Q^h}$ and use the trace $T$ down to $\mathbb F_Q$.
Each site $x=y^{Q-1}$ for $y\in E^*$ represents a unique projective
point $[y]$ over $\mathbb F_Q$. Choose $\alpha\in E\setminus\mathbb F_Q$.
The pair
$$
 (T(y)/y,\ T(\alpha y)/y)
$$
consists of polynomials in $x$ of degree at most
$L=(Q^{h-1}-1)/(Q-1)$, since $y^{Q^i-1}=x^{(Q^i-1)/(Q-1)}$.
The two trace forms are independent. In fact the trace polynomial
is nonzero of degree $Q^{h-1}<|E|$, and multiplication by any
nonzero scalar is onto. Thus the joint kernel has
$r=(Q^{h-2}-1)/(Q-1)$ projective points. Cancel their common
linear factors in $x$, leaving degree at most $u=L-r=Q^{h-2}$.
Off that kernel, every line in $\mathbb P^1(\mathbb F_Q)$ occurs
exactly $u$ times, by the fiber sizes of the linear map.

We now use a rational function on this last projective line, of
degree $e=\lfloor(Q+1)/3\rfloor$, with three values each having
$e$ preimages.

* When $Q\equiv2\bmod3$, take a primitive cube root $\omega$ in
  $\mathbb F_{Q^2}$. Then $z\mapsto(z-\omega)/(z-\omega^2)$
  takes the projective line bijectively to $\mu_{Q+1}$, since
  Frobenius inverts its value and the map is injective. Raise to
  $e=(Q+1)/3$.
* When $Q\equiv0\bmod3$, the trace to $\mathbb F_3$ on finite
  points has degree and fiber size $Q/3$.
* When $Q\equiv1\bmod3$, the power $z^{(Q-1)/3}$ has three
  equally large fibers on $\mathbb F_Q^*$.

In the first case use a quadratic extension if needed. One can
also follow the power by the inverse of the displayed fractional
linear map to get a rational function over $\mathbb F_Q$, since the
two inversions under conjugation cancel. Composition using homogeneous
polynomials gives the three fibers with
$$
                        d=eQ^{h-2}.
$$
Their size forces degree exactly $d$ and precludes any extra roots
of the corresponding three linear combinations. In particular the
canceled sites need no assumption on their subsequent values.
The inequality $d/p>e(Q-1)/Q^2$ gives $d\ge(p-1)/6$ in every case.
The full degree $p-2d$ is below $11p/27$ whenever $Q\ge5,9,19$
in the respective three residue cases, by the same inequality.

## 3. Mersenne primes and an optimal full marking

Take $p=q-1$, $q=2^m$. Primality forces $m$ odd here.
Section 2 with $Q=2,h=m$ gives $d=(p+1)/4$, hence the optimal
word. For the full marking instead apply the nonsplit map of
Section 2 directly on $\mathbb P^1(\mathbb F_q)$, with
$D=(q+1)/3$. Explicitly put
$$
 U=(X+\omega)^D,\quad V=(X+\omega^2)^D,\qquad
 F=U+V,\quad G=\omega U+\omega^2 V.
$$
Both $F,G$ have binary coefficients by conjugation. On $\mathbb F_q^*$,
$U/V$ is a cube root of unity, so exactly one of $F,G,F+G$
vanishes. On the entire projective line all three fibers have size
$D$. The omitted points $0,\infty$ have images $\omega^{2D},1$
under $U/V$. Thus the fiber sizes on the subgroup are $D,D-1,D-1$
if $3\nmid D$ and $D,D,D-2$ otherwise.
In either case $D=\lceil p/3\rceil$ is optimal by counting the
roots of three nonzero polynomials. We have $27D<11p$ for $p>9$.

At $p=31$ the binary coefficient masks, with bit $i$ denoting
$X^i$, are $1547,3334,2829$. With $\alpha^5=\alpha^2+1$ the zero
sets encoded by bit $j$ for site $\alpha^j$ are
$1378102,1826662400,319443145$ respectively.

## 4. The cases $q=2p\pm1$

Assume $q$ is an odd prime power. Fix a nonsquare
$c\in\mathbb F_q^*$ and $\delta^2=c$ in $\mathbb F_{q^2}$,
so $\delta^q=-\delta$.

### The case $q=2p-1$

Write $x=t^2$ for $t\in\mu_{q+1}$, with the two choices $\pm t$.
Then
$$
 y=\delta(t-1)/(t+1)
$$
maps this group bijectively to $\mathbb P^1(\mathbb F_q)$ by
Frobenius and injectivity. The change $t\mapsto-t$ acts by
$y\mapsto c/y$. For any $N\in\{6,8\}$ dividing $q-1$ set
$d=(q-1)/N$. The function
$$
 y^d+(c/y)^d
 =\delta^d\frac{(t-1)^{2d}+(t+1)^{2d}}{(x-1)^d}
$$
is rational of degree at most $d$ in $x$, since the numerator is even
in $t$. For nonzero finite $y$, $z=y^d$ ranges over $\mu_N$
with $d$ preimages each. The involution $z\mapsto c^d/z$ has
no fixed point because $(c^d)^{N/2}=-1$. Its pairs have distinct
sums, as the product is fixed. Each pair gives $2d$ choices of $t$,
hence $d$ sites. Select any three pairs.

If $p\equiv1\bmod3$, use $N=6$. Then $d=(p-1)/3$ and there is
just one blank. This again gives the optimal full degree $(p+2)/3$.
Otherwise $q$ is a power of 3, whose exponent is even since
$q\equiv1\bmod4$. Then $8\mid q-1$ and $N=8$ works. When both
choices are available one can choose the better word.

### The case $q=2p+1$

If $q$ is a power of 3 use Section 2 with $Q=3$. Otherwise
$p\equiv2\bmod3$, since $p\equiv1\bmod3$ would force $3\mid q$.
Write $x=t^2$ for $t\in\mathbb F_q^*$. The map
$u=(t-\delta)/(t+\delta)$ bijects the entire projective line
with $\mu_{q+1}$, and negating $t$ inverts $u$. Take $N=8$
if $p\equiv3\bmod4$ and $N=12$ otherwise. In each case $N\mid q+1$.
With $d=(q+1)/N$, use
$$
 u^d+u^{-d}=
 \frac{(t-\delta)^{2d}+(t+\delta)^{2d}}{(x-c)^d}.
$$
This is again of degree at most $d$ in $x$. Among the $N$-th roots
choose three distinct inverse pairs avoiding $\pm1$. Their sums
are distinct, and the omitted $t=0,\infty$ map to $\pm1$ before
the sum. Thus each pair gives $d$ sites. For $N=8$ this attains
the exact word bound of Section 1.

If $5\mid q+1$, the same formula with $N=5$ maps all sites to
three values. This gives a full marking of degree $(2p+2)/5$,
below $11p/27$ for $p>54$. Here $d$ is even, so both omitted
points map to $1$ before the sum and the fiber sizes are
$d,d,d/2-1$.

## 5. Scope and checks

For the basic subgroup $B=\langle-1,\ell\rangle$ modulo $p$,
with $\ell$ the characteristic, the constructions use
$\ell^{|B|}\le Q^{2h}$ in Section 2 and $\ell^{|B|}\le q^2$
in Sections 3 and 4. Indeed the indicated field size is congruent
to $1$ or $-1$ modulo $p$. These orders are outside the large-order
sufficient criterion for arbitrary markings.

Run `python3 small.py` for the exact finite checks. Of the 60 primes
from 7 through 307 the families cover 37. All 37 have a word with
$A^2>kp$, and 21 have a displayed full degree with $27D<11p$.
For example $p=53,q=107$ gives $d=9$, $k=25$, $A=37$.
Different constructions can give the best displayed full degree and
the best word for the same order, possibly in different characteristics.

The script tests fiber counts on the projective pencils, on the
$y$-line for $q=2p-1$ and directly at squared sites for $q=2p+1$.
In the first two checks extension rings use coefficient digits and
a monic defining relation. The orbit of the proposed generator
is checked to exhaust all nonzero residues, which proves the ring
is a field. The larger rows below check primality and the formulas
without enumerating all sites.

| $p$ | $d$ for word | full $D$ | $A$ |
|---|---|---|---|
| 8191 | 2048 | 2731 | 6142 |
| 65537 | 21845 | 21847 | 47332 |
| 131071 | 32768 | 43691 | 98302 |
| 524287 | 131072 | 174763 | 393214 |

## 6. Explicit words checked by the Lean kernel

Field.lean gives the coefficient lists from constant term up, with
the zero message represented by the empty list. The two words use
the following site orders.

* For $p=31$, bit $j$ in a field element denotes the coefficient
  of $\alpha^j$ for $0\le j<5$. Sites are $\alpha^i$ starting
  at $i=0$. The two nonzero messages are the trace polynomials
  $T(X),T(\alpha X)$ to $\mathbb F_2$ divided by $X(X+\alpha)$.
  The one remaining blank receives zero. The counts are $23,22,22$.
* For $p=53$, sites are $4^i$ starting at $i=0$ modulo $107$.
  Use Section 4 with $c=2$, $N=12$, and write the displayed fraction
  as $U/V$. Select $a=89,b=18,h=106$. Use
  $(h-b)(U-aV),(h-a)(U-bV)$ and multiply both by the product of the
  first 16 blank factors in site order. For the remaining blanks
  cycle through the first nonzero message, the second, then zero.
  The counts in the order zero, first, second are $37,38,37$.

The kernel checks the binary field tables by the recurrence for
multiplication by $\alpha$ and by their inverse relation, the three
full color counts at 31, and evaluations of the displayed message
lists against the actual words at both lengths. The separate large
parameter check tests trial divisors 2 through 724 and numerical
inequalities for $524287$. The algebraic derivation of the lists,
the family proofs, and the inference of primality from trial division
are outside these kernel statements.
