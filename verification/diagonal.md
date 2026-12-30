# The next logarithmic diagonals

Work in characteristic zero with $p\ge 7$ prime and the notation of
[the original overlap proof](prime_rs/overlap.md). Mark $n$ sites of
$\mu_p$ by the three equations $F=0,G=0,F-G=0$. Assume a nonzero
polynomial pair of degree at most $D$, each color of size at most $D$,
and $g=n-2D>0$. In particular, the hypotheses hold for marks from
three distinct messages after division by all triple agreements whenever $g>0$.
The first two sections of the original overlap proof are the only
input to the new diagonal calculation.

Over $\mathbb F_p$ on the **exponents**, let $f_0,G_0$ be the
primitive reduction in target coordinates of degrees $d,d-r$, both
monic. Let $\beta$ count its incorrect marks, $\delta=d+\beta$,
$H=D-\delta$. Use the reciprocal expansion at infinity
$$
 G_0(z)/f_0(z)=z^{-r}\left(1+c_1 z^{-1}+c_2 z^{-2}+\cdots\right).
$$
Replace $z$ by $z+c_1/r$ to center it, and use $c_i$ henceforth for
the new coefficients. This is a translation of all the exponents,
so a rescaling of the cyclotomic variable realizes it. The target
coordinates are chosen before centering. All conclusions hold if
there exists such a choice satisfying the condition.

**Second and third correction theorem.** For $p\ge 11$, if
$c_2\ne0$ or $c_3\ne0$, then
$$
                         6g\le p+11.                              \tag{1}
$$
Thus on a full cycle $12D\ge5p-11$, which gives $27D>11p$ for
every prime $p>99$. With the finite v1 certificates this subclass
crosses the threshold for **all primes from 7 onward**. The test
also works with arbitrary erasures. More generally the proof below
allows the first nonzero correction to be much later if $H$ is small.

## 1. An exact identity before counting poles

Let $j\ge2$ be the first nonzero correction, $r+j<p$, and assume
$$
               g>(j-1)H+j.                                       \tag{2}
$$
Recall the truncated uniformizer $t$, diagonal index $L$, and
transformed cyclotomic pair $F(Y,t),G(Y,t)$ of overlap.md.
Put $h=D-L\in[0,H]$ and $J=g+H+h+r$. Write
$S=y/\log(1+y)$ to precision $y^J$. We have $J\le p-1$.
Use the following polynomials, with negative source indices giving zero,
$$
 A_i=\sum_{a=0}^{p-2} y^a [Y^{L+a-i}]F_a,
 \qquad B_i=\sum_{a=0}^{p-2} y^a [Y^{L-r+a-i}]G_a.
$$
Their degrees are at most $h+i,h+r+i$. Write $A=A_0,B=B_0$.
They are both nonzero and $B\equiv S^r A\bmod y^J$. The next
needed congruence is
$$
                  B_j\equiv S^r A_j+c_j S^{r+j} A\pmod{y^J}.      \tag{3}
$$
Here is a check of all precision losses. Before any diagonal extraction
the overlap proof gives the identity through orders below $J$ in $t$
$$
 F(E(tz)/t,t)G_0(z)-G(E(tz)/t,t)f_0(z)=0\pmod{t^J},
 \qquad E(v)=\sum_{a=1}^{p-1}v^a/a! .
$$
Divide by $f_0(z)$ at infinity, coefficient by coefficient in $t$.
Extract $[t^a z^{L-r+a-j}]$ for $a<J$. Equivalently put $z=v/t$,
take the diagonal $t^{-L+r+j}$, and discard all powers of $v$
of degree at least $J+L-r-j$. On the G side the result is
$E(v)^{L-r-j}B_j(E(v))$. On the F side it is
$$
 E(v)^{L-j}v^{-r} A_j(E(v))+
 c_j E(v)^L v^{-r-j} A(E(v)).
$$
Indeed a monomial $t^aY^b$ on the F side paired with correction
index $q$ contributes only when $b=L+a-j+q$, so $q\le j$. A
contributing power $v^s$ comes from original order $s-L+r+j\ge0$.
Higher corrections would need indices above the leading diagonal.
The formulas hold in Laurent series even when $L-r-j<0$.
Divide by $E(v)^{L-r-j}$ and change variables to $y=E(v)$.
The inverse equals $\log(1+y)$ modulo $y^p$, which suffices
for every unit power of $y/v$ modulo $y^J$. This proves (3).

Use $x=1+y$, $T=B/(y^r A)$ and $\theta=x\,d/dx$. Define
$$
 C_j=y^{r+j}A^{j+1}\frac{(-1)^j\theta^j T}{(r)_j}.
$$
The rising factorial is a unit. Starting at $C_0=B$, one gets
$$
 C_{i+1}=x A C_i-
 \frac{y}{r+i}\big(A\theta C_i-(i+1)C_i\theta A\big).
$$
Thus $C_j$ is polynomial of degree at most $(j+1)h+r+j$.
Write $v_0=\operatorname{ord}_0 A=\operatorname{ord}_0 B$.
The leading congruence says
$T=(\log x)^{-r}+O(y^{J-r-v_0})$.
The argument of [pade2.md](pade2.md) gives
$C_j\equiv A^{j+1}S^{r+j}\bmod y^J$, including $v_0>0$, since
multiplication supplies $(j+1)v_0$ extra orders, giving error order at least $J+jv_0$.
Multiplying (3) by $A^j$ therefore gives
$$
           A^j B_j - A^{j-1} B A_j = c_j C_j.                      \tag{4}
$$
Indeed both sides have degree at most $(j+1)h+r+j<J$,
as $g+H>jh+j$. This is an exact polynomial equality.

At a pole of $T$ outside $x=0,1,\infty$, let its order be $s$
and the multiplicity in $A$ be $a$. Then
$s\le a\le H$, and $s+j-1<p$ by (2) and $2(H+r)+g\le p$.
The derivative $\theta^j T$ has pole order exactly $s+j$.
Divide (4) by $A^j$. The left side has pole order at most $s$,
while the right side has signed pole order $s+j-a$.
Hence **$a\ge j$**. This remains true when $A,B$ have common factors.
In particular the number $b$ of distinct such poles is at most
$\lfloor h/j\rfloor$.

## 2. Counting and combining the inequalities

Apply (2) of pade2.md with $m=2$. When $v_0>0$ one uses
$H'=h-v_0$, $g'=g+H-h+v_0$ there. Indeed $2(H'+r)+g'=g+H+h+2r-v_0\le n$. The conclusion, dropping any
endpoint gains, is
$$
      2g\le r-H+6b+6\le r-H+6\lfloor H/j\rfloor+6.                \tag{5}
$$
Indeed $2g'\le r-H'+6b+6$ and $H'\le H$.

The original [reduced rigidity lemma](prime_rs/rigidity.md) yields
outside its pure exceptional class
$$
 2r\le 4d+2(p-n+\beta)-p-1
      =4D-4H+p-2n-2\beta-1.                                     \tag{6}
$$
This also includes infinity being a color since $2d\le p-1$.
In the use below $2D<p-1$. The pure class, in the depressed-cubic
coordinates of that lemma, has $r=d=(p-1)/3$. In any other normalized
target the reciprocal is proportional to $1/((z-a)^d+b')$.
After centering, $c_2=c_3=0$ for $d>3$.

Suppose $6g>p+11$. We have $6H+3g\le p$ by the three color
root counts, hence $g>2H+3$. For $j=2$ or $3$, (2) holds and
$r+j<p$. The pure case is excluded since $p\ge11$ and the
first possible pure prime is 13. By (5) and (6),
$4g\le 2r+4H+12\le p-2g-2\beta+11$, a contradiction.
This proves (1).

## 3. Unconditional finite bound and propagation of the pure exception

**For every prime $p\ge 9\cdot10^{14}$, without any correction condition,**
$$
             9g\le p+n+3,\qquad 18D\ge8n-p-3.                    \tag{7}
$$
In particular $D\ge(7p-3)/18$ on the full cycle. For (6) applicable
and $2D<p-1$, use $2g\le r+5H+2$ from (1) of pade2.md at $m=2$.
This gives $6g\le p+6H+3-2\beta$. Since $6H+3g\le n-4\beta$,
even $9g+6\beta\le p+n+3$ follows. If $2D\ge p-1$, $g\le1$ suffices.

Here is the additional argument for the pure exception. In that
case $p\equiv1\bmod 3$, $d=(p-1)/3$, and $n-\beta$ sites match
a translate of the cubic-character partition on noncentral exponents.
Suppose (7) fails.
Then $9g>p+n+3$, and $n=2D+g\ge 2(p-1)/3+g$ implies
$8g>(5p+7)/3$. In particular $6g>p+11$ at the stated cutoff, so
$$
          2(n-\beta)-(p-1)>2D,
$$
since $n=2D+g$ and $D-\beta=d+H$. Center the exponent at zero.
For each nonzero multiplier, transport the cyclotomic solution by the
corresponding Galois automorphism and a permutation of the three
rational target lines. A cyclotomic solution exists by linear algebra.
Both pairs fit the same character on at least the displayed number
of sites by inclusion-exclusion. Their cross determinant of degree
at most $2D$ vanishes there, so the primitive projective map is
equivariant under all multipliers. More explicitly, choose a coprime
pair for this map. At every noncentral site it has a well-defined
projective value, and correctness of this value is preserved under
the multiplier action. At least one site is correct because
$n-\beta>D$ and the canceled factor has degree at most $D$.
Transitivity gives all $p-1$. Multiplication by $X-1$ now covers
any choice at the center. By [spectral.md](spectral.md) and the original fieldrank
proof, $D+1>392p/1000$. This contradicts
$18D<8n-p-3\le 7p-3$, proving (7). More generally, in the pure
case $6g>p+11$ alone implies $D+1>408p/1000$ for $p\ge 10^{20}$
by this propagation, enough to cross $11/27$ on full markings.
For $p\ge 4\cdot 10^{24}$ it would imply $D+1>417p/1000$,
contradicting $6g>p+11$. Thus (1) also holds for that pure case
at the latter cutoff.

The reduced sixth-root family in pade2.md has both corrections zero.
No universal improvement to $11/27$ for large finite primes follows
from (1) and (7). The asymptotic theorem uses a separate argument.

## 4. A uniform cutoff past Johnson at half rate with bounded reduction loss

Set $k=(p-3)/2$ and $p\ge5000$. For the three messages, take
$s$ triple agreements, $n$ exact doubles, $D=k-s$, and let $A$
be the smallest of the three hit counts. Set $g_*=3A-p-2k$.
We have $g_*\le g$ and $s\ge 3A-2p=g_*-3$.
If $g\le0$, then $3A\le 2p-3$. Otherwise suppose **$120H\le p$**.
The differential inequality at $m=7$ applies since $r\le k$.
Using $r+H\le D$ gives
$$
 7g_*\le r+50H+42\le k-s+49H+42,
 \qquad 2880A\le 2029p+2340 .
$$
The latter conclusion also holds trivially when $g_*\le0$.
In particular
$$
 A<141p/200,\qquad A<\lfloor\sqrt{kp-1}\rfloor .
$$
Indeed $200\cdot 2340<(141\cdot2880-200\cdot2029)p$ and
$40000(kp-1)-(141p+200)^2=119p^2-116400p-80000>0$.
This is uniform over omissions and triple overlaps. It is a
necessary-condition test for large lists of three messages. A proof
that $H\le p/120$ always holds is absent. Equivalently, at or above
the stated threshold every hypothetical triple must lose more than
$p/120$ degrees on reduction.

More generally, for any fixed integer $m\ge1$ with $r+2m-1<p$,
$$
 (2m+1)g\le p+2m^2H+2m(m-1).
$$
This follows immediately from pade2.md and $2(r+H)+g\le p$.
For example, if $\eta\in(0,1]$ is rational, $m=\lceil 2/\eta\rceil$,
$H\le p/(2m^2)$ and $p\ge 4m^2$, then $g<\eta p$.
This gives a numerical starting prime in a shrinking range of
reduction losses for any requested slack.

## 5. Falsification ledger

The code in diagonal.py scans all v1 normal blocks at primes 7 through
307. At each initial block width it checks the clipped gap on the
first twelve permitted determinant orders. The additional differential
series tests use the monic witness from the normal block reversed,
with $h=H$, $v_0=0$. It includes all such profiles with $g\ge3$,
plus controls at small primes and height zero. It checks (3) by
ordinary rectangular elimination with $c_j=1$ (rescale the unknown
pair), including cases outside (2). A rejected system concerns this
specific leading witness. These formal tests need no actual lift.
For example, the leading test with $(p,r,h,g)=(31,10,2,6)$
accepts, yet the second diagonal rejects this witness for a
nonzero second correction. The supplied scripts do not count such
formal profiles as realizable assignments.
