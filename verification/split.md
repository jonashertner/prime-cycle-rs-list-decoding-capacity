# B. Split primes, exact transfer and three actual messages

**Unconditional.** Write \(p\) for the odd prime length, \(q\) for a finite
field size with \(p\mid q-1\), and \(k\) for the degree cap. The code
dimension is \(k+1\). A received word with three distinct fits at
\(A^2>kp\) disproves a uniform **two-fit** conclusion there. The Johnson
theorem itself allows three fits at some such thresholds.

* At \(p=31\), both primes \(q=29947>p^3\) and \(q=926963>p^4\)
  give \(k=14=(p-3)/2\), \(A=21\).
* At \(p=17,q=12343>p^3,k=6,A=11\) and
  \(p=23,q=301669>p^4,k=6,A=13\) even \(A^2>(k+1)p\).
* Over **every** polynomial-size field containing the sites, for
  sufficiently large \(p\), three fits with \(A^2>kp\) occur at
  \(k=p/4+\Theta(p/\log p)\). There is also an explicit lower bound on
  the necessary additive error at half rate.
* Uniform preservation of every prescribed system of three-message
  equalities requires \(q-1\ge 3^{(p-3)/2}\). More sharply,
  \(\ell^{b_0}\ge (3^{(p-3)/2}+1)^2\), where \(\ell\) is the
  characteristic and \(b_0=|\langle -1,\ell\rangle|\) modulo \(p\).
  The obstruction already
  occurs using only two anchors and two monic products. This concerns
  exact ranks. Capacity with a sublinear error could survive many such
  rank drops.

The growing-length construction approaches rate one quarter. No fixed
positive asymptotic gap at half rate follows here.

## 1. The lifted pairs search

Use \(x_j=z^j\), \(z\) of order \(p\), and \(t_j=x_j+x_j^{-1}\) for
\(1\le j\le(p-1)/2\). These labels are distinct since
\(X^2-t_j X+1\) has roots \(x_{\pm j}\). For a pair \(a,b\) form the
point \((t_a+t_b,t_a t_b)\). Three distinct collinear points give three
linearly dependent monic quadratics in a new variable \(T\), because
their remaining coefficients are the displayed coordinates up to a
sign. Require the three index pairs to be disjoint. Each coefficient
of the dependence is then nonzero. Substitution \(T=X+X^{-1}\) and
multiplication by \(X^2\) gives three quartics, each vanishing precisely at
its four assigned sites. Scale so that the first two differ by a
nonzero multiple of the third.

The file split.py sweeps **all 23** primes from 11 to 103 and the
first prime \(q>p^e\) congruent to 1 modulo \(p\) for each \(e=2,3,4\).
Trial division proves primality. The order check is \(z^p=1,z\ne1\).
The search compares slopes from each anchor, treating vertical slopes
separately. After excluding pairs sharing an index with the anchor, any
two pairs at equal slope must be disjoint. Otherwise the two monic
quadratics share a root, so their entire line, including the anchor,
has that root. This would contradict the exclusion. Thus a miss is
exhaustive for this six-index test, with no implication for other tests.

| power \(e\) | fields | three-fit witnesses with \(A^2>kp\) |
|---:|---:|---:|
| 2 | 23 | 20 |
| 3 | 23 | 17 |
| 4 | 23 | 5 |

The successful rows use the largest \(4\le k\le(p-3)/2\) with
\(\lfloor(p+2k+4)/3\rfloor^2>kp\). Each row prints the pair indices in
order and independently verifies the three messages and the word by
evaluation. The following additional fields include cases beyond the
first prime in a progression.

| \(p\) | \(q\) | \(z\) | pairs | \(k\) | \(A\) | \(A^2-kp\) |
|---:|---:|---:|---|---:|---:|---:|
|17|12343|7684|(1,5) (2,7) (4,6)|6|11|19|
|19|419|114|(1,8) (2,9) (6,7)|8|13|17|
|23|301669|274344|(2,5) (3,7) (8,10)|6|13|31|
|31|29947|23877|(1,10) (2,8) (7,9)|14|21|7|
|31|926963|125642|(1,13) (3,6) (7,14)|14|21|7|
|41|115896013|36347847|(1,12) (4,18) (7,13)|12|23|37|

For \(q=926963\), write the three quartics as \(P_I,P_J,P_C\) in
the order shown. Subscripts denote root sets in exponent coordinates.
Use \(P_I-221650P_J=(1-221650)P_C\) and the common factor with exponents
\(0,2,4,5,8,9,10,11,12,15\). The low-to-high coefficients and word
indexed from \(z^0\) are F, G, W at the top of split.py. The first
message is zero. The auxiliary prime test in split.py also certifies
a nonzero two-anchor determinant in characteristic zero for each success.
A nonzero evaluation at any split prime suffices, since
\(\Phi_p\) would divide an identically vanishing integer expression.

## 2. A word from normalized products

For disjoint exponent sets \(I,J,C\) with
\(|I|=|J|=D\ge b=|C|\ge2\), put
\(P_I(X)=\prod_{j\in I}(X-x_j)\). Suppose \(P_I/P_J\) has
constant value \(r\ne0\) on the sites labeled by \(C\). Assume
\[
 D\le k,\qquad k+3D\le p+b .
\]
Choose \(s=k-D\) unused sites for a common monic product \(H\).
There is room since \(p-k-D-b\ge2(D-b)\ge0\).
Use messages \(0,HP_I,rHP_J\). Use word zero on \(I,J\) and the
common roots, and the matching nonzero value on \(C\). The three
counts are \(k+D,k+b,k+b\). Set
\[
 A=\left\lfloor (p+2k+b)/3\right\rfloor .
\]
All three counts are at most \(A\). Give each of the last two messages
\(A-k-b\) unused sites and the first all remaining sites. This works
since the total possible count from this allocation is \(p+2k+b\).
When \(D=b\), the nonzero polynomial \(P_I-rP_J\) has roots precisely on \(C\), so no accidental extra agreement occurs and the minimum count is exactly \(A\). When \(D>b\), \(P_I-rP_J\) may have up to \(D-b\) additional roots outside \(C\) that land among unused sites allocated to \(HP_I\) or \(rHP_J\), which can only increase agreements; thus every message achieves at least \(A\) hits, and distinctness of \(0,HP_I,rHP_J\) is unaffected.

## 3. A finite-field bound with growing excess

Set \(M=(p-1)/2\). Choose \(2\le c\le d\), \(c+d\le M\), with
\[
             \binom{M-c}{d}>(q-1)^{c-1}.                         \tag{1}
\]
Reserve any \(c\) distinct labels among the \(t_j\). Each \(d\)-subset
of the remaining labels defines a monic root product in \(T\).
Record its vector of values at the reserved labels, normalized by the
first entry. Equation (1) forces a collision. Cancel the common roots
from the two products, leaving equal degrees \(d'\le d\).
The remaining products are distinct and proportional on the reserved
labels, so their scaled difference has at least \(c\) roots and is
nonzero. This forces \(d'\ge c\).

Substitute \(T=X+X^{-1}\) and multiply by \(X^{d'}\). Section 2 now
applies with \(D=2d'\), \(b=2c\) whenever \(2d\le k\) and
\(k+6d\le p+2c\). In particular
\[
       3A-p-2k\ge 2c-2 .
\]
One may replace \(q\) in (1) by \(q_* = \ell^{b_0/2}\). Indeed
\(b_0/2\) is the order of \(\ell\) in
\((\mathbb Z/p)^\times/\{\pm1\}\), so every \(t_j\) is fixed by
raising to the \(q_*\)-th power. All normalized products in (1)
belong to the corresponding subfield.

The argument is existential. It permits enumerating subsets and
constructing the actual word. The script does this for \(p=37,59,73,103\),
including the \(p=73\) split prime \(q=28398899>p^4\). At \(p=103\),
\(q=11743\), it yields \(k=28,A=55\) with \(3025>29\cdot103=2987\).

**Two uniform parameter choices.** Let \(\lambda=\lceil\log_2 q\rceil\).

1. For \(p\ge\max(29,8\lambda)\) take \(d=\lfloor p/8\rfloor\),
   \(c=\lfloor p/(4\lambda)\rfloor\), \(k=\lfloor p/4\rfloor+c\).
2. For \(p\ge\max(41,12\lambda)\) take \(d=\lfloor p/12\rfloor\),
   \(c=\lfloor p/(6\lambda)\rfloor\), \(k=(p-3)/2\).

In both cases \(2\le c\le d\), \(M-c\ge3d\), \(d\ge3\),
\(2d\le k\), \(k+6d\le p+2c\). Indeed \(\lambda\ge5\), since
\(q\ge p+1\). The inequality \(\binom{3d}{d}\ge4^d\) starts at
\(84\ge64\), and the successive ratio
\(3(3d+1)(3d+2)/((2d+1)(2d+2))\) exceeds four for \(d\ge3\).
For either denominator \(v=8,12\) we have
\(\lambda(c-1)\le2p/v-\lambda<2d\), proving (1).

For choice 1 write \(p=4n+r\), \(r\in\{1,3\}\). Then
\[
 A=2n+c+\lfloor(r+c)/3\rfloor
   > 2n+c+r/4 = p/4+k \ge \sqrt{kp}.
\]
For \(c\ge5\) the same proof gives \(A>\sqrt{(k+1)p}\).
For choice 2 the guaranteed excess \(2c-2\) is unbounded for
\(q\le p^B\) with fixed \(B\). The resulting agreement approaches
\(2/3\), below the half-rate Johnson agreement. Neither choice
forces a linear excess.

## 4. An exponential necessity for exact marked transfer

Here is a precise comparison with characteristic zero. For the prime
cycle \(x_j=\zeta^j\) and two fixed anchors \(x_1,x_{-1}\), map a
\(d\)-subset \(U\) of the other exponents to
\(R_U=P_U(x_1)/P_U(x_{-1})\). Let \(n=(p-3)/2\).
There are exactly
\[
 \sum_{h=0}^{\min(d,2n+1-d)} \binom nh 2^h                        \tag{2}
\]
distinct values over the complex numbers. In particular at \(d=n\)
the number is \(3^n\).

**Unit calculation.** We give the nonvanishing detail to specify
precisely the analytic input. Put \(l(a)=\log|1-\zeta^a|\) on
\(G=(\mathbb Z/p)^\times/\{\pm1\}\). All its multiplicative Fourier
coefficients are nonzero. The trivial coefficient is
\((\log p)/2\). For a nontrivial even character \(\chi\), expand
\(\log|1-t\zeta^a|\) for \(0<t<1\), sum over \(a\ne0\), and let
\(t\uparrow1\). The full sum weighted by \(\chi(a)\) is
\[
              -\mathfrak g(\chi)L(1,\overline\chi),
 \qquad \mathfrak g(\chi)=\sum_{a\ne0}\chi(a)\zeta^a .
\]
Indeed the two complex exponentials in each cosine give the same sum,
and summation by parts justifies the Abel limit by bounded character
partial sums. The squared modulus of the Gauss sum is \(p\), by setting
\(a=ub\) in its square and summing first over \(b\ne0\).

For nonreal \(\chi\), a zero of its \(L\)-series at 1 would also be
a zero for the conjugate. Each nonprincipal series with bounded
character sums has bounded first derivative on \([1,2]\), by summation
by parts against \((\log n)n^{-s}\). The principal series is bounded by
\(1+1/(s-1)\) for \(s>1\). Hence the product over all characters
would tend to zero. Yet for \(s>1\) its absolutely convergent Euler
product has every local factor at a prime \(\ell\ne p\) equal to
\((1-\ell^{-f s})^{-(p-1)/f}\ge1\), with \(f\) the order of
\(\ell\bmod p\). This is impossible. For the nonprincipal real even
character, vanishing of the weighted logarithm would make the two
products \(\prod_{\chi(a)=\pm1}(1-\zeta^a)\) equal, since each is
positive by pairing \(a,-a\). Their common value would be rational by
Galois symmetry and square to \(p\), also impossible.

It follows that an integer vector on \(G\) whose dot product with
every multiplicative translate of \(l\) is zero vanishes, by Fourier
inversion.

**Orientation classification.** Suppose \(R_U=R_V\) and put
\(m_a=1_U(a)-1_V(a)\), \(D_a=m_a-m_{-a}\). Take logarithms of absolute
values after every automorphism \(\zeta\mapsto\zeta^u\). This gives
\(\sum_{a\ne1}D_a l(u(1-a))=0\). Grouping opposite arguments and
using the unit calculation gives
\(D_{1+b}+D_{1-b}=0\) for every \(b\ne0\). It holds at zero as well,
since both anchors are excluded. Thus \(D_{b+1}=D_{b-1}\) for all
\(b\), forcing \(D=0\). Conversely each inverse pair contributes
\(\zeta^2\) to \(R_U\) and exponent 0 contributes \(-\zeta\).
At fixed \(d\) the value is therefore determined exactly by the
signed orientations \(1_U(a)-1_U(-a)\). For \(h\) nonzero orientations
choose their pairs and signs, fill any remaining size using whole
pairs and the singleton for parity. The feasibility inequalities are
\(h\le d\le 2n+1-h\). This proves (2).

In a finite field at most \(q_*-1\) nonzero ratios are possible at each
fixed size. Indeed, for \(x\ne z^{\pm1}\) in the group,
\[
  z^{-1}\frac{z-x}{z^{-1}-x}
  =\frac{z-x}{1-zx}
  =\frac{z^{-1}-x^{-1}}{1-z^{-1}x^{-1}} .
\]
Thus \(z^{-d}R_U\) is fixed by the \(q_*\)-power map, whether it
inverts or fixes the sites. If \(q_*-1<3^n\), choose one representative for each orientation at \(d=n\)
and collide two of them. The system
\[
    F|_U=0,\quad G|_V=0,\quad F(x_{\pm1})=G(x_{\pm1}),\qquad
    \deg F,\deg G\le n
\]
has a nonzero solution in the finite field and only zero in
characteristic zero. Indeed \(F,G\) must separately be scalar
multiples of their root products, and both scalars must be nonzero
for a nonzero solution. The conclusion also holds for disjoint masks
at a possibly smaller cap after cancellation of \(U\cap V\).
Alternatively shared roots are triple agreements in the original
system. These are square systems with \(2n+2\) equations. The argument
gives a lower bound on the field size needed to preserve all ranks.
It does not bound the maximum dimension loss by one.

**The extra anchors in Section 3.** For any two anchors the above
classification is the same after an affine change of exponent
coordinates. Equality of the two ratios forces \(m\) to be invariant
under reflection in their midpoint. For three distinct anchors,
two such reflections compose to a nonzero translation. Then \(m\) is
constant and vanishes at the excluded anchors. Therefore the disjoint
nonempty products from Section 3, with \(2c\ge4\) anchors, can never
be proportional there in characteristic zero. The original degree
cap after adding \(H\) has the same obstruction, since all its assigned
common roots must divide both messages. This proves a genuine transfer
failure for the prescribed agreement pattern in every instance of (1).

The same three-anchor argument gives a variant without inversion
pairing. Choose \(b\ge3\) anchors among the \(p\) sites and replace
(1) by \(\binom{p-b}{d}>(q-1)^{b-1}\). A normalized-product collision
now directly supplies Section 2 with \(b\le D\le d\) after cancellation.
This finite-field construction itself works on arbitrary distinct
sites. The orientation classification and the characteristic-zero
separation use the prime cycle.
