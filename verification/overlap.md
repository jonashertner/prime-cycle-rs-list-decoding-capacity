# A partial-density obstruction from the place above p

**Unconditional theorem with an explicit case distinction.** It covers
arbitrary missing sites in a prime cycle. If the reduced exponent map
is unramified at infinity, then
\[
                    2D+1\ \ge\ n.
\]
Here n is the number of marked sites, D the polynomial degree bound and
$\beta$ counts canceled marks that no longer fit after primitive reduction.
In particular the leading constant is $1/2$ on this class. At dimension
K this gives the agreement bound $3A\le 2K+p-1$ for three codewords,
**uniformly over every triple overlap and every set of missing marks**.
For $1/4<K/p<1$ this is strictly below the radius expressed as
Johnson agreement $\sqrt{K/p}$, since
$2x^2-3x+1=(2x-1)(x-1)$ with $x=\sqrt{K/p}$.

There is no assumption that all three color classes are equal in size.
The ramified case has a weaker inequality and an exact finite-prime
test. Large ramification is a real remaining restriction.

## 1. Intrinsic data computable before any cyclotomic lift

Let $p\ge7$ be prime, $\zeta$ a primitive p-th root in characteristic
zero, and $S\subset\mathbb F_p$ a set of n exponents. Assign to each
$i\in S$ one projective value $c_i$ among $0,1,\infty$. A pair
of polynomials of degrees at most D satisfies the marks if the vector
of values at $\zeta^i$ lies in the indicated one-dimensional space.
Even the zero vector at a marked point is allowed. Suppose a nonzero
solution exists over $\mathbb Q(\zeta)$ and each color has size at most D.
This size condition automatically holds when the polynomials are linearly
independent. The interesting case is $n>2D$.

Consider the analogous pair problem over $\mathbb F_p$, replacing
$\zeta^i$ by i itself. A solution of degree at most D exists by the
local reduction below. Every solution is linearly independent in its
two coordinates. A constant projective ratio would require the common
factor to vanish at at least $n-D>D$ points. Any two solutions have
identical projective ratio since their cross product vanishes at n
points in degree at most $2D$. Divide out the gcd to obtain the
unique primitive pair up to a scalar. Write d for its degree, meaning
the larger coordinate degree. Let $\beta$ be the number of marks where
the primitive pair has the wrong projective value. Thus
\[
 d+\beta\le D,\qquad n-\beta\le 3d.
\]
Every wrong mark is a root of the canceled factor. The last inequality
counts roots of the three nonzero linear combinations separately.

Apply a constant invertible two-by-two change in the target so the
primitive pair $f_0,g_0$ has degrees $d,d-r$, with leading coefficients
one. Here $1\le r\le d$ is intrinsic. It is the local mapping degree
at the point at infinity of the exponent line. The change may be
lifted using any representatives integral at the place above p, and
is applied to the marked lines as well. These lines are not required
to remain literally $0,1,\infty$ in the new coordinates.

## 2. The diagonal Padé condition

Set
\[
 \delta=d+\beta,\qquad H=D-\delta,\qquad g=n-2D>0 .
\]
There must exist polynomials $A_1,B_1\in\mathbb F_p[y]$, not both
zero, satisfying
\[
 \deg A_1\le H,\qquad\deg B_1\le H+r,\qquad
 A_1(y)=\left(\frac{\log(1+y)}y\right)^r B_1(y)
                                  \pmod{y^{g+2H+r}}.                  \tag{1}
\]
Use only finite truncations of the logarithm. In fact
$g+2H+r=n-2\delta+r\le p-1$. This statement makes no assumption of
separability or nonvanishing at a specific site. Its precision exceeds
the count of unknowns minus one by exactly $g-1$.

**Proof.** Use the discrete valuation ring at $\pi=\zeta-1$. One
can take $\mathbb Z_p[\pi]$, since $\Phi_p(1+X)$ is Eisenstein.
In particular p is a unit times $\pi^{p-1}$. Take the uniformizer
$t=\sum_{a=1}^{p-1}(-1)^{a-1}\pi^a/a$. Reduction modulo $t^{p-1}$
identifies the quotient with $\mathbb F_p[t]/(t^{p-1})$, by the valuation
of the first nonzero digit. Substitute $X=1+tY$ in the cyclotomic pair.
Scale both polynomials together to integral coefficients, at least one
a unit. Their marked arguments become
\[
 (\zeta^i-1)/t=\sum_{a=1}^{p-1} i^a t^{a-1}/a!\pmod{t^{p-1}} .
\]
Indeed the characteristic-zero series identity for exponentiation
of $i\log(1+\pi)$ holds through order $p-1$ with p-integral coefficients.
Reducing at $t=0$ gives the solution claimed in Section 1. Now apply
the target change there with constant digits modulo $t^{p-1}$. Call the
transformed polynomial pair $F(Y,t),G(Y,t)$, with coefficients
$F_j(Y),G_j(Y)$ of $t^j$ for $0\le j<p-1$. In particular
$F_0=Cf_0,G_0=Cg_0$ for a polynomial C of degree at least $\beta$.

Define the diagonal index **before** choosing the precision by
\[
 L=\max_{0\le j<p-1}\{\deg F_j-j,\ \deg G_j-j+r\}.
\]
Thus $\delta\le L\le D+r$. Put
$J=n-\delta-L+r$, so $0<g\le J\le p-1$.
Use $E(v)=\sum_{a=1}^{p-1}v^a/a!$ and $Y=E(tx)/t$. Each t
coefficient of order $j<J$ in
\[
                      F(Y,t)g_0(x)-G(Y,t)f_0(x)
\]
has x degree at most $L+d-r+j<n-\beta$. Indeed a monomial
$t^a Y^b$ contributes degree $b+j-a$ in x at order j. The
coefficient vanishes at every correct mark, so it is zero. No
division by C at a site is needed.

Write $A_*$ for the polynomial whose coefficient of $y^j$ is
$[Y^{L+j}]F_j$, and $B_*$ for the analogous one using
$[Y^{L-r+j}]G_j$. They have degree at most $D-L$ and $D-L+r$
respectively and are not both zero. Substitute $x=v/t$ in the
cross product and take its Laurent coefficient of $t^{-(L+d-r)}$.
All terms of v degree below $J+L+d-r$ vanish, by the coefficient
identities just proved. Only the top terms of $f_0,g_0$ and the
indicated diagonal contribute. The coefficient is
\[
 v^{d-r}E(v)^{L-r}
       \left(E(v)^r A_*(E(v))-v^r B_*(E(v))\right).
\]
The prefactor has order $L+d-2r$. Divide the bracket by $E(v)^r$
and compose with the inverse series $v=\log(1+y)$.
This gives
\[
           A_*=(\log(1+y)/y)^r B_*\pmod{y^J}.
\]
Indeed $E(\log(1+y))=y\bmod y^p$, enough precision even for the
unit $v/E(v)$ as $J\le p-1$. Since $J-(D-L+r)=n-\delta-D>0$,
$A_*=0$ would force $B_*=0$. Thus $L\le D$. Multiplying both
polynomials by $y^{L-\delta}$ gives (1).

## 3. Two all-prime inequalities

**Unramified case.** If $r=1$ then $g\le1$. Otherwise (1) gives
$y A_1=(\log(1+y)) B_1$ through degree $2H+3$. Put $m=H+1$.
The m+1 coefficients in degrees $m+1,\ldots,2m+1$ of the right
side have to vanish. Their matrix on the coefficients of $B_1$,
up to signs on rows and columns, is
\[
         (1/(i-j))_{m+1\le i\le 2m+1,\ 0\le j\le m}.
\]
Since $2m+1\le g+2H+1\le p-1$, the Cauchy determinant is nonzero.
Both polynomials would vanish. Hence $2D+1\ge n$. If $n$ is odd
this lower bound equals the elementary coefficient-count upper
bound for the homogeneous mark problem.

**General case.** For every r,
\[
              g\le H+r,\qquad 9D\ge4n+2\beta-3r .               \tag{2}
\]
To prove the first claim use the rational function
$R(1+y)=y^r A_1(y)/B_1(y)$. Let v be the common order of
$A_1,B_1$ at zero, equal because the modulus in (1) exceeds
both degrees. After cancellation the degree of R is at most
$H+r-v$, and R has order r at 1. It satisfies
\[
 R(x^2)-2^r R(x)=0\pmod{(x-1)^{g+2H+2r-v}} .
\]
This follows from (1) at $x=1+y$, because the two truncated logarithms
agree up to the factor two modulo $y^p$. Raising to power r gives
agreement through order at least $p+r-1\ge g+2H+2r-v$.
The left side is not identically zero, since composing a nonconstant
rational function with the square map doubles its degree. Its
numerator has degree at most $3(H+r-v)$, proving the claim.
Rearranging gives $3D\ge n+\delta-r$. Since
$3\delta\ge n+2\beta$, (2) follows. In particular this is strictly
above $11n/27$ when $9r<n+6\beta$.

## 4. Arbitrary triple overlaps

Use the whole p-cycle, and messages of degree at most $k=K-1$.
Suppose three distinct messages have at least A hits each on a word.
Let s count positions where all three hit, n count positions where
exactly two hit, and $u=p-n$ count everything outside these n marks.
The removed fraction is $u/p$ in this notation. Then
\[
       3A\le p+n+2s,\qquad s\le u,\qquad s\ge3A-2p.
\]
The first inequality allows even all singleton hits. Subtract one
message from each of the other two and divide by the common product
on the s positions. The resulting two polynomials have degree
at most $D=k-s$ and satisfy three-color marks on the pair positions.
Each class has size at most D by distinctness of the messages. If more
sites have all three message values equal but the word misses them,
nothing changes. If $n\le2D$ then $3A\le p+2k$ already.
Otherwise Section 3 gives the following.

* For $r=1$, $3A\le p+2k+1$.
* Always $12A\le 4p+9k-s-2\beta+3r$, hence
  $15A\le 6p+9k-2\beta+3r$.

For an exact finite test let
\[
 g_*=3A-p-2k,\quad M=p+k-2A,\quad D_*=2p-3A+k .
\]
If $M<0$ then two messages alone are impossible, by intersecting
their hit sets. Assume $g_*\ge2$ and $M\ge0$. Necessarily
\[
 g=n-2D\ge g_*,\quad D\le D_*,\quad
 0\le H\le M,\quad 1\le r\le D_*-H.
\]
Indeed $3H\le3D-n=D-g\le D_*-g_*=3M$.
For every such $H,r$, test (1) with g replaced by the smaller
$g_*$. The largest possible precision is at most
$g_*+M+D_*=2p-2A$. The script uses it only when below p.
With $v_i=[y^i](y/\log(1+y))^r$, a necessary condition is
rank below $H+1$ in the matrix
\[
      (v_{r+1+i+j})_{0\le i<g_*+H-1,\ 0\le j\le H}.
\]
Indeed invert the logarithmic unit in (1), multiply by $A_1$ and
force coefficients above $H+r$ to vanish. The columns are in
reverse order. For each r the script keeps an echelon basis of
columns with the maximum possible number of rows. At width
$H+1$ the rank of the indicated row prefix equals the number of
pivots inside it. This follows because a vector with a later first
pivot vanishes on that prefix. Selected cases are cross-checked
by using the opposite logarithmic unit without incremental updates.

**Finite result.** In overlap.csv take $K=\lfloor p/2\rfloor$,
$A=\lfloor\sqrt{kp-1}\rfloor$. For $p=37$ and every prime
$43\le p\le307$, there is no triple in characteristic zero at
this A, across **all** overlaps. Each of the 51 assertions is
strictly past the ordinary Johnson threshold $A^2=kp$.
This is an exact finite list, not a proof by extrapolation.
When $g_*<2$ the script records no test and no conclusion.
At 307 there are 2926 parameter pairs, no surviving matrix,
$K=153,k=152,A=216,g_*=37,M=27$.

### From characteristic zero to finite fields

Fix an exponent assignment and D where a nonzero solution was
excluded in characteristic zero. The homogeneous matrix has
$2D+2$ columns, with rows formed from $1,\zeta^i,\ldots,\zeta^{iD}$
in one or both blocks, using signs. A nonzero maximal minor has
nonzero integer norm of absolute value at most
$(2D+2)^{(D+1)(p-1)}$ by Hadamard at every conjugate.
For a rational prime $\ell\ne p$, each irreducible factor of
$\Phi_p$ over the field of size $\ell$ has degree
$w=\operatorname{ord}_p(\ell)$ by the Frobenius orbit. If
the minor disappears under reduction, its norm is divisible by
$\ell^w$. Indeed in the multiplication matrix on the cyclotomic
integer basis the image modulo $\ell$ vanishes on a quotient
of dimension w. Integral row reduction modulo $\ell$ makes w
rows divisible by $\ell$. Thus every conclusion for this D
transfers if
\[
        \ell^w>(2D+2)^{(D+1)(p-1)}.
\]
Use the field of size $\ell^a$ for any multiple a of w.
For the finite all-overlap conclusions use $D_*$ in place of D.
No factor for the number of words or assignments is needed.
This is only a sufficient bound on characteristic. The explicit
failure below shows the prime cannot simply be ignored.

## 5. Exact controls and a split-prime failure

For each p tested, the script compares exponent interpolation with
evaluation on a genuine multiplicative cycle over the least split
prime $\ell\equiv1\pmod p$. It uses the following unramified
exponent maps. Domain labels can be changed by a projective map
on the target.

* If $p\equiv1\pmod3$, use $(x/(x-1))^{(p-1)/3}$ on the p
  exponents except 0 and 1.
* Otherwise choose the least positive nonsquare v, $t^2=v$, and
  take $((x-t)/(x+t))^{(p+1)/3}$ on all exponents. The inner
  quotient has norm one since $t^p=-t$. Thus the three values
  are cubic roots of unity, and the resulting three-color map
  can be defined over $\mathbb F_p$. Indeed the target change
  taking these three values to $0,1,\infty$ gives a rational
  function fixed by Frobenius on coefficients. Conjugation
  inverts both the map and each of the three values before this
  change. Uniqueness of the target transformation proves descent.

In both cases the inner map is Möbius and infinity is sent to
one. The exponent is nonzero modulo p, so $r=1$. The constructed
map has degree d in the ledger and $n>2d$, so it is the unique
primitive reduction up to target coordinates whenever $2D<n$ and
$D\ge d$. The script compares the exponent kernel in degree d
with the cycle kernel in degree $D_{\rm test}=(n-3)/2$.
To compute kernels over any field assign the two largest color
sets the constraints $F=0$ and $G=0$, respectively. Remove their
monic products from the two polynomials separately. The third
set imposes $F=G$ and an ordinary evaluation matrix gives the
nullity. Empty multiplier ranges are allowed.

At $p=307$ retain only the first 91 exponents in each of the
three colors in increasing integer order. Then $n=273$.
The omitted 34 sites, if used for triple hits, give
$34/307>7/72$. The required degree would be
$152-34=118$. Direct rank over $\mathbb F_{1229}$ with
$\zeta=16$ has nullity zero at 135 and one at 136.
The same minimum 136 holds in characteristic zero by Section 3
and dimension counting. This is a particular balanced assignment.

**Finite counterexample.** Take $p=53$, $\ell=107$, $\zeta=4$.
Use the second exponent construction with $t^2=2$, removing
exponents 5 and 48. The three colors, read as pairs in the basis
$1,t$, are $(1,0),(26,24),(26,29)$, each with 17 marks.
The minimum homogeneous degree is 25 over the cyclotomic field
by the preceding unramified argument and dimension counting. But
it is **23** over $\mathbb F_{107}$. In ascending coefficient
order the following pair witnesses this.
```
F = [88,60,38,11,91,12,46,7,54,56,63,31,76,44,51,53,100,61,95,16,96,69,47,19]
G = [89,20,106,10,89,93,37,19,67,22,90,38,7,27,73,13,12,98,81,105,106,68,67,1]
```
The marking equations are $F=0,G=0,F-G=0$ respectively, with
no marked common zero. Nullity is zero in degree 22. Put
$M_0=(X-4^5)(X-4^{48})$. The three codewords
$0,M_0F,M_0G$ have degree at most 25. The majority word makes
each agree at exactly 36 sites, with $36^2<25\cdot53$.
This disproves automatic transfer of the characteristic-zero
conclusion at that threshold. It does not refute all possible
improvements past Johnson in that field.

**Other limitations.** The hypothesis $r=1$ is substantive.
For the six exponent marks $\{\pm1\},\{\pm2\},\{\pm3\}$,
use a different color on each pair. The exponent map $x^2$
gives $r=2$, and $X+1/X$ realizes the assignment in degree
two on the cycle, after a target change. This works for every
tested p in both characteristics. It has low density.

Also (1) need not have maximal column rank just because there
are extra equations. At $p=23,r=4,H=4,g=4$, the ascending
coefficient lists
```
A_1 = [4,8,22,18,12]
B_1 = [4,16,12,3,12,7,19,21,1]
```
satisfy (1) to precision 16. In the sweep $1\le r\le8$,
$0\le H\le7$ over primes 7 through 307, impose the additional
test range $2H+2r+g\le p-1$. For $g=2,3,4,5,6$ the counts
with a nonzero solution are respectively 930, 34, 12, 0, 0.
These are Padé obstructions alone. They are not counts of
realizable markings.
