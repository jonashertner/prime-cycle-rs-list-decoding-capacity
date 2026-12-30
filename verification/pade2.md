# A differential Hankel inequality for the logarithmic Padé test

Work in the auxiliary field $\mathbb F_p$. Let $p$ be an odd prime,
$r,g\ge1$, $H\ge0$, $2(H+r)+g\le p$. Suppose a nonzero polynomial
pair satisfies
$$
 A\left(\frac{y}{\log(1+y)}\right)^r=B\bmod y^M,\qquad
 M=g+2H+r,\qquad \deg A\le H,\quad \deg B\le H+r .
$$
Only the terms of the logarithm in degrees below $p$ are used. For
**every** integer $m\ge1$ with $r+2m-1<p$ one has
$$
 \boxed{\quad m(g-m+1)\le r+(m^2+1)H.\quad}                         \tag{1}
$$
This applies to all marked subsets in the reduction of
[overlap.md](prime_rs/overlap.md), with its definitions
$g=n-2D$, $H=D-d-\beta$. In particular $g\le (r+H)/m+m(H+1)-1$.
Whenever $H=o(p)$ this proves $g=o(p)$ effectively even for $r$
proportional to $p$. For example, for $H=0$ take
$m=\lceil\sqrt r\rceil$ to get $g\le 2\sqrt r$ when the size condition
holds. For general $H$ the bound can be combined with $g\le H+r$.
It does not alone give $g<5p/27$ for all possible profiles.

## Proof

Since $M$ exceeds both degree bounds, $A,B$ have the same finite
order $v$ at zero. Divide both by $y^v$ and replace $H,g$ by
$H-v,g+v$. This strengthens (1) and only reduces the required
precision by $v$. Thus take $A(0)B(0)\ne0$.

Set $x=1+y$, $\theta=x\,d/dx$, $L=\log(1+y)$ truncated at degree
$p-1$, and
$$
 T=\frac{B}{y^r A},\qquad
 u_j=\frac{(-1)^j\theta^j T}{(r)_j},\qquad
 (r)_j=\prod_{i=0}^{j-1}(r+i),\qquad
 \Delta=\det(u_{i+j})_{0\le i,j\le m}.
$$
Every denominator in the normalization is nonzero. The congruence
gives $T=L^{-r}+O(y^{M-r})$ in formal Laurent series. Since
$\theta L=1+O(y^{p-1})$ and $M\le p-1$, induction yields
$$
 u_j=L^{-r-j}+O(y^{M-r-j})\qquad (0\le j\le 2m).
$$
Scale entry $(i,j)$ by $y^{r+i+j}$. The resulting matrix is congruent
modulo $y^M$ to the rank-one matrix $((y/L)^{r+i+j})$. In its
multilinear determinant expansion every nonzero term uses at least
$m$ error columns. Writing $k=m+1$, it follows that
$$
 P=y^{kr+km} A^{k^2}\Delta
$$
has a zero of order at least $mM$ at $x=1$. This is a polynomial.
Indeed each $\theta^j T$ has denominator dividing $y^{r+j}A^{j+1}$.
The sum of the indices across every determinant term is $km$.

### Nonvanishing

At $x=0$ let $s$ be the Laurent order of $T$. If $s\ne0$ then
$0<|s|\le H+r<p$, and the leading terms of the entries are
$C x^s(-s)^{i+j}/(r)_{i+j}$ with $C\ne0$. The constant determinant
after removing the powers, scalars and row and column factors
is nonzero. In fact for any length $b$ the matrix
$(1/(a)_{i+j})_{0\le i,j<b}$ is invertible whenever the indicated
rising factorials are nonzero and $b\le p$. Multiply row $i$ by
$(a)_{i+b-1}$. Its entries are evaluations at $a+i$ of the monic
polynomials $(X+j)_{b-1-j}$ of distinct degrees $b-1-j$. The
evaluation points are distinct.

If $s=0$ write $T=c+C x^t+O(x^{t+1})$ with $cC\ne0$.
Such a $t$ exists because $T$ has a pole at $x=1$. The numerator
of $T-c$ gives $1\le t\le H+r<p$. Only entry $(0,0)$ has a constant
term. The coefficient of $x^{mt}$ in $\Delta$ comes from that
entry and the leading terms of the other principal block. It is
nonzero by the same evaluation argument with $a=r+2$, $b=m$.
Consequently $P\ne0$.

### Endpoint accounting

At $x=0$ let $e$ be the order of $A(x-1)$. If $e=0$ then $T$ is
regular and all entries except possibly $(0,0)$ vanish there.
If $e>0$ each entry has pole order at most $e$, since $\theta$
preserves Laurent order or increases it. Hence $P$ vanishes to
order at least $m$ in the first case and at least
$(k^2-k)e\ge m$ in the second.

At infinity put $e=H-\deg A$. If $e=0$, $T$ is regular and all
positive derivatives vanish there, using
$\theta=-z\,d/dz$ in $z=1/x$. Otherwise each entry has pole order
at most $e$. These cases give
$$
 \deg P\le kr+km+k^2H-m .
$$
Counting the two finite zeros now gives
$mM+m\le kr+km+k^2H-m$. Substitution gives (1).

## A refinement for repeated poles

Keep $v=0$ as above and use the reduced rational function $T$.
Let $b$ count its distinct poles over the algebraic closure outside
$\{0,1,\infty\}$, let $l$ count the regular points among
$\{0,\infty\}$, and let $r+h$ be its degree as a rational map.
Thus $h\le H$ and $b\le h$. One also has
$$
 m(g-m-1+l)\le r+(m+1)h-2mH+m(m+1)b.                         \tag{2}
$$
At any pole of order $a$ outside the three exceptional points, the
pole order of $\Delta$ is at most $ka+km$ by differentiation. At
either endpoint $0,\infty$ it is at most $ka$ if there is a pole
and there is a zero of order at least $m$ otherwise. At $1$ the
order is at least $mM-kr-km$. Summing the orders of the nonzero
rational function $\Delta$ gives
$$
 mM-kr-km+ml\le kh+kmb,
$$
which yields (2). This records a saving for each repeated pole.
For instance with $m=2$ it implies $2g\le r-H+6b+6$. Thus if
$H\ge 3p/50$, $r\le4p/25$, $b\le p/25$, and $p\ge 200$, one has
$g<5p/27$. This condition on the pole count is additional information.

## A limitation from sixth roots

The large-$r$ range left over at positive $H/p$ already occurs
for actual reduced exponent assignments. For $p=6q+1$ prime take
$\mu$ a generator of the sixth roots of unity in $\mathbb F_p$.
On nonzero exponents use the three colors given by
$$
                  X^q+\mu X^{-q}.
$$
Indeed $X^q$ runs through the sixth roots, each $q$ times. Two
distinct roots $s,t$ give the same value exactly when $st=\mu$,
and the involution $s\mapsto\mu/s$ has no fixed points. The
primitive pair $(X^{2q}+\mu,X^q)$ therefore has $d=2q$, $r=q$,
and every color occurs $2q$ times. Assign zero any of the three
colors, so the primitive pair misses it. Multiplication by $X$
provides a reduced solution with $\beta=1$. The cross product with
the primitive pair proves uniqueness of the reduced ratio at
caps $D$ with $2q+D<6q$ by the $6q$ correct marks.

The three values sum to zero, since each pair records the sum of
its two roots and all six roots sum to zero. The exponent is already
centered as well. With $z=1/X$, the reciprocal expansion is
$$
 \frac{G}{f}=\frac{z^q}{1+\mu z^{2q}}
          =z^q-\mu z^{3q}+O(z^{5q}).
$$
The gap from the leading term to the first correction is $2q$,
at least four for $p\ge13$.

At $D=\lfloor11p/27\rfloor$ and large $p$ the ratios
$(g,H,r)/p$ approach $(5/27,2/27,1/6)$. These proportions pass
both $g\le H+r$ and (1) for every $m$, since
$r/m+(m+1/m)H\ge 2\sqrt{(r+H)H}$.
This example is confined to the reduced exponent problem. It
does not certify a Padé pair or a cyclotomic solution at that cap.

## Exact controls

Run `python3 -B pade2.py`. The tests use direct elimination on the
coefficients above $\deg B$, and independently check the rising
factorial matrices. The example at $p=31$, $r=10$, $H=2$, $g=6$
warns against replacing the conclusion by $g\le 4$.
The script also checks the three fibers and the reciprocal expansion
of the sixth-root example at every applicable prime from 13 to 307.
These are tests over $\mathbb F_p$.
