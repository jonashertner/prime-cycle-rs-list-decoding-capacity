# Transfer to small residue characteristics

## The quantifier that matters

Fix a rational site constraint system **before choosing the
characteristic**. It can vary arbitrarily with the cycle prime $p$.
Take fixed vector dimension $m$, integral rows of squared length
at most $B\ge1$ and minimum nonzero solution degree $d$ over
$\mathbb Q(\zeta_p)$. For each prime $\ell\ne p$ let $d_\ell$
be the least such degree in characteristic $\ell$, minimized over
all choices of primitive root. Work over an algebraic closure.
Put $b_\ell=|\langle-1,\ell\rangle|$ modulo $p$. Then
$$
 \prod_{\ell\ne p}\ell^{b_\ell(d-d_\ell)}
 \le (Bd)^{md(p-1)/2} p^{-md(d-1)/2}                              \tag{1}
$$
for $d>0$, with no losses when $d=0$.

Use the **same** nonzero $md$-row square at degree $d-1$ as
in [higher.md](prime_rs/higher.md), equation (9). At the
worst primitive root, a minimal solution gives $d-d_\ell$ independent
vectors at this cap by monomial shifts, if the loss is positive.
Frobenius on the coefficients and inversion with polynomial reversal
preserve this lower bound throughout its $b_\ell$-element orbit.
Each prime ideal contributes a determinant valuation at least the
rank loss by elementary row operations in its local ring. Counting
residue degrees counts each conjugate once. The resulting powers
of distinct rational primes divide the same absolute norm. The
factor at $p$ and the upper bound are exactly those in (9).
All losses are nonnegative by rank under reduction. The argument
also proves finiteness of the exceptional support. The extension
degree beyond that containing the sites is immaterial.

For loss at least $\epsilon p$, let $\mathcal B$ denote the bad primes.
Taking logs and using $0\le d\le p$ gives
$$
 \sum_{\ell\in\mathcal B} b_\ell\log_2\ell
 \le C=\frac{m}{2\epsilon}\left(\frac p4\log_2 p+(p-1)\log_2 B\right).
                                                                         \tag{2}
$$
Here $d\le p$ follows by multiplying a constant vector by $X^p-1$.
The only optimization used is $d(p-d)\le p^2/4$.

## A quantitative sieve below the cycle size

For a fixed integer $k\ge1$, real $Y\ge1$, and $X^k<p$,
$$
 \#\{\ell\in\mathcal B:\ell\le X\}
 \le \sum_{b\mid p-1,\,b\le Y}
      \max\{a\ge0:\binom{a+k-1}{k}\le b\}
      + C/Y.                                                        \tag{3}
$$
The maximum is over integers. In the bucket $b_\ell=b$, every
$k$-fold product with repetition belongs to the unique order $b$
subgroup. All products are below $p$ and are distinct integers by
unique factorization. Thus their residues are distinct. Larger
buckets use (2) and $\log_2\ell\ge1$.

With $Y=p^{k/(k+1)}$, this gives at most
$$
 (k!)^{1/k}\tau(p-1)p^{1/(k+1)}+C p^{-k/(k+1)}
$$
exceptions. Here $\tau$ counts divisors. In particular, for **every**
fixed $0<\alpha\le1$, take $k=\lfloor1/\alpha\rfloor$ and the
range $\ell<p^\alpha$. For a fixed alphabet and dimension the
exceptional count for loss at least $p/\lceil\log_2 p\rceil$ is
$p^{1/(k+1)+o(1)}$ or smaller. Indeed the logarithmic factors
are subpolynomial and $\tau(n)=n^{o(1)}$, since for any $a>0$,
$e+1\le 2^e\le q^{ae}$ on prime powers $q^e$ with $q\ge2^{1/a}$
and the finitely many smaller primes cost a fixed factor each.
Since $1/(k+1)<\alpha$, even the elementary Chebyshev prime
counting bound gives a vanishing **fraction** of exceptions.
The range $\ell<p^\alpha$ can be far below $p$. This uses no
conjecture on primitive roots.

The same conclusion holds for families of $p^{o(1)}$ systems by
a union bound. For example take any such preassigned family of
lists of hit masks, and include all sublists for fixed $L$.
Outside the exceptional primes, the v1 fixed-dimension minimum
formula and (2) imply the same asymptotic duplicate bound as in
characteristic zero. Indeed, a violation by a fixed positive
fraction would have a minimal violating sublist. Its partition
scores as in search.md force the characteristic-zero minimum
above the degree cap by a fixed fraction of $p$, contradicting
the loss bound. This works for every field extension containing
the sites and every generator. A received word chosen after the
field may produce masks outside the family. No union bound over
all hit masks follows from (3).

For a concrete two-coordinate marking use $m=B=2$, $p=2^h-1$
prime and $\epsilon=1/v$. The comparator in sieve.py bounds
$4\sum b_\ell\lfloor\log_2\ell\rfloor$ by
$v(ph+4(p-1))$. The largest possible count uses the smallest
costs first. The script obtains $b_\ell$ by factoring $p-1$
and testing orders exactly. The prime checks for the large
Mersenne rows use the Lucas-Lehmer criterion. All finite tables
use these integer comparisons, with no asymptotic substitutions.

## A much smaller exceptional set for the cubic character

Suppose $p\equiv1\bmod3$ and $p\ge 10^{28}$. For the character
partition, let $\mathcal E$ be the residue primes other than $3,p$
where the degree can be at most $11p/27$ at some primitive root.
Then
$$
                         \prod_{\ell\in\mathcal E}\ell < p^{10}.      \tag{4}
$$
In particular every $\ell\ge p^{10}$ is safe for this threshold,
and there are at most $10\log_2 p$ possible exceptions below it.
For every prime in $\mathcal E$, both conjugate reductions of
the character Hankel matrix have rank at most $11p/27+1$
by [fieldrank.md](prime_rs/fieldrank.md), since either character
choice differs by a permutation of the three targets. Fix a
nonzero minor of its characteristic-zero rank $R$. As in
[transfer.md](prime_rs/transfer.md), Section 3, its Eisenstein
norm has a factor of $p^{\max(0,R-(p+2)/3)}$. For each bad prime
it also has the factor $\ell^{2(R-\lfloor11p/27\rfloor-1)}$.
All these factors multiply. The upper bound $R^R\le p^R$ implies
$$
 \left(\prod_{\ell\in\mathcal E}\ell\right)^{2(R-11p/27-1)}
 \le p^{(p+2)/3}.
$$
The last row of spectral.md gives $R>4244p/10000$, and
$20(4244p/10000-11p/27-1)>(p+2)/3$. This proves (4).
The finite ledger charges 3 separately and multiplies the
smallest eligible primes until (4) would fail.

Neither (3) nor (4) identifies a particular small good prime
without further checks. The examples of small.md explain the
importance of this distinction.
