# Cubic characters in finite characteristic

**Scope.** Let $p\equiv1\pmod3$ be prime, and $\zeta$ a primitive
$p$-th root over a field of characteristic $\ell\ne p$.
Color the exponents $x\in\mathbb F_p^*$ by the three cosets of the
cubes, and put 0 in the cube class. Use the degree convention of
band.md, so $D$ is the least common degree cap of a nonzero pair of
polynomials with values in the three specified lines at $\zeta^x$.
Allow simultaneous zeros. All arguments are invariant under permuting
the lines and under extending the constants, by linear algebra.

The following conclusions concern this particular coloring.

* For $p\ge 10^{28}$ and $\ell\ge p^{49}$ we have $D>11p/27$.
  Only the residue characteristic enters the size condition.
* For every applicable p from 7 through 307 the same strict bound
  holds in every characteristic other than p, with precisely the
  exceptions in Section 3. These have $p=31$, $\ell=2$, $D=12$.
  There is no claim for the intervening primes.

## 1. The rank inequality

Put $m=(p-1)/2$. For $\ell\ne3$ change the three lines to
$F=c(x)G$ with $c(x)=\chi(x)$ on nonzero exponents and $c(0)=1$,
where $\chi$ has order three. Put $b(x)=\chi(x)^{-1}$ for $x\ne0$.
For $\ell=3$ instead use an onto additive logarithm
$\psi:\mathbb F_p^*\to(\mathbb F_3,+)$ and take $b(x)=c(x)=\psi(x)$
on nonzero exponents and $c(0)=0$.
Let $H=(b(1+i+j))_{0\le i,j<m}$. Then
$$
                       D\ge\operatorname{rank}H-1.
$$

Indeed suppose $D<m$. The polynomial G is nonzero, since otherwise
F vanishes everywhere. For $j\ne0$ the unnormalized transform
$\sum_x c(x)\zeta^{-jx}$ equals $1+\tau b(j)$ in the first case
and $\tau+b(j)$ in the second, with
$\tau=\sum_{x\ne0}c(x)\zeta^{-x}$. This follows by substituting
$u=jx$, using $\sum_{u\ne0}\zeta^{-u}=-1$. In the first case
$\tau\ne0$ by Fourier invertibility on the character with zero
at the origin. At every frequency $D<t\le p-1$, the transform of
$F(\zeta^x)$ vanishes. Expanding $G=\sum_j G_j X^j$ gives
$$
             \sum_{j=0}^D G_j(b(t-j)+a)=0,
$$
for a fixed constant a. Taking $t=1+D+i+l$ for $0\le i<m$,
$0\le l<m-D$, the reversed coefficient vector of G placed at
offset l belongs to the kernel of $H+a\mathbf 1\mathbf 1^t$.
These $m-D$ vectors are independent, proving the assertion.

For characteristic zero we recover $D\ge\operatorname{rank}H$.
If $D<m$ choose a pair over $\mathbb Q(\zeta,\omega)$, with
$\omega$ a primitive cube root. Apply the automorphism
$\zeta\mapsto\zeta^u$ fixing $\omega$ for a noncube u, and
multiply the first output by $\chi(u)$. On the $p-1$ sites with
nonzero exponent the two pairs are collinear. Their determinant
has degree $\le 2D<p-1$, so they are collinear everywhere.
At exponent zero the lines differ, so necessarily $G(1)=F(1)=0$,
and the constant a drops out. This uses the cyclotomic automorphism
and is not assumed in finite characteristic.

## 2. Large residue characteristics

Write R for the characteristic-zero rank of H, and $R-\Delta$
for its rank in a reduction at $\ell\ne3,p$. Choose a nonzero
$R\times R$ minor over the Eisenstein integers. At the chosen
prime of reduction its determinant lies in the $\Delta$-th power
of the prime ideal. Indeed over the local discrete valuation ring,
invertible row operations can make at least $\Delta$ rows vanish
modulo that prime. The absolute norm is therefore divisible by
$\ell^\Delta$. Hadamard on the two complex embeddings gives
$$
                     \ell^\Delta\le R^R.
$$
For $\ell\ge p^{49}$ this implies $\Delta\le R/49$.
Use character.md for $R>52p/125$ when $p\ge10^{28}$.
Then $D>(48/49)(52/125)p-1>11p/27$.

## 3. Small primes and the actual failure

Set $r=\lfloor 11p/27\rfloor+1$. For $37\le p\le307$ the script
fieldrank.py computes a succession of nonzero minor norms of H
by fraction-free elimination (the bordered-minor identity).
It takes the gcd of the norms for sizes at least $r+1$ and removes
powers of $3$ and p. The result is 1 for every applicable prime.
Thus at every other residue characteristic at least one such minor
survives, for **each** prime of reduction. The logarithm matrix in
characteristic 3 has rank at least $r+1$ by direct elimination.
Section 1 now gives $D\ge r$.

For the four smaller primes use the direct $p\times 2r$ matrix of
site constraints $F=0,G=0,F-G=0$ in the three colors, with columns
for monomials of degrees 0 through $r-1$ in each polynomial.
Use colors 0, 1, 2 from $x^{2(p-1)/3}=w^i$ in the exponent field,
where w is the first nonidentity power encountered at $x=1,2,\ldots$.
The gcd of the absolute cyclotomic norms of the two minors with
row windows $[0,2r-1]$ and $[1,2r]$ is respectively

| p | gcd |
|---|---|
|7|$7^6$|
|13|$13^{36}$|
|19|$19^{64}$|
|31|$31^{180}2^{20}$|

For reproducibility, the script reconstructs each determinant in the
basis $1,\zeta,\ldots,\zeta^{p-2}$ via auxiliary primes splitting
the cyclotomic polynomial. For the determinant evaluated at
$\zeta^j$ write $v_j$. Its coefficient at i is
$p^{-1}\sum_{j=1}^{p-1} v_j(\zeta^{-ij}-\zeta^j)$ by Fourier
inversion with coefficient $p-1$ fixed to zero. The formula works
over every auxiliary prime used. Hadamard gives $|v_j|\le(2r)^r$
over the complex numbers, so each integer coefficient has magnitude
at most $2(2r)^r$. The modulus product exceeds $4(2r)^r$.
The norm is computed as the determinant of the recovered
multiplication map over the integers.

In characteristic 2 set $p=31$, $\alpha^5=\alpha^2+1$.
The script verifies that the powers of $\alpha$ fill the 31 nonzero
residues. For $\zeta=\alpha^t$ the exceptional t are
$$
                   5,9,10,11,13,18,20,21,22,26 .
$$
For each one the matrix at $r=13$ has a one-dimensional nullspace
spanned by
$$
 F=1+X^2+X^4+X^5+X^7+X^8+X^{10}+X^{12},
 \qquad G=1+X+X^6+X^{11}+X^{12}.
$$
The pair never vanishes simultaneously on the subgroup. At $r=12$
the nullspace is zero. For every other t the matrix at $r=13$
already has zero nullspace. This covers every primitive 31st root
in every extension in characteristic 2. In particular a uniform
small-prime transfer of the strict bound would be false.
