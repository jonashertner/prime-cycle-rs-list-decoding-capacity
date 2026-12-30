# Explicit thresholds for the character model

Use the character matrix of [v1](prime_rs/character.md) at primes
$p\equiv1\pmod 3$. Let $R$ be its characteristic-zero rank.
Each row below holds for **all** $p\ge T^2$.

| $T$ | Smoothing $n$ | Filter length $m$ | $100B$ | Strict lower bound for $R/p$ |
|---:|---:|---:|---:|---:|
| $3\cdot10^7$ | 2048 | 6 | 539 | $392/1000$ |
| $10^{10}$ | 4096 | 7 | 583 | $408/1000$ |
| $2\cdot10^{12}$ | 3072 | 9 | 564 | $417/1000$ |
| $10^{14}$ | 16384 | 9 | 672 | $4244/10000$ |

Thus the explicit $11/27$ threshold for the character partition
drops from $10^{28}$ to $10^{20}$. For the distinction between
character and arbitrary partitions see [diagonal.md](diagonal.md).
Here is the full change to the estimates of the original proof.

For the Jackson kernel in that proof let
$$
 U_n(j)=\binom{2n+1-j}{3}-4\binom{n+1-j}{3}
$$
with a binomial zero when the top index is below 3. For
$0\le j<2n$, its normalized Fourier coefficient equals
$U_n(j)/U_n(0)$. Indeed the squared Fejer kernel has coefficients
proportional to those of $(1+X+\cdots+X^{n-1})^4$ at exponent
$2n-2-j$. Expand $(1-X^n)^4/(1-X)^4$ there. Hence, using
$\pi>3141/1000$ from the Machin bounds of search.py,
the absolute sum of odd step weights is less than
$$
 10^{-6}\sum_{1\le j<2n,\ j\text{ odd}}
 \left\lceil\frac{4000\cdot10^6 U_n(j)}
 {3141 j U_n(0)}\right\rceil < B .
$$
The sums before scaling are 5380216, 5822709, 5638974 and
6712418 in table order. These are rounded up term by term.
Both Python and Lean independently sum the terms.

Use the nonnegative filter $|1+z+\cdots+z^{m-1}|^2/m^2$ in the
original defect estimate. Its value at one is one. There is no
wraparound since $T^2>4n(m-1)$. In the Weil error estimate keep
the final two step weights bounded by Cauchy-Schwarz as before
and replace each of the remaining $2k-2$ absolute sums by $B$.
The original moment evaluation applies through $m-1\le8$.
With $b_3=2/15$, $b_6=1286/5775$ and all other positive $b_k$
through 8 zero, the exact bound becomes
$$
 1-2R/p\le\frac4{T^2}+\frac1m+
 \frac{2}{m^2}\sum_{k=1}^{m-1}(m-k)
 \left[b_k+2k\left(\frac6n+\frac4{T^2}+\frac{B^{2k-2}}{T}\right)\right].
$$
The kernel checks the rational arithmetic after multiplication
by $5775\,m^2 n T^2 100^{14}$. The original moment proof and the
analytic comparison remain written mathematics.
