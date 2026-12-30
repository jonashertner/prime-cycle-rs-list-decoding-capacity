# Plain Reed-Solomon interpolation on prime cycles

**Main result in characteristic zero.** For all three-color markings
of any n sites of a prime cycle, a polynomial pair of degree at most D
with $F,G,F-G$ all nonzero must satisfy $2D\ge n-o(p)$. The error
is uniform over markings and over $0\le n\le p$. The argument uses
all affine Galois reindexings and the actual bandwidth of a solution.
The two-coordinate proof needs no classification of color patterns.

| Question | Conclusion | Scope |
|---|---|---|
| Full partitions | $D\ge(1/2-o(1))p$, so in particular $D>4p/9$ eventually | All partitions, characteristic zero |
| Partial density and arbitrary triple overlap | $3A\le p+2k+o(p)$ | All words, three distinct messages of degree at most k |
| Larger lists | $LA\le p+(L-1)k+o(p)$, also a duplicate-count bound | Each fixed L, characteristic zero |
| Half-size cubic Hankel matrix | $\operatorname{rank}H=(p-1)/2-o(p)$ | Characteristic zero, prime $p=1\bmod3$ |
| Effective cubic bound | $\operatorname{rank}H>52p/125$ for $p\ge10^{28}$ | Explicit spectral proof in characteristic zero |
| Small primes | Full $D/p\ge13/31>11/27$, arbitrary marks $n-2D\le7$ | All 60 primes from 7 to 307, characteristic zero |
| General finite fields | Transfer with a quantified loss, including a sufficient condition for agreement $>7/10$ at half rate | Conditional on the residue characteristic and its order modulo p |
| Cubic coloring, finite fields | $D>11p/27$ for $p\ge10^{28}$ and $\ell\ge p^{20}$ | Also an exact all-characteristic census for the 29 small cubic primes |
| Unrestricted transfer | Degree 12 at $p=31$ over $\mathbb F_{32}$ and three 36-hit messages at $p=53$ over $\mathbb F_{107}$ | Concrete counterexamples to two finite transfers |

Here p is the **subgroup order**, $\ell$ the field characteristic in
a finite realization and $p\mid(q-1)$ for a field of size q. Sites
are $\zeta_p^i$. The finite-field tests modulo p used for the Hankel
and local certificates are auxiliary tests. There is no multiplicative
subgroup of order p in characteristic p.

The three lines specify $F=0$, $G=0$, $F-G=0$ at their marked sites.
Simultaneous zeros are allowed. A third message is distinct only if
all three polynomial differences are nonzero. If a convention allows
one of those differences to be identically zero, use the unrestricted
minimum $\min(n/2,n-\max n_i)+o(p)$ instead. For example an extremely
unbalanced partition can then have very small degree. The proof never
tests a statistic $W_*$, so both of its proposed cases are included
under the stated marking convention. The Hankel size convention is
$m=(p-1)/2$ with zero-based indices.

## Why the partial-density result matters

At rate tending to $1/2$ and any fixed agreement fraction above $2/3$,
every received word has at most two fits for all sufficiently large
prime orders in characteristic zero. This includes an interval below
Johnson agreement. The proof uses $n-2D$ directly, so it has no
break at omitted density $7/72$. [cutoff.md](cutoff.md) gives a
terminating rational certificate search for any positive slack. I
have no numerical cutoff from that search for arbitrary partitions,
no exact-boundary claim, and no decoding algorithm. The finite test at $K=\lfloor p/2\rfloor$,
$k=K-1$, $A=\lfloor\sqrt{kp-1}\rfloor$ excludes three fits at
$p=37$ and every prime from 43 through 307.

In finite characteristic put $b_0=|\langle -1,\ell\rangle|$ modulo p.
For example $\ell^{b_0}\ge p^{5(p-1)}$ gives the asymptotic
$7/10$ agreement threshold just described. The two finite witnesses
do not settle the asymptotics for arbitrary small characteristic.

## Reading order

1. [band.md](band.md) gives the short three-message proof. A dimension
   surplus in the finite problem produces a square-summable section on
   the integers. Analytic uniqueness forces a predicted direction to be
   stable under sparse changes. Theorem 6.6 of
   [Frantzikinakis](https://arxiv.org/abs/math/0403453) supplies the
   decomposition under which this forces a constant prediction.
2. [higher.md](higher.md) replaces the scalar direction by a meromorphic
   plane, proves the fixed-list-size result, and gives the asymptotic
   nullity profile for every fixed finite alphabet of rational linear
   constraints.
3. [overlap.md](overlap.md), [generic.md](generic.md) and
   [rigidity.md](rigidity.md) give the independent arithmetic method.
   The local logarithm gives simultaneous Padé constraints for arbitrary
   marks. [generic.csv](generic.csv) checks all allowable profiles.
   [overlap.csv](overlap.csv) gives the threshold-specific test and
   split-prime controls.
4. [character.md](character.md) gives the effective Hankel estimate.
   [fieldrank.md](fieldrank.md) treats the cubic coloring, while
   [transfer.md](transfer.md) gives the general norm argument, the
   asymptotic Hankel result, and the sharper two-embedding estimate
   superseding the sufficient exponent 49 by 20.
5. [verification.md](verification.md) documents exactly what Lean and
   Python certify. [totals.csv](totals.csv) joins the small-prime
   results. The rank columns for primes with no cubic character are
   empty. Zero in the exclusion column means that test made no claim.

## Reproduction

Use Python 3.12, the standard library, a POSIX shell and Lean 4.24.0
with Std. Put lean on PATH or set LEAN to its executable. Run

```sh
sh run.sh --quick
```

The same checks run without the flag. The script compares the Python
and Lean outputs byte for byte and regenerates the Lean certificate
source and CSV values in memory. Successful replay ends in
`EXACT_DIFF_ZERO`.

**Verification boundary.** All 36 named Lean kernel declarations
report zero axiom dependencies. They cover explicit modular witnesses,
abstract algebraic implications and numerical comparisons. The
asymptotic proofs, the Padé reduction and the Python enumeration are
not formalized end to end in Lean. No assertion of literature priority
or external peer review is made.
