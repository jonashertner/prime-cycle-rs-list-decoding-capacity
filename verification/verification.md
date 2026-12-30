# What is verified

## Boundary of formal verification

The analytic and algebraic theorems in this package are mathematical
proofs. The analytic argument relies on Theorem 6.6 of
[Frantzikinakis, arXiv:math/0403453v1](https://arxiv.org/pdf/math/0403453v1),
on standard Fourier and measure theory, and in the two-coordinate
proof on Jensen's formula. The effective character estimate uses
the classical Weil bound. The finite computations in Python are exact
arithmetic. They do not check those external theorems, nor do they
constitute an exhaustive search over infinite sequences.

The Lean 4.24.0 file imports only Std and produces 36 named kernel
results. The checked log in axioms.txt has one line per result.
Each reports no axiom dependencies. The build checks every line,
the count, and byte equality. It uses kernel reduction, with no
native decision procedure and no admitted lemmas. The following
is the exact interface between Lean and the mathematics.

* The result seven checks the two signed halves of the determinant
  modulo 7 of the size-three matrix at exponent four.
* Each of the other 28 rankData results checks two packed vector
  equations for a leading square of size k, including
  $27k>11p$. These are the leading squares over the exponent
  field $\mathbb F_p$ used by character.md. The size is
  $(p-1)/2$ except at 31 where it is 13.
* For clarity put $B=2^{32}$, $a_i=(i+1)^{2(p-1)/3}\bmod p$.
  The character word is $\sum_{i=0}^{2k-2} a_i B^{2k-2-i}$.
  Multiply by the supplied $\sum_j x_j B^j$. Digit $2k-2-i$
  is $\sum_{j=0}^{k-1}a_{i+j}x_j$ for $0\le i<k$.
  There is no carry by the checked digit bounds and $k(p-1)^2<B$.
  Dividing by $B^{k-1}$ and testing k successive digits in reverse
  row order checks $Hx=e_0$, and similarly $Hy=e_{k-1}$ with
  $y_{k-1}\ne0$.
* Here is why two solves suffice. If $Hv=0$, symmetry gives
  $v_0=x^tHv=0$. Left shift v by one coordinate and pad with zero,
  obtaining w. By the Hankel identities $Hw$ is supported on the
  last row. Then $y^t Hw=w_{k-1}=0$ and $y_{k-1}\ne0$, so
  $Hw=0$. Iteration gives every entry of v zero. The theorems
  vanishingStream and hankelKernel formalize this implication given
  the displayed coordinate, dot product, zero-padding and shift
  identities. The packed-integer interpretation, instantiation of
  these identities and lifting of ranks are paper steps.
* overlapBound proves the symbolic natural-number implication
  $3A\le p+n+2s,\ n\le2D+b,\ D+s\le k\Rightarrow3A\le p+2k+b$.
  The hypotheses come from the code and the finite certificates.
* binary31 checks all 31 evaluations at the displayed primitive
  root of the fieldrank.md example using polynomial-basis arithmetic.
  Addition is five bitwise additions modulo two. Multiplication by
  the generator uses $X^5=X^2+1$. The period 31 and nonidentity
  of the generator imply order 31. The Python enumeration checks
  every root choice and minimality.
* split53 checks the actual coincidence counts of three polynomial
  messages, including the two triple agreements, over the field
  of size 107. It also checks the numerical inequalities in overlap.md.
* spectralNumerics and transferMargins check the final integer
  comparisons in character.md and transfer.md after clearing denominators.
  They do not prove the moment argument or Smith normal form.

There is no Lean formalization here of the full analytic theorem,
the local logarithm argument, or the 211572-profile computation.
In particular the meaning of zero axioms is restricted to the
listed Lean declarations. The generated source can be rebuilt with
`python3 -B makelean.py > Certificates.lean`.

## Falsification and independent checks

The finite cycle probes in samples.txt use one row per prime p,
then the least prime of form $6jp+1$, followed by the tested kernel
dimensions. Color nonzero exponents by discrete logarithm modulo
three using the least primitive generator, and assign zero color
zero. At primes congruent to two modulo three this is just a
deterministic test coloring. Order exponents by the pair consisting
of square residue and color, resolving ties by integer order. Delete
the first $0,\lfloor7p/72\rfloor,\lfloor p/5\rfloor,
\lfloor p/3\rfloor,\lfloor p/2\rfloor$ entries respectively. At
n retained entries test degree $\lfloor(n-2)/2\rfloor$.
The 26 nonzero kernels out of 300 tests caution against assuming
maximal row rank for every finite reduction. No statistical inference
is made from the probe set.

The high.txt file tests four and five messages, one equality per
site, cycling lexicographic pairs in square-residue order over the
least split prime. Each row gives p, the residue prime, then minimum
and maximum module basis degrees for each message count. All 120
systems attain the two adjacent degrees. This is an independent
test family for the higher-rank argument. It is not a worst-case
claim. The verifier also checks the one-site bin count and the
finite coefficient identity used in translated-grid division.

For both probes the script starts with the identity polynomial
basis. At a new site, among columns with a nonzero tested value
choose one of least degree. Subtract its constant multiples to make
all other columns pass and multiply this pivot by the site factor.
These operations generate exactly the new module, since the
remaining pivot coefficient must vanish at that site. Leading
column vectors stay independent by triangular operations within
each equal degree. Therefore the degrees $d_j$ give dimension
$\sum_j\max(0,D+1-d_j)$ at cap D. For the first probes these
dimensions were also computed by direct evaluation-matrix elimination.
The archived replay uses the fast basis update.

The universal finite-prime assertions use generic.py and overlap.py.
The latter directly tests rectangles at the specified agreement
threshold. The former covers all n with normal-index certificates.
fieldrank.py uses exact norm reconstruction and finite-field
elimination. See the corresponding proof notes for the calculations.
All prime lists are generated by integer trial division.
