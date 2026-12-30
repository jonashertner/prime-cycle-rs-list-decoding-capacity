# Power saving for rounded quadratic phases

**Unconditional for the following markings in characteristic zero.**
Let $M$ be a power of two at least $2^{16}$. Take $d$ circles,
$1\le d\le M$, and partition each into intervals, with a total
of at most $M$ cuts across all circles. Use any map of the resulting
rectangular cells to the four letters (three active lines and a blank).
Fix a consistent half-open convention. At exponent $x\in\mathbb F_p$
use the cell of
$$
          \theta(x)=(a x^2+b_0 x)/p+\gamma\pmod1
$$
on the $d$-torus, with $a,b_0\in\mathbb F_p^d$ and any constant
torus shift $\gamma$. Assume
$$
 p\ge M^{124d^2},\qquad
 h\cdot a\not\equiv0\pmod p
 \quad (h\in\mathbb Z^d,\quad 0<\|h\|_\infty<M^{10d}).
$$
Let $\alpha$ be the actual fraction of active sites and $v$ the
largest single active color count divided by $p$. If a nonzero
pair of degree at most $D$ realizes the lines at $\zeta_p^x$,
allowing arbitrary common zeros, then
$$
             D/p>\min(\alpha/2,\alpha-v)-20/M.             \tag{Q}
$$
In one dimension the second hypothesis just says $a\ne0$. Taking
the largest allowed $M$ gives a loss less than $40p^{1-1/124}$
for fixed interval count in one dimension as soon as $M$ reaches
that count and $2^{16}$. When the three polynomial differences
are nonzero, root counting gives $v\le D/p$, hence
$\alpha p-2D<40p/M$. This is a deterministic class, without a
random perturbation or an iid window assumption.

## 1. Small-prime test

Before fixing the theorem, harmonic4.py tested all primes from
7 through 307 inclusive. Three patterns were used. The integer
notation $[y]$ denotes the representative modulo $p$ in $[0,p)$.
The active letters are $0,1,2$, and $3$ means blank.

* $\lfloor3[x^2]/p\rfloor$.
* $(\lfloor4[x^2]/p\rfloor+\lfloor4[7x^2+x]/p\rfloor)\bmod 4$.
* $\lfloor5[3x^2+2x+1]/p\rfloor\bmod 4$.

These are finite controls, including the resonant second pattern
outside the hypothesis. For each marking split off the two largest
color products from the two polynomial entries and impose equality
on the last color. If the residual coefficient matrix has full
column rank at a split prime, this also holds in characteristic
zero. The first three split primes suffice to certify the elementary
upper bound $\min(\lfloor n/2\rfloor,n-pv)$ as a lower bound
in 179 out of 180 cases. The remaining case is the third pattern
at $p=29$, giving lower bound 10 versus upper bound 11. The upper
bound follows by dimension or by multiplying a constant direction
by the product for all exceptional letters. The test certifies no
general claim of exact equality.

## 2. Flattening the leading term

Set $\eta=1/M$, $b=M^{16d}+1$, $H=M^{24d}$, $R=20MH$, $J=b$.
These satisfy Lemma 1 of harmonic4.md whenever
$\rho=D/p$ violates (Q). We may dilate the exponents by any
nonzero $u$. Indeed change the three lines to rational lines
and descend linear feasibility to the cyclotomic field by rank,
then apply $\zeta_p\mapsto\zeta_p^{u^{-1}}$ to the equations
at the dilated sites. Finally change the lines to the three
symmetric slopes used in Lemma 1.

We choose $u$ making every coordinate of $a u^2/p$ within
$M^{-60d}$ of zero on the circle. Write $w=M^{-60d}$ and take
the product of the $d$ tents $(1-\|t\|/w)_+$, where $\|t\|$ is
distance to an integer. Their product has nonnegative Fourier
coefficients summing to one, by the autocorrelation formula for
intervals, and constant coefficient $w^d$. At $a u^2/p$ averaged
over $u$ modulo $p$, any resonant coefficient contributes its
full weight. All others cost at most $p^{-1/2}$ in total by the
quadratic Gauss bound. The latter follows by squaring the sum and
using that the nonzero differences give nonconstant linear phases.
Since $w^d-p^{-1/2}>1/p$ some nonzero $u$ works.

Thus around a uniform center $x$, measured in dilated order,
$$
   \theta(u(x+j))=y_x+j\beta_x+\mathrm{error}_j,
   \qquad \beta_x=(2a u^2 x+b_0 u)/p,
$$
with coordinate errors at most $(2R)^2w\le M^{-8d}$ for
$|j|\le 2R$. The same estimate holds simultaneously at every center.

## 3. Exact discrepancy margins for the slopes

Use the two collections of integer weights
$$
  (b-2)^{-1}\mathbf1_{|j|\le(b-3)/2},\qquad
  W(j)=\mathbf1_{1\le |j|\le R} K_H(|j|+1).
$$
Each mass is at most one and at least $1-M^{-6d}$. For the second
claim use the loss
$2\int_0^2 K_H+4e^{-R/H}$ and the estimates in harmonic4.md.
We show that except on a set of centers of probability at most
$2 M^{-8d}$ the two weight systems give discrepancy at most
$M^{-4d}$ for $y+j\beta_x$ in every rectangular box, uniformly
in the shift $y$. Discrepancy here is measured against the actual
mass times Haar probability.

Let $F=M^{10d}$. For any nonzero frequency $h$ with
$\|h\|_\infty<F$ the value $h\cdot\beta_x$ is uniform on the
$p$-grid by hypothesis. The magnitude of either weighted exponential
sum at frequency $h$ is at most
$\min(1,2/((b-2)\|h\cdot\beta_x\|))$, with bound one at zero.
This follows by geometric summation and summation by parts on
each decreasing tail, since $K_H(2)\le1/(b-2)$. Its expected
value is at most $8(1+\log b)/(b-2)$ by splitting the decreasing
integral at $2/(b-2)$, with the zero atom contributing $1/p$.
Summing against $\prod_j 1/\max(1,|h_j|)$ costs at most
$(3+2\log F)^d\le M^{2d}$. The expected weighted sum for each
system is therefore at most $M^{-13d}$, since
$8(1+\log b)M^{15d}\le b-2$. By Markov the sum exceeds
$M^{-5d}$ with probability at most $M^{-8d}$.

Here are details passing to boxes. Convolve their enlargements
and erosions by coordinate radius $M^{-5d}$ with the product
of Fejer kernels of order $F$, normalized to have integral one
and Fourier support $|h_j|<F$. The product mass outside that radius
is at most $d M^{-5d}$ by integrating the one-dimensional bound
$1/(4F\|t\|^2)$. The convolutions, plus or minus this tail bound,
sandwich the indicators, including endpoints. The volume change
is at most $2d M^{-5d}$ and the nonconstant coefficient sum
against the empirical distribution is bounded by the preceding
weighted sum, since interval Fourier coefficients satisfy the
stated product majorant. The total error is at most
$(3d+1)M^{-5d}\le M^{-4d}$.
The actual phase multiset over all $x$ satisfies the same discrepancy
bound against Haar by replacing the exponential sum estimate with
$p^{-1/2}$ from the complete quadratic sum. The linear coefficient
in this sum does not affect the differencing proof.

Shifting coordinates by up to $2M^{-8d}$ in an empirical sample
changes the box estimates by bracketing in slightly larger and
smaller boxes. In particular we may use $2M^{-4d}$ in place of
$M^{-4d}$ with these perturbations. There are at most $M^d$
rectangular labeling cells. Thus the empirical frequency of any
letter or collection of letters in the middle, and the corresponding
weighted exterior mass for either actual or perturbed samples,
differ from the global frequency by at most
$3M^{-3d}+M^{-6d}<\eta/8$.

## 4. A single block with all interior centers good

Use a uniform real center $t$ modulo $p$, its nearest integer $x$,
and random projection as in harmonic4.md. Work with all projected
roots $\nu$ including those outside the strip. Put
$$
 a_*(t)=\nu([t-b/2,t+b/2])/b,\quad w_*=K_H*a_*,\quad
 c=\rho+\eta/4,\qquad \psi=(c-w_*)_+ .
$$
The v3 strip inequality gives
$\int a_*\psi\le\int w_*\psi\le c\int\psi$.
For completeness the inverse convolution multiplier is
$z\coth z=1+2\sum_{j\ge1}z^2/(z^2+\pi^2j^2)$, $z=H\xi$.
Each summand acts as identity minus convolution by a symmetric
exponential probability kernel. Its pairing on $w_*$ against
$\psi$ is nonpositive by symmetrization and monotonicity. Passing
to the limit in $L^2$ is valid since the partial sums applied to
$w_*$ are Fourier dominated by $a_*$. This proves the inequality.

The mean of $\psi$ is at least $\eta/4$ and its maximum at most
$1/2$. At least the fraction $1-c/(\rho+\eta/2)\ge\eta/2$
of its mass lies where $a_*<\rho+\eta/2$. Thus with probability
at least $\eta^2/4$ we have $a_*<\rho+\eta/2$ and $w_*<c$.

For all middle centers $i$ with $|i-x|\le(b-3)/2$, the capped
convolution from (1) of harmonic4.md is at most $w_*(t)$ plus
the convolution with the nonnegative difference
$$
 K_H(\max(\kappa, |y|-b/2-1/8))
 -
 K_H(\max(\kappa, |y|+b/2)).
$$
Its integral is at most $3b K_H(\kappa)$ by integration of
the two tails. The mean of this additional cost together with
$\sum_i(2Y_i+E_i)$ is at most
$3bK_H(\kappa)+b/H < \eta^3/256$, since
$\log(128H^2 b)\le M^d$.
By Markov it exceeds $\eta/2$ with probability at most
$\eta^2/128$. Together with the slope exceptions this still
leaves a block with all middle centers good and each $E_i\le\eta$.
The number lost to scalar roots among them is at most
$(\rho+\eta/2)b$, since their quarter intervals are disjoint
inside the $b$-block.

## 5. Connecting the centers

Partition the torus into cubes of side $M^{-3}$. Every cube contains
a middle phase by the middle discrepancy estimate, since
$2M^{-4d}< M^{-3d}$. Connect two middle centers whenever their
cubes are identical or adjacent (periodic boundaries included).
The graph is connected. For adjacent centers $i,i'$ the corresponding
phases at each offset $|j|\le R$ differ by at most $3M^{-3}$ per
coordinate. Indeed their initial phases differ by at most $2M^{-3}$,
and the difference of their slopes times $j$ is bounded by
$2bRw\le M^{-8d}$.

For either center its exterior phases are within $2M^{-8d}$
of $\theta(ui)+j\beta_x$. A disagreement requires meeting a
boundary slab of width $6M^{-3}$ in at least one coordinate.
There are at most $M$ cuts. Thus the total exterior weight lost
to disagreement is at most $M(6M^{-3}+2M^{-4d})<\eta/4$.
The common active weight is at least $\alpha-\eta$. Lemma 1,
applied along paths of length at most $b$, implies that all
retained active letters in the middle agree. The middle frequencies
therefore give
$$
        (\alpha-v-\eta/4)(b-2)\le(\rho+\eta/2)b,
$$
contradicting $\rho\le\alpha-v-20\eta$. This proves (Q).
The proof works through intermediate centers where both entries
vanish. Direct comparison at the integer centers would lose this
connectivity.

The Lean file harmonic4.lean checks numerical margins, selected
phase parameters, and the middle-block contradiction for integer
bounds. For the latter one can take the ceiling of
$4M(\rho+\eta/2)$ as the budget and the floor of
$4M(\alpha-v-\eta/4)$ as the mismatch. They differ by at least
75 under the contrary assumption. The strip and Fourier arguments
are written proofs.

## 6. Removing all resonance conditions

Here is a version allowing arbitrary dependencies between phases.
With the same notation, **(Q) holds for arbitrary $a,b_0$ whenever
$p\ge M^{160d^2}$**. Thus every fixed number of arbitrary quadratic
tests, including linear tests, with a bounded total number of cuts,
has loss $O_d(p^{1-1/(160d^2)})$ in degree once the cutoff is met.
The exponent in the opening theorem is preferable for one genuine quadratic.

We give all changes. Drop constant coordinates, fixing their cells
once and for all. If none remain then the result follows from
$\alpha=v$. Otherwise use the reduced dimension $d$ with the
parameters above. For $F=M^{10d}$ form the integer vectors
$$
 \mathcal H=\{h:\|h\|_\infty<F,\ h\cdot a=h\cdot b_0=0
                                          \pmod p\}.
$$
Let $\Lambda$ be the intersection of their rational span with
$\mathbb Z^d$. Every element of $\Lambda$ still annihilates
$a,b_0$ modulo $p$. Indeed a maximal independent set from
$\mathcal H$ of rank $r>0$ has a nonzero $r$-column minor of
absolute value at most $r!F^r\le M^{11d^2}<p$. Multiplying a
vector in $\Lambda$ by that minor places it in the integer span
by Cramer's rule. Rank zero needs no argument.

The common kernel $S$ on the torus of the characters in $\Lambda$
is connected. The quotient lattice $\mathbb Z^d/\Lambda$ is
torsion free, so a lattice basis change makes $S$ a coordinate
subtorus. Every coordinate projection from $S$ is the whole
circle, since no coordinate vector belongs to $\Lambda$. In
particular coordinate marginals of Haar measure are uniform.
All actual phases lie in $\gamma+S$, as do their linear
approximants based at any $y\in\gamma+S$. Below frequency $F$
the trivial characters on $S$ are precisely $\mathcal H$.
Thus in Section 3 replace uniform measure by Haar probability
on $\gamma+S$. Resonant Fourier contributions agree exactly.
The box sandwich remains valid since the change in Haar mass
is bounded by the sum of the marginal boundary masses.
For global frequencies outside $\mathcal H$ at these orders the
complete Gauss estimate still holds, with zero contribution in
the purely linear case.

To find the step and control the slope discrepancy simultaneously,
sample nonzero $u$ with probability proportional to the product of
the tents in Section 2. With weights taken as averages over all
$p$ elements including a zero weight at $u=0$, the normalizing
mass is at least $w^d-p^{-1/2}-1/p\ge w^d/2$.
For any $c\ne0$ in $\mathbb F_p$ the absolute expectation of
$\exp(2\pi i c u/p)$ is at most
$$
             (p^{-1/2}+1/p)\cdot 2w^{-d}\le 4M^{-20d^2}.
$$
Expand the tents and use Gauss again, including exact vanishing
for terms with zero quadratic coefficient before removing $u=0$.

For $\|h\|_\infty<F$ outside $\mathcal H$, the squared modulus
of either weighted exponential sum of Section 3 now has expectation
at most
$$
               1/(b-2)+4M^{-20d^2}
$$
over $u,x$. The diagonal part is bounded by the largest individual
weight. For distinct offsets the difference is nonzero modulo $p$
because $2R<p$. For $h\cdot a\ne0$ its exponential has expectation
zero over $x$. Otherwise the preceding bound applies to the nonzero
linear frequency in $u$ since $h\cdot b_0\ne0$. By Cauchy the
expected absolute sum for a single frequency is at most
$3 M^{-8d}$. The sum of the box coefficient majorants is at most
$(3+2\log F)^d\le M^{3d/2}$. Indeed at $M=2^s$, $s\ge16$,
$3+14sM\le 2^{s/2} M$, using $\log 2<7/10$ and then induction
on $s$. Markov now bounds the failure probability for the two
tests together at threshold $M^{-4d}/2$ by $12M^{-5d/2}$,
which is less than $\eta^2/16$. Hence there is a single
admissible $u$ at which the fraction of bad centers is below
$\eta^2/16$. The Fejer sandwich still gives $M^{-4d}$
discrepancy since $(3d+1)M^{-5d}\le M^{-4d}/2$.
This replacement probability still leaves a good block in Section 4.

Finally, put $r_*=M^{-3}$. Every box of sup radius $r_*$
centered on $\gamma+S$ has relative Haar mass at least
$r_*^d$. To see this partition the ambient torus into cubes
of side $r_*$. One has mass at least $r_*^d$ and is covered
on the support by the box of radius $r_*$ about any one of its
support points, taking the cubes half-open. Translate by $S$.
Discrepancy shows the actual middle phases form an $r_*$-net
in this coset. The graph connecting phases of sup distance
at most $3r_*$ is connected by path connectedness of the coset,
subdividing any path into steps of length at most $r_*$ and
rounding each vertex to a net point. The slab width in Section 5
can be increased to $8M^{-3}$ without affecting the bound
$M(8M^{-3}+2M^{-4d})<\eta/4$. This completes the proof.
