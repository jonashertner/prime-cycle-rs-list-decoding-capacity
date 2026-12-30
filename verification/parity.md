# A. All markings and all punctures through 5,000

Let p range over the 666 primes from 7 through 5,000, with D an
inclusive degree cap. For any n marks on the p-th roots in characteristic
zero, on three prescribed projective lines, suppose the pair is nonzero
and each color appears at most D times. Common zeros are allowed.

**Finite theorem.** The excess g=n-2D is at most 6, with one exception
p=89 where we prove at most 7. For the 606 primes above 307, full
markings have D >= (p-5)/2 since g is then odd. No assumption on
the degree lost in reduction or the first nonzero correction is used.
The following counts give the precise conservative upper bounds.

| Upper bound on g | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|
| Number of primes | 6 | 8 | 607 | 29 | 15 | 1 |

For three distinct messages of degree <= k agreeing with the same
word at A or more sites each, remove all s triple hits with a common
factor in the differences, leaving the n pair-only positions.
Each pair color has size <= D=k-s. Thus

    3A <= p + 2s + n <= p + 2k + b_p,

where b_p is the second column of bounds.csv. At p=43 one has b_p=3.
For 103 <= p <= 5000, 2k<p and 160A>=111p, the list has at most two
members since 3A>=333p/160>2p+7. The algorithm of decoder.md
recovers all of them. At k=(p-1)/2 the rounded threshold is strictly
past Johnson. These implications are numerical and independent of
the qualitative limiting theorem.

## Input lemma and parity transformation

Use the proved local reduction in prime_rs/overlap.md in the pinned
archive. In the only case of interest g>0, it gives integers H>=0,
r>=1 with

    2(H+r)+g <= p,     6H+3g <= p,

and nonzero A,B of degrees at most H,H+r over the exponent field F_p,
with

    (y/log(1+y))^r A(y) = B(y) modulo y^(2H+r+g).

All series use degrees below characteristic. Make the invertible
substitution y=2z/(1-z), put t=z^2 and use

    U(t) = 1 / sum_{j=0}^{(p-3)/2} t^j/(2j+1).

Since log((1+z)/(1-z)) = 2z/U(z^2) to the required precision,
multiplication by (1-z)^(H+r) gives an equivalent test for U(t)^r
with the same degree caps in z. Indeed the two coefficient vectors
are transformed separately by invertible triangular maps
P -> (1-z)^d P(2z/(1-z)), with d their respective caps.
**Normalization matters.** If the transformed A has order v>0,
the transformed B has the same order. Divide both by z^v and
replace H by H-v and g by g+v. This preserves the required precision
after division and strengthens the gap being tested. Both size
inequalities remain true. Thus for a uniform upper bound it suffices
to check A with nonzero constant. In particular its even part alone
is a valid witness. The program also scans the optional odd blocks
with nonzero first coefficient, giving a conservative upper bound.
No assertion about *unnormalized* individual Hankel blocks is needed.

For parity i=0 (or a scanned i=1 with i<=H), the part z^i times a
polynomial in t gives vanishing conditions for degrees b+1 through c,
where

    a=floor((H-i)/2),  b=floor((H+r-i)/2),
    c=floor((2H+r+g-1-i)/2).

Write u_j for the t^j coefficient of U^r. Thus the matrix
(u_(l-j)) for l=b+1..c and j=0..a has a kernel vector starting
with 1. All indices are <= (p-3)/2. To obtain the next r without
convolution, differentiate z/atanh(z) formally using
(atanh z)'=1/(1-z^2). The update is

    U^(r+1) = (1-t) [U^r - (2/r) t (U^r)'].

This identity is in t through degree (p-3)/2. The first discarded
odd term in atanh is of order p and cannot affect those coefficients.

## Exact prefix test

Only two offsets b-a are possible for each r, namely floor(r/2)
and ceil(r/2). Use the sequence s_j=u_(b-a+1+j).
The matrix tests whether the length n'=c-b+a prefix has a recurrence
of span at most a. A recurrence with span h means coefficients
C_0=1,C_1,...,C_h annihilating windows ending at h through n'-1,
even if C_h=0. The equivalence follows by writing the dot products
and padding any lower span by zero. For instance s=(0,1), a=1
has a singular one-row system with kernel (0,1), but no monic
recurrence at span one. This is why the order normalization above
is essential.

The Berlekamp-Massey update in parity.c stores the minimum prefix
span L and a polynomial C. At a discrepancy d at index i, any
replacement span l must satisfy l>=i+1-L. Indeed if L+l<=i,
convolving the two filters and the sequence at i gives d when C is
applied first and zero when the replacement is applied first.
The previous minimum is also a lower bound. To attain their maximum,
subtract a shifted multiple of the saved pre-jump filter B, whose
discrepancy was d' at j<i. Its old span t satisfies t+L=j+1,
so shifting by i-j gives span t+i-j=i+1-L. All earlier required
discrepancies remain zero, and the multiple d/d' cancels at i.
Before any jump, the first nonzero discrepancy raises the span to
i+1 with no equation yet required. Store the old filter and discrepancy
whenever L grows. This proves the recurrence including zero prefixes.

For each admissible r,H,i, the loop increases n' from its value at
g=1 until failure or the size ceiling. If n' fails, g is at most
2(n'+b-a)-(2H+r-i). The program aborts if it cannot rule out g>=36.
It checks 700,600,198 parity profiles. The columns in bounds.csv are
p, upper bound, largest odd bound, first maximizing r,H,i, and scan
count. The odd column rounds the bound on the **original** gap,
even when the normalization changed parity.

## Arithmetic and validation

C99 unsigned filter entries are kept below 2p. For a value x below
2^32 the high half of x times floor(2^32/p) underestimates floor(x/p)
by at most one. Here x<=2p+2p^2, and the longest discrepancy sum is
bounded by 2p^3. Other products of modular residues fit in 32 bits
through the hard input limit 6000. The 64-bit products and sums fit
without wrap. Arithmetic.lean checks the worst-case numerical bounds.
The quick run recompiles the scanner and rechecks the first 60 primes
and selected large ones. The default run recomputes all 666 in four
ranges. The first 60 answers also match the independent uncentered
orthogonal-polynomial method in the pinned archive, and verify.py
uses separate direct elimination for small cases. Parity43.lean checks
all parameter possibilities for g>=8 at 43 directly using the power
table and small minors, independent of the C recurrence.
