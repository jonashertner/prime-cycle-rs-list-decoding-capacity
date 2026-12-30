# Prime cycles over minimal binary fields

**Unconditional finite results.** For the same two large prime lengths
we get both a strict failure of the characteristic-zero full-marking
bound 172D >= 65p-70 and four simultaneous fits above the half-rate
Johnson agreement. These are separate constructions. Here p is length,
q=2^m is the smallest binary field size containing the cycle,
D is an upper bound on the full-marking minimum and A is a lower
bound on each of four hit counts at inclusive degree k=(p-3)/2.

|m|p|D|A|
|---:|---:|---:|---:|
|184|291280009243618888211558641|109969372458196347496819534|209471497053866589408714012|
|296|20988936657440586486151264256610222593863921|7923902327246067002951796358126552967167109|15094238167193169934436592072894274559351572|

Both have 288p^2 < q < p^3, 1000A > 719p and A^2 > (k+1)p.
The four fits also satisfy 4A > p + 3k. This excludes a cap of three
at that agreement, consistent with the Johnson list-size bound.
At p=82280195167144119832390568177, m=232 we obtain
D <= 31304042300726356947692573301 < 381p/1000
even though 10^12 p^2 < q < p^3. The stronger marking comparison and
four-label test above do not follow for that row. All three lengths
are from the earlier short-orbit tables. The improvements come from
the local forms used on the projective directions.

These results leave open an asymptotic bound with a sublinear remainder
on unbounded prime lengths and the case of growing split prime fields.
They do not use extension inflation.

## Two lifts

Use the v6 trace setup with t a power of four, p>t,
q=t^u, u=ord_p(t). Take j nonzero mod p and B such that each exponent
(j t^i - B mod p), 0<=i<u, belongs to [0,W]. Define

    U_a(X) = sum_i a^(t^i) X^((j t^i-B) mod p).

For completeness the properties needed here are short. At site x this
equals x^(-B) Tr(a x^j), where Tr takes values in F_t. Set

    E = floor(sqrt(p))+1
    c = floor(p/t^2)-E,     n = floor((t-1)p/t^2)-E,

and assume c>=0 and n>0. There is a pair U=U_a and V=U_b with at
least c common zeros and at least n sites in each of the t+1 projective
directions over F_t. Indeed for independent uniform a,b the unscaled
trace pair is uniform and pairwise independent between distinct sites.
A nonzero combination of arguments x^j and y^j over F_t is nonzero
since their ratio has order p, and the trace functional is nonzero
by its polynomial degree. So the expected sum of squared deviations
for the origin count and all direction counts is strictly below p,
by adding their individual binomial variances. Take a pair with sum
below p. Let G be the monic product at c common zeros. A homogeneous
form of degree e in U,V is divisible by G^e. Evaluation of forms of
degree e<=t is injective since a nonzero form cannot vanish on t+1
projective directions.

### A degree-optimal three-color covering on the local line

Take t=16 with binary basis 1,a,a^2,a^3 satisfying a^4=a+1,
encoding coefficients by their bits in that order. In increasing
powers of U with complementary powers of V, set

    P = [0,13,11,9,14,1,0]
    Q = [6,5,13,9,0,13,7].

The exact identity and ordered fibers for P,Q,P+Q are

    P Q (P+Q) = (U^16 V + U V^16) (6 U + 5 V)
    {0,1,2,6,11,infinity}, {3,5,7,10,13,14}, {4,8,9,12,15}.

Here the integers in the identity are field encodings. Multiplication
of the displayed coefficients proves the identity. Six is the least
possible local homogeneous degree for three nonzero forms covering
all 17 directions, since each has at most its degree in zeros.

Use P(U,V)/G^5 and Q(U,V)/G^5 as the two polynomials. Their zeros
and the zeros of their sum cover the whole cycle by the identity
and the single retained common factor at each canceled origin. Each
polynomial is nonzero by injectivity. Assign common zeros to arbitrary
colors. The color classes are nonempty by the fibers, and sizes and
degrees are bounded by

    D = 6W - 5c.

Changing a sign to convert the sum to a difference is immaterial in
characteristic two. The construction spends no additional roots to
patch uncovered projective directions.

### Four simultaneous fits

For any t=4^b set r=t/4, e=2r. Define
L(z)=sum_{0<=i<b} z^(4^i). This trace maps F_t onto F_4 with
exactly r elements per fiber by linearity and degree. For each
a in F_4 take the homogenization of degree e of

    f_a(z) = L(z)^3 + (L(z)+a)^3 + 1
           = a L(z)^2 + a^2 L(z) + a^3 + 1.

These are four distinct forms, with coefficients a at degree e.
On the affine directions z the common target L(z)^3 agrees with
exactly three labels, missing only a=L(z). Thus each fit takes
3r directions. At infinity a single label can be selected freely.

Take s=k-e(W-c), assuming 0<=s<=n. Divide the substituted forms
by G^e and multiply by a common monic product H on s infinity sites.
Their degrees are at most k, and they remain distinct. On finite
direction sites use the target L(U/V)^3 times H(V/G)^e. At the
s chosen infinity sites give all four a hit by using zero. Divide
the other infinity sites as equally as possible among the labels,
using that label's actual value at each assigned site. No hit is
needed at an origin. Each of the four fits now has

    A >= 3r n + s + floor((n-s)/4).

This formula also works with s truncated to n if there is more
degree headroom. Under the orbit and nonnegative padding hypotheses
on any growing sequence for fixed t, the lower limit of A/p is at
least (3t+1)(t-1)/(4t^2). For t>=16 this exceeds the half-rate
Johnson agreement since the expression is
at least 735/1024. The latter rational itself has square greater
than 1/2. This is conditional on the arithmetic inputs along that
sequence. There is no assertion of infinitely many such primes.

## A prime family with no extra orbit hypothesis

For **every odd v>=21 such that p=(16^v+1)/17 is prime**, both
strong conclusions in the first table hold over the minimal binary
field. In particular q=(17p-1)^2. No infinitude of these primes is known
here. The two table rows are v=23,37.

Indeed v must be prime. For a proper divisor d>1 the factor 16^d+1
would give a proper divisor (16^d+1)/17 of p. Since 2^(4v)=-1 mod p,
the order of 2 divides 8v but does not divide 4v, leaving 8 and 8v.
The former is impossible by size. Now put l=(v-17)/2. For i from
zero through v-1, set delta_i=-1 on i<l, +1 otherwise. Set

    eps_i=(-1)^i delta_i,       b_i=(15+eps_i)/2,
    M=sum_i b_i 16^i,           j=(M+1)/17.

The signed sum sum eps_i 16^i is zero mod 17 since sum delta_i=17.
The identity 2(M+1)=16^v+1+sum eps_i 16^i proves integrality of j,
and 0<j<p. The repeating base-16 digits of j/p are the digits of M
from highest to lowest followed by their digitwise complement to 15.
This follows from (M 16^v+16^v-1-M)/(16^(2v)-1)=(M+1)/(16^v+1).

The complemented extension of eps is exactly the alternating modulation
of the periodic extension of delta, since v is odd. Both constant
stretches of delta have length at least two. Thus there are no three
equal consecutive bits in the infinite digit word, including across
seams, since they would require two consecutive sign changes in delta.
Every three-digit block lies lexicographically between 778 and 887.
Subtracting the two periodic bounds gives width

    W/p <= (16^2 + 16 - 1)/(16^3 - 1) = 271/4095.

This is where the extra digit restriction matters for the fourth fit.
Take z=1/10^10. Since p>2^79, both c/p and n/p lose less than z
from their respective main terms 1/256,15/256. For instance
(sqrt(p)+2)/p <= (2^40+2)/2^79. Put w=271/4095,
c0=1/256-z, n0=15/256-z and s0=1/2-2z-8(w-c0).
The exact checks are

    172(6w-5c0)+70z < 65,
    0 < s0 < n0,      12n0+(n0+3s0)/4-z > 719/1000.

Use the four-label construction with padding truncated at n. Its
padding divided by p is at least s0, so these checks prove the claims.

## Verification

The large rows use t=16 and the following data in order of increasing m.

|m|j|W|
|---:|---:|---:|
|184|136001801693588573749909256|19276405856441740711740129|
|232|38397507803356792723533715208|5485179560430534385323137761|
|296|11111789995114481708745623874333861869181417|1388973749389450576289421899334500500161249|

Run python3 -B field7.py. It checks complete recursive prime certificates
via elements of order p-1, the exact multiplicative orders, orbits,
inequalities, local identity and directions, and all four-label trace
tables at t=4,16,64,256. The large rows use the moment proof. As a
separate full construction the script uses X^16+X^12+X^3+X+1
for the field of size 65536, with a=26 for the embedded 16-element
field. At p=257, j=B=120, U and V use coefficients 4 and 2,
respectively. The two common sites and 15 infinity sites are counted
directly. With both common sites chosen, the marking has D<=92 and
color sizes 92,90,75. The four degree-at-most-127 fits on a different
word have 189 hits each. The exact script generates every site and
word value.

Field7.lean checks the local F16 truth tables and the two large joint
numerical certificates including orbit containment and order congruences
in the kernel. The three theorems have no axiom dependencies. The
general proofs, primality checks and live lift are outside Lean.
