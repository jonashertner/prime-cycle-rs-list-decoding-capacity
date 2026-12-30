# Half-rate obstructions from short Frobenius orbits

**Unconditional finite results.** Here p is the prime length,
k = (p-3)/2 the inclusive degree cap, and q the *smallest* field
size in the indicated characteristic containing the p-th roots of unity. Write A for a certified
lower bound on the simultaneous agreement of three distinct fits.
The adversarial word is allowed to depend on the field.

| p | q | A | 3A - p - 2k |
|---:|---:|---:|---:|
| 61681 | 2^40 | 41460 | 1021 |
| 6700417 | 2^64 | 4509193 | 126748 |
| 15790321 | 2^56 | 10630238 | 310075 |
| 54410972897 | 2^112 | 36657332387 | 1150051370 |
| 2879347902817 | 2^136 | 1940568711590 | 63010329139 |
| 24517014940753 | 2^152 | 16515465665219 | 512367114154 |
| 4404047 | 3^31 | 2945088 | 27173 |

In each of the last three binary rows, p^3 < q < p^4 and the
excess exceeds p/49. For the largest of these p, q > 387397 p^3.
These half-rate agreements fall below the Johnson agreement.
They address the stronger fixed-list Singleton inequality.

A different construction gives three fits *above* the Johnson agreement
at p = 57912614113275649087721, q = 2^83 = 167p+1,
A = 43433580360428586756549. It also gives a possibly different
word with 32767 fits violating the exact fixed-list inequality.
All tests use the order of the characteristic modulo p itself.
Adjoining extra constants plays no role.

**Asymptotic scope.** Sections 2 and 4 give sufficient arithmetic
conditions for fixed positive excess at half rate. Infinitude of the
required primes is open here. No finite table refutes an asymptotic
bound with an unspecified sublinear remainder.

## 1. A compressed trace test

Let q = t^u with t a prime power, p prime dividing q-1,
p > t, and u the order of t modulo p. Put the least nonnegative
residues of j, jt, ..., jt^(u-1) in an interval of integer width W
modulo p, with j nonzero modulo p. Subtract its initial residue b
and reduce modulo p. The resulting exponents belong to [0,W].
At each site x of order dividing p, the polynomial

    F_a(X) = sum_{i=0}^{u-1} a^(t^i) X^((j t^i-b) mod p)

has value x^(-b) Tr(a x^j), using the trace down to the t-element
field. Its degree is at most W. A nonzero a gives a nonzero polynomial
since the exponents are distinct. This test measures the orbit on the
actual subgroup, allowing the ambient trace polynomial to have much
higher degree.

For uniform a, each trace is uniform over the small field. For x and
y distinct the two traces are independent since (x/y)^j has order p
and cannot belong to that field. To see this directly, the trace is a
nonzero linear functional since its defining polynomial has degree
less than q. Multiplication by a nonzero scalar is a bijection, so
the linear combination of the two traces with any nonzero pair of
small-field scalars is a nonzero functional.

## 2. Four-element target field and cubic-size or larger alphabets

Take t = 4, use independent a,c, and classify the p trace pairs
(Tr(a x^j),Tr(c x^j)) into the origin and the five one-dimensional
directions. The expected counts are p/16 and 3p/16 per direction.
The expected sum of the six squared deviations is

    p (1 - (1 + 5*9)/256) < p,

by independence at each pair of sites. Thus one pair a,c realizes
all six counts within B = floor(sqrt(p))+1 of their means.
Write C for the origin count and n for the sum of the counts on the
directions F_a=0, F_c=0, F_a=F_c. With s = k-W define

    A = floor((p+2k+floor(11p/16)-2W-5B)/3).

It suffices that

    s >= 0,      16B < 3p,      s+10p/16+4B <= p,
    A >= s+7p/16+3B.

The second condition ensures every direction is represented.
Choose s additional sites outside the C+n counted sites, possible by
the third condition. Let H be their monic vanishing product.
Use the three messages 0, H F_a, H F_c. Give the word the common
value on the C+s sites, and the repeated value on the n sites.
Their individual counts are at most s+7p/16+3B. Assigning any one
message on each unused site gives total

    p + 2(C+s) + n >= p+2k+floor(11p/16)-2W-5B >= 3A.

Fill each deficit to A first. Distinctness follows from representation
of each direction. This proves the binary rows of the first table.

**A reproducible digit criterion.** Let m = 4v be the order of 2
modulo p, so p divides 4^v+1 and u = 2v. Set h = (4^v+1)/p.
Look for a v-digit base-four integer M with digits 1 or 2 and
M+1 divisible by h. With j = (M+1)/h, the base-four expansion of
j/p repeats M followed by its digitwise complement in 3, since

    (M*4^v + (4^v-1-M))/(4^(2v)-1) = (M+1)/(4^v+1).

Every rotation lies in [1/3,2/3], giving W <= p/3. The construction
can be searched by matching two half-word residue tables. The last
three binary rows have the following certificates.

| v | h | j | W |
|---:|---:|---:|---:|
|28|1324321|18141404902|18128163093|
|34|102505121|960540733978|958266434861|
|38|3081854129|8172743495306|8171527950141|

Under this digit criterion, sufficiently large p needs no extra
width hypothesis. Indeed, the first trace vanishes on at least p/4-2B
sites counting the common roots. Thus W >= p/4-2B. Substituting the
formula for A shows the margin A - (s+7p/16+3B) is at least

    p/8 + (W-k)/3 - 14B/3 - 2 >= p/24 - 16B/3 - 2.

The room condition follows from the same lower bound on W.
Taking p >= 10^10 suffices for these tests and for

    3A - p - 2k >= p/48 - 5B - 3 > p/49,

since 5(sqrt(p)+1)+3 < p/2352. If such primes are unbounded with
4v <= C log_2 p for fixed C, they refute the uniform fixed-list
half-rate assertion over polynomial-size fields. Section 4 gives a
sufficient condition for the digit check purely in terms of h and v.

**Ternary variant.** If t=3 and the interval contains 0, choose
b=0 when the residues themselves lie in [0,W], as in every tested
case. The three messages 0, F_a, 2(F_a-1) have exactly one double
on each site, according to the three trace values. Each of the
three double classes has size within B = floor(sqrt(2p/3))+1 of p/3
for some a, by the same sum-of-variances proof. For s=k-W >= 3B,
one may keep p-s sites balanced among the classes with sizes differing
by at most one, since every class has size at least ceil((p-s)/3).
Multiply by the common product on the s removed sites. The minimum
agreement is floor((2p+s)/3). The example with m=31 uses j=970 and
W=2174850. The script checks four further cases.

## 3. Binary pencils of any fixed dimension

Take t=2, q=2^m, and 2 <= r < m. Choose a uniform r-dimensional
binary subspace U in the coefficient field. At a fixed site the
probability that all the traces for a in U vanish is

    (2^(m-r)-1)/(2^m-1),

since the annihilator of U is uniform of dimension m-r for the
nondegenerate trace pairing. Thus for some U the number of common
roots of the polynomials on the cycle is at least

    C = ceil(p (2^(m-r)-1)/(2^m-1)).

If C >= s = max(0,W-k), divide all nonzero F_a, a in U, by the
product on s such roots. These 2^r-1 messages have degree <= k and
are distinct by linearity and nonvanishing. At unremoved sites set
the word to 0 on common roots and otherwise to x^(-b) divided by
the same product. On removed sites take any value. Each trace is
nonzero on at least p-W sites by root counting. Its only nonzero
value is 1. Hence every message has at least

    A_r = p-W+C-s

hits. This argument uses no independence heuristic about codewords.

For j as in the binary rows of finite4.py, the W used is the maximum
residue minus the minimum residue. For the 83-bit case j =
1725930498991895, W = 28956747168901899573481. The script also gives
three-fit lists above the Johnson agreement for m = 23,37,49,59,77.
It prints the largest consecutive r tested to violate
(2^r-1)(A_r-k) <= p-k. The 83-bit example reaches r=15.

## 4. Why a class of small cofactors always works

**Finite digit lemma.** Fix an even integer B>=2 and an odd
modulus h>=3 with gcd(B,h)=1. Put

    L=ceil(log_B h),    r0=2 B^2 ceil(log_2(8 B L)).

For J>=L r0, every residue modulo h is attained by a **positive**
sum S of a subset of 1,B,...,B^(J-1).

For a uniform random subset, at additive frequency a modulo h the
absolute expectation of the character of S equals

    product_{i<J} |cos(pi a B^i / h)|.

Write F(a) for the product over the first L indices. Ignore the
factors after the first L r0 indices. By Holder over nonzero
frequencies, the sum of these bounds is at most

    product_{j<r0} (sum_{a!=0} F(B^(jL)a)^r0)^(1/r0)
    = sum_{a!=0} F(a)^r0,

since multiplication by B is a permutation. Let x_i denote the
representative of a B^i/h in [-1/2,1/2). The L balanced digits
d_i=B x_i - x_(i+1) are integers in [-B/2,B/2]. They determine a
uniquely, because identical digits force |x_0-x'_0| < B^(-L) <= 1/h.
Only a=0 has all digits zero. Each nonzero digit forces
|x_i|>=1/(2B), so its cosine is at most 1-1/(2B^2) by the chord bound
sin(x)>=2x/pi on [0,pi/2]. This factor raised to 2B^2 is below 1/2
by the binomial theorem applied to the reciprocal. Consequently

    sum_{a!=0} F(a)^r0 <= (1+B/(8BL))^L-1 <= 1/7

by counting digit strings and bounding binomial coefficients by
L to the power of the index. Fourier inversion gives probability at
least 6/(7h) for every residue. Since r0 >= log_2 B+1, even deleting
the empty subset of probability 2^(-J) leaves positive probability.

**Application to the base-four digits of Section 2.** Take B=4, J=v,
h=(4^v+1)/p. Add the constant (4^v-1)/3 to S to obtain M. Targeting
-1 minus this constant gives the required digits for M. This also
works directly for h=1. Thus along any unbounded sequence with
ord_p(2)=4v and log(2h) loglog(4h)=o(v), the minimal field has
q=p^(2+o(1)) and the fixed-list excess is at least p/49 eventually.

**Application to Section 3.** Set h=(2^m-1)/p, choose a spacing l>=2
and take B=2^l, J=floor(m/l). Use a positive multiple S of h from
the digit lemma (or 1 if h=1). Set j=S/h. The m-bit cyclic word for
S has ones separated by at least l positions even at wraparound.
Multiplication by 2 rotates the digits modulo 2^m-1. Thus the
residues of j 2^i divided by p are recurring binary fractions with
the same spacing. Bounding by the geometric series gives

    W/p <= 2^(l-1)/(2^l-1).

Along any unbounded prime family with log(2h) loglog(4h)=o(m),
each fixed spacing eventually works. For every fixed r>=2 the
lower limit of the maximum (2^r-1)-fit agreement fraction is at
least 1/2 + 2^(-r), by taking successively larger fixed spacings
in Section 3. This exceeds 1/2 + 1/(2(2^r-1)), the fixed-list
capacity prediction. The r=2 limit is exactly 3/4 by the pairwise
overlap bound 2A<=p+k. This conditional implication includes growing
cofactors. Neither application asserts infinitely many eligible primes.

## 5. A barrier to using a large trace base

Let t>=3 and u>1 be the order of t modulo p. Suppose some orbit
j t^i lies in a cyclic interval of width less than 3p/(2t).
Then

    Phi_u(t)/p <= (2u)^phi(u),

where Phi is the cyclotomic polynomial and phi is Euler's totient.
In particular taking u=3 forces (t^2+t+1)/p<=36. Varying the trace
base at bounded order still requires large prime factors within a
constant of the whole cyclotomic value. This barrier applies to
short orbits of the stated width.

To prove it, divide residues by p and let a be the initial endpoint
of the covering arc. Translate by -c/(t-1), c=floor((t-1)a).
Every translated point now lies in [0,1/(t-1)+3/(2t)) modulo one,
and in fact has representative below 3/t. Translation commutes
with the t-fold map modulo one. The translated fraction
(j/p-c/(t-1)) mod 1 therefore has purely recurring base-t digits
0,1,2 with period dividing u. Write it as P(t)/(t^u-1), where
P has degree <u and coefficients from {0,1,2}. Then

    P(t) = j (t^u-1)/p - c (t^u-1)/(t-1) mod (t^u-1).

The integer Phi_u(t)/p divides both terms. But Phi_u(t) does not
divide the first term as p divides none of the factors Phi_d(t) for
proper d dividing u. Thus P is not divisible by Phi_u as a polynomial.
Their nonzero integer resultant is a multiple of Phi_u(t)/p by the
integral Bezout identity for monic Phi_u. Every factor P(z) in its
product over primitive complex u-th roots has absolute value at most
2u, proving the bound.

## Verification

Run `python3 -B finite4.py`. Over the binary field with modulus
X^8+X^4+X^3+X^2+1 and p=17, all 65536 coefficient pairs verify
the six-class moment identity. For X^11+X^2+1 with p=89, the
script divides out actual common roots and evaluates all three fits.
Small primes 7 to 307 check cyclic digit and spacing rules.
For all odd h from 3 through 301 and B in {2,4,8,16} it verifies
the balanced digit injection, the contraction inequalities and
positive subset coverage. Larger candidates are certified by modular
exponentiation and exact inequalities, using trial division or
complete factorizations of p-1 and an element of order p-1 to
certify primality. Finite4.lean independently checks the largest
base-four and binary orbit ranges and arithmetic with no axiom
dependencies. The trace identities, moment estimates and existence
proofs are mathematical arguments outside Lean. No exhaustive
enumeration of words at the large lengths is needed or claimed.
