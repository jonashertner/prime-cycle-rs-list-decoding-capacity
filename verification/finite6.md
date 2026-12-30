# Multiplying lists by lifting a small received word

**Finite results.** Let p be the prime cycle length and k=(p-3)/2
the inclusive degree cap. The fields below have size q=2^m and are
the smallest fields in characteristic two containing the cycle.
Each entry is a guarantee of M distinct fits on one word, each with
at least A agreements. Different rows may use different words.

|m|p|M|A at least|
|---:|---:|---:|---:|
|152|24517014940753|6|14813158702415|
|184|291280009243618888211558641|24310|153604692374411045734144758|
|232|82280195167144119832390568177|24310|41363809944796048700211741989|
|296|20988936657440586486151264256610222593863921|24310|11068384565447184279765098444485153993758099|
|232|82280195167144119832390568177|12870|43562531231754419738342953139|
|232|82280195167144119832390568177|715|48383636417328983664526062990|
|83|57912614113275649087721|32896|29068977457207239098666|
|83|57912614113275649087721|1024|29832473880882058176279|
|19|524287|131328|262654|

At m=184,232,296 the three guarantees M=24310 at 1000A>502p,
M=12870 at 1000A>529p and M=715 at 1000A>588p all hold.
Here 288p^2 < q < p^3, with q > 10^12 p^2 at m=232. At m=152,
q > 387397p^3. All listed examples have MA > p+(M-1)k.
Their agreements lie below the Johnson agreement. These are
finite obstructions to a fixed-list Singleton inequality and
to small list caps at the indicated agreements. They do not
settle the asymptotic statement for all lengths or split prime
fields. Section 4 has a sharp bound for a restricted class over
every field, attained at every Mersenne prime length.

## 1. Lifting lemma for a whole projective word

Let t be a power of two, t<p, q=t^u, u=ord_p(t). Take an integer
j nonzero modulo p. Choose B so that the representatives
(j t^i - B mod p) are in [0,W] for 0<=i<u. Use

    U_a(X) = sum_{0<=i<u} a^(t^i) X^((j t^i - B) mod p).

At a cycle site x its value is x^(-B) Tr(a x^j) for trace to
the t-element field. The exponents are distinct. For independent
uniform coefficients a,b, the pair (U,V)=(U_a,U_b), after removing
x^(-B), is uniform on the t by t grid, independently between
each pair of distinct sites. Indeed trace is a nonzero linear
functional by its polynomial degree. The two arguments x^j,y^j
are independent over the small field since their ratio has order p.

Set E=floor(sqrt(p))+1. Simultaneously there are at least

    c = floor(p/t^2)-E                      origin sites,
    n = floor((t-1)p/t^2)-E                sites per direction.

The expected sum of squared deviations of the counts of the origin
and all t+1 directions from their means is less than p by pairwise
independence and the one-site multinomial variances. Fix a pair
with sum less than p. Require c>=0 and n>0 in the applications.

Use one representative (z,1) for each finite direction and (1,0)
at infinity. Let a local word on these directions have a list of
M distinct homogeneous forms of degree e in [1,t] agreeing on
respective subsets S_i. Coefficients and word can use the full field.
For any g in {e-1,e}, choose integers 0<=d_z<=n satisfying

    eW - gc + sum_z d_z <= k.

Then the prime cycle has M distinct degree-at-most-k fits with
respective agreement counts at least

    (e-g)c + sum_z d_z + sum_{z in S_i} (n-d_z).                  (1)

**Proof.** Form the monic polynomial G vanishing once at c chosen
origin sites. Substitute (U,V) in each local form. Every result
is divisible by G^e. Divide by G^g and multiply by a common product
H on d_z chosen sites per direction. This gives the claimed degree.
The substitution is injective because any nonzero form of degree
at most t cannot vanish at all t+1 directions. The common rational
multiplier preserves injectivity. At a direction site with pair
equal to lambda times the fixed representative, use the local word
scaled by lambda^e H(x)/G(x)^g. Use zero at the origins. This
accounts for every term of (1) on disjoint sites. When g=e no hit
at a canceled origin is needed.

This extends the short-orbit inputs in v4 and v5. The new feature
is lifting an arbitrary small list, with the choice to divide out
common factors to high order before adding chosen padding.

## 2. Instantiations and a length-uniform consequence

Put e=t/2-1 and s=k-eW+(e-1)c. In the following three applications
s>=0. For the first take d_z=floor(s/(t+1)) on all directions,
requiring d_z<=n. In the next two take d_infinity=min(s,n)
and zero elsewhere. Use g=e-1.

* **Projective interpolation.** The finite word is z^(e+1). Pick a
  value at infinity outside the small field. Each e+1 directions
  give one interpolant. For a finite subset S of size e+1 the
  polynomial is Z^(e+1) + product_{z in S}(Z-z). Its coefficient of
  Z^e is in the small field. For a subset containing infinity,
  use Z^(e+1) + (Z+b) product_{z in S}(Z-z) on the e finite points
  S, with b equal to the desired leading coefficient plus sum S.
  Here b is outside the small field. Thus each polynomial fits
  exactly the prescribed e+1 directions. Homogenize to degree e.
  Formula (1) gives
  M=binom(t+1,e+1), A=c+(e+1)n+(t-e)floor(s/(t+1)).
* **Only finite subsets.** Keep the binom(t,e+1) finite subsets
  and pad at infinity. This gives A=c+(e+1)n+min(s,n).
* **One extra agreement.** For t>=8 use finite word z^(e+2).
  For every subset S of size e+2 with sum zero use
  Z^(e+2) + product_{z in S}(Z-z). The top two coefficients
  vanish and the finite agreement set is exactly S. These subsets
  number binom(t,e+2)/t, since translation by a field element
  shifts the sum by that element for this odd size. Now
  A=c+(e+2)n+min(s,n).

For t=16 these give the three stated list sizes. For m=184,296
one can instead use e=g=8 and no padding, since 8(W-c)<=k.
The first interpolation works with e=8 and gives
binom(17,9)=24310 and A=9n. For m=152 use t=4 and only finite
subsets. The integer orbit inputs for independent replay follow.

|m|t|j|
|---:|---:|---:|
|152|4|8172743495306|
|184|16|136001801693588573749909256|
|232|16|38397507803356792723533715208|
|296|16|11111789995114481708745623874333861869181417|

**Conditional asymptotic implication.** For fixed t>=8 on any
unbounded prime sequence with W<=p/(t-1) and q>t, the three
arguments give respective lower limits for the best A/p of

    1/2 + (3t^2-4t+4)/(4t^2(t^2-1)),
    1/2 - 1/t^2 + 1/(2(t-1)),
    1/2 + (t-2)/t^2 + 1/(2(t-1)).

Indeed one may replace W by its upper bound, rounding down before
computing s. The limiting s/p is then 1/(2(t-1))+(t/2-2)/t^2,
strictly below (t-1)/t^2. Substitution gives the formulas. In the
last case the list size is at least 2^(t-1)/(t(t+1)) by the
central binomial coefficient and its adjacent ratio. Thus this
geometry can import an exponential dependence on inverse excess
over rate. The arithmetic hypothesis is essential to this argument.
No infinitude follows from the orbit checks.

## 3. A different mechanism for binary trace polynomials

Here t=2, q=2^m and W is the width of a binary orbit. Put
s=max(0,W-k). Pick independent uniform coefficients to give a
tuple of binary traces y(x), multiplying the compressed polynomials
by x^B at each site. At each site the tuple is uniform, pairwise
independently across sites. Let M distinct binary linear functionals
of the tuple each agree on at least a fraction mu of its ambient
space with a prescribed Boolean target. Suppose the tuple has d
coordinates with 2^d<=q/2 and set

    E=floor(sqrt(2(M+1)p))+1,   floor(p/2^d)-E >= s.

Then there are M distinct fits with A>=floor(mu p)-E-s.
The expected sum of squared deviations in the M hit counts and
the common zero tuple count is at most (M+1)p. With probability
strictly above one half all deviations are below E by Markov's
inequality. Dependence of the d trace coefficients over the binary
field has probability at most (2^d-1)/q, by testing each nonzero
combination. Thus both requirements hold together. Multiply the
target and the linear forms by x^(-B), then divide their underlying
polynomials by the product on s common zeros. Divide the word by
the same product outside those sites and assign arbitrary values
on them. Distinctness follows by looking at the coefficient of
the first orbit exponent. The word values and polynomial evaluations
use at most two values per site outside the s exceptions.

Two explicit choices, with h a power of two, suffice.

1. Use d=2 log_2 h bits (u,v) in two equal blocks. For binary dot
   product, take target u.v and labels b.u+c.v with b.c=0. There
   are M=h(h+1)/2 labels, counting c freely for b=0 and half the
   choices otherwise. Since
   u.v+b.u+c.v=(u+c).(v+b) for these labels, every label attains
   mu=(h+1)/(2h).
2. Use d=3 log_2 h bits as (u,v,w) over the h-element field.
   Fix a nonzero binary linear functional T on this field. Take
   target T(uv/w) if w is nonzero, zero otherwise. Use all
   M=h^2 labels T(a u+b v+ab w), which are distinct by the
   nondegeneracy of multiplication followed by T. Given nonzero w,
   the discrepancy is T((u+bw)(v+aw)/w). Thus the hit fraction is
   (h+1)/(2h). At w=0 at least half agree per label. Consequently
   mu=(h^2+h-1)/(2h^2) works.

The script takes the conservative E=h(floor(sqrt(p))+1) for
choice 1, using the sharper variance bound (M+1)p/4 so the
probability of failure is at most (M+1)/(4h^2)<1/2 for h>=2.
For choice 2 it takes E=2h(floor(sqrt(p))+1). At m=83 the orbit
starts from j=1725930498991895. Choice 1 uses h=256 and choice 2
uses h=32.

**Sharp scaling on a restricted class.** Suppose along a sequence
with p growing, W<=p/2+o(p). Choose powers of two h tending to
infinity slowly enough that h^4/sqrt(p) and h^3 s/p both tend to
zero. Such choices exist because s/p tends to zero. Choice 2 applies
and gives liminf M(A/p-1/2)^2 >= 1/4. This constant is optimal
for lists binary at all but s sites when Ms/p tends to zero, as
shown next. This statement is conditional on the orbit widths,
with no uniform claim on all p.

## 4. An exact optimum at prime lengths 2h^2-1

Suppose M distinct fits of degree at most k take at most two distinct
values at each of n=p-s sites. **No restriction on the field or
the site set is needed.** At these n sites, if r_i of the fits
match the word, at least binom(r_i,2)+binom(M-r_i,2) pairs agree
provided the word matches one of the two values. We can ensure this
by changing the word where no fit matches, which only increases
agreements. At the other s sites let r denote the total number
of matches and P the sum of equal unordered pairs. The sum of pair
agreements is at most k binom(M,2). Expanding the preceding counts
and applying Cauchy gives, when the expression squared on the left
has nonnegative base,

    [M(2A-n)-2r]^2 + 4nP <= nM [ n+(M-1)(2k-n) ].               (2)

Indeed the per-site pair count is at least
((2r_i-M)^2+M^2-2M)/4. Using r<=sM and k=(p-3)/2 in (2)
gives the upper constant in Section 3 for A>=p/2. Explicitly,
M max(0,2A/p-1-s/p)^2 <= 1 + Ms/p.

Take p=2h^2-1 prime, h a power of two at least two. Set
M=h(h+1)/2, k=h^2-2, n=p-1 and A0=h^2+h-2.
At this size **the largest possible minimum agreement in the
one-exception class is exactly A0**, allowing the field and sites
to vary. To see the upper bound, direct multiplication gives

    [M(2A0-n)]^2 = nM [ n+(M-1)(2k-n) ].

If A>=A0+1 then (2) forces r=M. But at that exceptional site
P>=binom(M,2)>0, a contradiction.

For attainment take the p nonzero elements of the field of order
p+1. Let b_1,...,b_d be a binary basis of its trace-zero subspace,
d=2 log_2 h. Map y to the d bits Tr(b_i y), grouped as (u,v).
This map has kernel {0,1} by the nondegenerate trace pairing.
Thus on y distinct from 0,1 each nonzero tuple occurs twice.
For each label of choice 1, let lambda be the corresponding
binary combination of the b_i and use the polynomial

    Tr(lambda X) / [X(X+1)].

Here the numerator is the trace polynomial. It vanishes at 0,1,
has degree at most h^2, and the quotient has value lambda at 1
by the linear term of the translated numerator. Take the word
(u.v)/[y(y+1)] off the exception and zero at 1. Each label has
exactly 2(M-1)=A0 agreements off 1 since the omitted zero tuple
was a hit. The zero label has one extra hit. This proves attainment
on the prime cycle. Infinitely many Mersenne primes are not assumed.

## 5. What is machine checked

Run `python3 -B finite6.py`. It checks exact primality by trial
division or complete factorizations of p-1 and testing a unit of
order p-1, the orders of two, orbit widths and list arithmetic.
The local projective test builds all 24310 distinct polynomials
over the field of 256 elements. A separate live lift over
X^16+X^12+X^3+X+1 at p=257 uses j=B=120 and trace coefficients
1 and the cube of the residue generator. There is one origin and
one absent direction, so the positive-count hypothesis of the
uniform lemma is not used there. Direct construction with six
cancellations and 14 padding roots gives 715 distinct polynomials
of degree at most 127 with 143 to 161 hits. Evaluation uses the
polynomial block matrix on every site and independent Horner controls.
The binary optimum is checked by actual division and evaluation at
p=7,31,127. The vectorial labels are checked at h=2,4,8.

`Finite6.lean` checks the contradiction step in (2) at one exception
given the arithmetic hypotheses, several extremal identities and
the main orbit and padding inequalities at m=232 and 83. All four
declarations print zero axiom dependencies. The general construction,
moment proofs, primality tests and evaluation algorithms are outside
the Lean statements.
