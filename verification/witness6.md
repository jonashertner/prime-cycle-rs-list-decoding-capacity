# Uniform higher-weight witnesses

## What is uniform

Write p for the prime cycle length. The field in this note is the
exponent field of the characteristic-zero reduction. This field
plays a different role from a field containing a multiplicative
cycle of length p.

Let m be the jet length. In the truncated series ring modulo Z^m put

    C(T) = (1+TZ)^r,        E = sum_{i<m} Z^i/i!.

Use m<=p and 0<=r<p. Consider polynomials P(a,b) of bidegree (l,l)
in two jets a,b invariant under the two constant shears adding a
multiple of either jet to the other. Say the contact is at least c if

    deg_s P(a+s C(T)b, b) <= l-c

as a polynomial identity. The endpoint condition is P(E,1) nonzero.

**Theorem.** The following rows work for every local degree r.
The listed jet length suffices, and truncating longer inputs to
that length is allowed.

| l | contact at least | m | primes | available weights |
|---:|---:|---:|---|---|
|4|1|6|p>=11|8|
|7|2|10|p>=11|17,19|
|9|3|12|p>=13|29,31 and weight 27 for two residues|
|10|3|12|p>=29|26,28 with one modular correction|

The tables specify alternatives. Only one witness is needed per
row of parameters. In particular for any nonnegative a,b,d,e
and p>=29 one can take

    l=4a+7b+10d+e,      c=a+2b+3d,       m=12.

Multiply the corresponding witnesses, using a_1 b_0-a_0 b_1
for the leftover degree. Products preserve both shears and the
endpoint, and their shift degrees add. This works without any bound
on the total weight. The implication from the single coefficient
test in v5 needs l<p. The full shift identities here do not.

## Proof by polynomial identities

Take positive-index variables v_i. For an index tuple I write v_I
for their product, and w for the sum of its indices. Write z=r^2
in coefficient polynomials. The JSON tables are lists of pairs
[I, coefficients in increasing powers of z]. They define a homogeneous
form F=sum f_I(z) v_I. For l=4, write x,y,t,u,v for v_1,...,v_5.
The whole form is

    -6(z-4)(y^4+x^2 t^2) + 5(z-1)(x^3 v-2x^2 y u) + (17z-53) x y^2 t.

We check the following identities over the integers or rationals.

1. The derivation N defined by N(v_i)=sum_{0<j<i} v_j v_(i-j)
   annihilates F.
2. The coefficient of s^(l-c+1) in
   F(v_i+s binom(r,i) T^i) is identically zero.
3. On exponential coefficients, w! F(E)=scale D(z), with
   scale a positive integer having no prime factor larger than w.

Here is the complete coefficient algorithm in witness6.py and
patch6.py. In 1, replace each index i in turn by all ordered
splittings (j,i-j), sort the resulting tuple, and add f_I by tuple.
Every coefficient vanishes. For 2 retain every choice of c-1
positions J and multiply f_I by the binomial coefficients for the
other positions. The power of T is fixed at w minus the sum of
the retained indices, so one only groups by sorted retained
tuple. The output degree in r is at most w-c+1+2 max deg f_I.
The script evaluates every such sum at all integers from 0 through
that bound inclusive. These are exact characteristic-zero
identities by interpolation. In 3 one multiplies f_I by the integer
w! divided by the product of the factorials of the indices. Thus
all tests are finite identities, including those covering infinitely
many primes.

For clarity about reduction, first work over the rationals with
indeterminate r. Homogeneity and 2 give all higher-coefficient
vanishings by an additional shift and comparison of coefficients.
On putting R=a/b we get

    P(a,b)=b_0^(2l) F(R_1,...,R_(m-1)).

This is unchanged by a -> a+s b. Under b -> b+s a the derivative
of the ratio is minus its square. The terms from 2R_0 R_i cancel
the prefactor derivative by homogeneity and the rest vanish by 1.
The rational expression is constant along this shear in characteristic
zero. Composing shears interchanges a,b up to sign, so the only
possible denominator b_0 must cancel. All power-series divisions
originally used only b_0, with integral coefficient arithmetic.
Consequently the cleared polynomial has integer coefficients in
a,b,r. The shift identity uses at worst factorials of indices present.
We can therefore specialize to all stated primes including 11,13,17,19
in the degree-seven row. The endpoint for those four primes is checked
directly with inverse factorials, without dividing by w!.

## Uniformity at degrees four and seven

The weight-eight endpoint is exactly 1/8. At weights 17 and 19
the respective (scale,D) are

    (247005158400, 13z+23)
    (11732745024000, 67727z^3-1800396z^2+10709967z-13023410).

Call these linear and cubic polynomials A and B. The identity

    13^3 B = A (11445863 z^2 - 324517297 z + 2384130410)
             - 2^5 3^4 5^2 7^2 41 641

leaves only 41 and 641 above 19. For both, -23/13 is a nonsquare.
The tests include all residues at all primes from 11 through 307.
In particular, relying on just the first of these two forms would
lose actual endpoints.

## How to remove large exceptional primes without factoring

At weight 26 use the polynomial

    D26=25 z^4-65998 z^3+2436108 z^2-24435730 z+60510139.

For weight 28 take D28 to be the integer polynomial from 3 divided
by the positive gcd of its coefficients. The scales are respectively
4862213796375936000000 and 8168519177911572480000. The degree
of D28 is 13. Its coefficients are printed in verification.txt.

Compute the absolute Sylvester determinant of D26,D28 by integer
fraction-free elimination. Remove all prime factors <=28, with
multiplicity, to obtain

    M=23103473699345047807079226870107448126664350163420754765912878780040840236041634331.

A common zero modulo p>=29 requires p dividing M. Polynomial
Euclidean division modulo M uses only unit leading coefficients
and ends at a unit multiple of z-z0, where z0 is the second entry
of patch.json. Thus r^2=z0 modulo every such exceptional p.
There is no primality assumption on M.

The last table in patch.json is a form of degree 10 and weight 28.
Check identities 1 and 2 directly in

    (Z/MZ)[r] / (r^2-z0).

The verifier stores both coefficients, keeping both signs even
if a particular residue has no square root. The shifted indices
are at most 11. Its endpoint multiplied by 28! is 1 modulo M.
Reduction to any exceptional field gives a witness. Here the
shear proof works directly in that field. Indeed the numerator
degree of the rational expression along the second shear is at
most w and the denominator degree is at most w-l, by the usual
series division formula. A rational function of derivative zero
is a function of s^p. With both degrees <p this forces constancy,
so the same two-shear cancellation applies. And l<p ensures that
identity 2 implies the full shift bound in this field too.
This proves the degree-ten assertion.

## Triple contact at degree nine

The stronger result uses two independent choices of coefficients
at the same weight. Apply the identity algorithm to cert9_29.json,
cert9_31.json and alt9_31.json. For each table divide its exact
integer exponential evaluation w! F(E) by its positive content to
get a primitive polynomial. Denote these by A,B,C, respectively.
Their degrees are 22,32,32. The absolute Sylvester determinants
for (A,B) and (A,C) have 7653 and 7795 bits. Their exact gcd is

    2^597 3^728 5^326 7^258 11^25 13^2.

A common zero in any field would make both Sylvester matrices
singular by evaluating their rows at that zero. This argument
does not require leading coefficients to survive reduction.
Thus at every p>31 at least one form detects E, even for r in
an algebraic extension. The script third6.py regenerates both
determinants by integer elimination, checking every division and
linking the outputs to the Lean constants. At 13<=p<=31 we
evaluate the actual unscaled forms in the prime field. The only
joint failures are p=13 with r=6,7.

For either failure, small6.py gives a separate certificate of
weight 27. In addition to 1 and 2 we require

    [s^13] F(V/(1+sV)) = 0,     V=sum_{i=1}^{11} v_i Z^i.

The substitution uses the coefficients at indices 1 through 11.
For the coefficient of s^t the common sign is (-1)^t.
After dropping it, replace an index i by all ordered decompositions
into j+1 positive parts summing to i, with sum of the j's equal
to t. This gives the code's multinomial formula. The script uses
sparse column elimination in increasing lexicographic order and
then resums all rows with the resulting coefficients. The forms
each have 223 nonzero terms and endpoint 8 modulo 13.

To justify this last check, the derivative in s is identically
zero by 1 since the flow has derivative minus its square. The
degree in s is at most 27-9=18. Hence only the constant and
the checked coefficient can occur. For R=R_0+V the positive
part of R/(1+sR) equals

    (1+sR_0)^(-2) V / (1+(s/(1+sR_0))V).

The scalar factor cancels the changed prefactor by homogeneity.
Thus both shears hold and denominator removal is valid in this
small characteristic too.

### How the certificates were found

At a fixed weight the monomial indices are partitions. First
eliminate the splitting derivation N over the rationals. For
several integer r, restrict the shift equations to this kernel,
normalize the endpoint to 1 and solve a nonsingular subsystem.
Interpolate these solutions as rational functions of z=r^2,
then clear denominators and content. A different choice of pivot
columns at weight 31 produced the second endpoint polynomial.
This search is not a proof of any polynomial identity. The
independent coefficient tests above recheck the resulting tables
without relying on the choice of pivots, sample ranks, a degree
guess for interpolation or any computer algebra package.

## The exact gap to the requested rate

At p>=13 and any l>=9 the degree-nine product construction
certifies c>=3 floor(l/9) on just 12 jets. At p=101, r=37,
the three degree-nine tables have endpoints 4,78,41. Their
coefficients of s^6 v_1^3 after the shift at T=1 are respectively
70,95,5. Thus **each** has contact exactly three at that input.
The highest shift coefficient of a product is the product of
the highest coefficients. Taking more powers alone cannot
increase this fraction. No claim of optimality for the whole
space or for linear combinations follows.

In the characteristic-zero marking problem use the v5 pad5.md
notation M=2d+g and jet length m. The endpoint test yields

    c (M-m+1) <= 2 l d,
    c g <= 2(l-c)d + c(m-1).

For c=l/3, m=12, this only gives g<=4d+11. More generally the
v5 target m=l=K^2 t, h=6Kt, t=ceil(log2 p), K maximal with
K^3 t<=p, needs c>=l-6Kt+1. No such estimate follows when K
grows. Existence of these uniform witnesses and the all-coloring
closed rate are different assertions.

## What is in the Lean kernel

Witness6.lean checks the contact, splitting and endpoint arithmetic
for the quartic and the first-variation and endpoint arithmetic for
both septics. It also checks the constant from the linear-cubic
elimination and both nonsquare tests. The large-input checks are
exact coefficient encodings. For the quartic and the two septics
take r=B=2^128. The cleared shifted coefficient of each retained
variable, multiplied by w!, has integer coefficients with sum of
absolute values below B. Indeed the falling factorial of length i
has coefficient norm i!, so a sufficient bound is l w! times
the sum of absolute input coefficients, less than 2^110 here.
The degree in r is at most 28. Distinct retained indices are
placed 32 base-B positions apart. Factoring off the least power
of B and reducing modulo B repeatedly proves coefficientwise
equality. The exponential check is simpler, using the same bound
without the shifted factors. In the quartic check at E use the
common scale 120 and multiply the value by 8. The JSON rows of
the two septics are cross-checked against the Lean literals.

Result6.lean checks an exact Bezout equality for the two large
positive integers, the two factorizations by the displayed gcd
and a general common-divisor implication. The computation of the
Sylvester determinants, the degree-nine and degree-ten polynomial
identities and the septics' derivation identities are Python checks.
The shears, specialization and contact arguments are written proofs.
