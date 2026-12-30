# B. Extensions and minimal fields

Write p for the prime order of the evaluation group. A field of size
exactly p^c cannot contain it. For characteristic ell distinct from p
the smallest containing field has size Q=ell^ord_p(ell). Larger
extensions of that field can have arbitrarily large cardinality.
This distinction is important even if one only asks about existence
of an adversarial word.

**Exact descent for fixed lists.** If binom(L,2)<=Q, the existence
of L distinct degree-at-most-k fits with any prescribed lower hit
sets at these sites is identical over the minimal field and any
extension. Indeed the messages and word values satisfying the
prescribed equalities form a linear space with defining equations
over the minimal field. Each equality of a pair of messages cuts a
proper subspace if the extension witness exists. A vector space of
positive dimension a over Q is not covered by Q proper linear
subspaces, because their union has at most 1+Q(Q^(a-1)-1) elements.
Gaussian elimination preserves the dimensions on extension. Thus a
witness exists over Q. For L=1 the statement is immediate.

The assertion concerns existence over all received words. It does
not imply descent of any given word or preservation of all nonhits.
In particular taking extensions of any bad example preserves the
obstruction, even in a sequence with field size growing faster than
any polynomial. The known special prime patterns in v2 have no
assumed infinitude. To test larger **minimal** fields the replay
enumerates all p in [11,103] and primes ell<=4p+1 with order h>1,
p^2<=ell^h<=p^4 and ell^r<=5000, where r is h/2 for even h and h
otherwise. This gives 30 fields. The two-inverse-site search finds
15 examples at k=(p-3)/2 and A^2>kp. Four lengths/field cases
lack the requested equal-fiber search parameters, seven have more
than 30000 candidate subsets, and four give no witness under the
120000-disjoint-pair budget. Failures do not exclude other examples.

## A concrete separation over the smallest field of the sites

Take p=43, ell=7. Since 7^6=1 modulo 43 and neither 7^2 nor 7^3
equals 1, the smallest field has size 117649>43^3.
Use E=F_7[a] with a^3=a+5 (no root over F_7). Set z a root of
Z^2-aZ+1 in the quadratic extension. The recurrence
u_0=2,u_1=a,u_(i+2)=a u_(i+1)-u_i gives u_i=z^i+z^(-i) and
u_43=2. Thus z^43=1 and z is not 1. All 21 u_i for i=1..21 are
distinct. Digit notation below encodes x+y a+w a^2 by x+7y+49w.

For I=(1,2,3,12), J=(11,13,16,20), C=(14,15,18,19) let
P_S(T) be the monic product of the factors T-u_i for i in S.
The identity in E[T] is

    P_I - 194 P_J = (1-194) P_C.

Here 194 denotes the digit encoding. Substitute T=X+X^(-1) and
multiply by X^4. The three polynomials have degree eight, eight
distinct designated roots each, and no other zeros on the cycle.
Multiply the first and the scaled second by the product of the
first 13 remaining site factors, using increasing exponents from
0 to 42. Use these as messages beside zero. The word uses the
repeated value wherever available, then chooses the three
individual messages cyclically starting with zero on the six
remaining sites. Each message gets 13+16+2=31 hits, in degree
21. This gives

    31^2 = 961 > 43 * 22 = 946,
    3*31 - 43 - 2*21 = 8.

In characteristic zero parity.md gives a maximum excess of 3.
Even the weaker cutoff excluding 8 is checked directly in Lean.
Thus the **all-word maximum** differs, in addition to individual
ranks differing. This is a finite counterexample to a two-fit
claim, not a disproof of the Johnson theorem or of asymptotic capacity.

## Replay

The variable-degree search generalizes the two-element chord test
in split.md. Monic e-subset products are points in e-dimensional
coefficient space. Look for two equal projective directions from a
third point with disjoint roots. For each success verify the linear
identity, build z and all p powers, multiply out the evaluation
factors, and count actual hits. The implementation finds E by
trying reduction rules X^r=red with a nonzero constant and requiring
X to cycle through every nonzero element. X is a unit in each trial
and a full cycle proves that the quotient is a field. The search
terminates by cyclicity of finite-field multiplicative groups.
A trace u_1 exists in E by the definition of r. For odd h the
program finds z inside E directly. The even case checks absence
of a root in E before using quadratic arithmetic. See the printed
trace, reduction digits and root sets for reproduction of each field.
