# C. Recovering all close words without enumerating an enormous field

**Unconditional algorithm.** Write n=p for the cycle length and k for the
inclusive message degree, so dimension is k+1. A message has to agree in at
least A distinct positions, where A>k. Word symbols are given exactly.
The following statements concern recovery. They impose no list-size promise.

* Over Q(zeta_p), on the p-th roots of unity, deterministic bit time
  polynomial in p and the word encoding suffices when
  1 <= k <= (p-1)/2 and 160 A >= 111 p.
* Over explicitly represented finite fields of characteristic ell >
  max(k,66), the same condition gives Las Vegas expected bit time polynomial
  in n and log q on **any** n distinct sites. The algorithm is deterministic
  in polynomial bit time for ell polynomially bounded in n, even over
  large extensions when the extension arithmetic is provided in a polynomial
  basis. For a prime cycle one needs p dividing q-1.
* With the cited hidden-derivative interpolation theorem, these two
  conclusions extend to **every fixed** gap A >= (k+1)+gamma n, for
  sufficiently large n. Here ell >= n suffices. The running-time exponents
  can depend on gamma. The first two claims use no asymptotic theorem.

For k=(p-1)/2 and A=ceil(111p/160), the strict improvement A^2 < kp
holds for every prime p >= 103 since
479 p^2 - 48320 p - 25600 > 0 there. At this rate the supplied qualitative
characteristic-zero bound with three distinct messages implies eventual
list size at most two, by 3(111/160)>2. More generally, if
(L+1)A >= p + Lk + delta p for fixed L and delta>0, it implies eventual
list size at most L. Recovery itself has no dependence on that qualitative
argument or its unknown cutoff. In finite characteristic these algorithms
output the whole list even when it exceeds L. No constant-list guarantee
in finite characteristic follows here.

The approach uses the BCPZZ and Jeronimo interpolation and Taylor-lifting
ideas. The steps below give a direct finite first-order certificate, an
agreement polynomial to make the parameter search finite, elementary
elimination over the algebraic closure, and a support-preserving modular
algorithm for cyclotomic words. The small-prime code implements the
first-order search by enumerating prime-field seeds. The bit algorithms
for arbitrary field sizes and number fields are proved below.

## 1. A finite interpolation test

Choose positive m, a cap c on derivative degree and a cap b on total jet
degree. Use all monomials

    X^a Y^(d-j) Z^j,   0 <= d <= b,   0 <= j <= min(d,c),
    0 <= a < m A - k d + j.

At each received pair (x,w) impose the linear constraints

    Q(x+t,w+tZ+t^2 U,Z) = 0 modulo t^m.

For any fit f, f(x+t)-w-t f'(x+t) is divisible by t^2 at each hit.
The true-weight cutoff then forces Q(X,f,f') identically zero by counting
roots with multiplicity.

Here is an exact local rank upper bound. Re-expand X and Y around x and w.
For a fixed translated total jet degree d, a column t^a(Y-w)^(d-j) Z^j
substitutes to

    sum_h binom(d-j,h) t^(l+h) U^h Z^(d-h),   l=a+d-j.

Translation may decrease d but never increases j. Write t_d=min(c,d).
At fixed d,l there are at most t_d-max(0,d-l)+1 source columns and
m-l possible output rows, ignoring the X cutoff. Thus per site use

    R = sum_{d=0}^b sum_{l=d-t_d}^{m-1}
           min(m-l, t_d-max(0,d-l)+1).

Empty intervals contribute zero. The total column count is at least
m A C - k B, with C=sum_d(1+t_d) and B=sum_d d(1+t_d). A sufficient
test is m A C - k B > n R, and one may use the exact column count.

For (m,c,b)=(48,14,66), (C,B,R)=(900,32710,13615). The equality

    48 * 900 * 111 = (13615 + 32710/2) * 160

gives strict surplus for k<n/2 at the stated threshold. The matrix uses
only polynomially many coefficients, so a nonzero Q is found by linear
algebra. This is an existence and polynomial-time bound. The large
constants do not promise practical matrix sizes.

## 2. Taylor lifting, including singular branches

More generally let Q(X,Y_0,...,Y_r) vanish identically after substituting
each desired f and its Hasse jets f^[j] through order r. Suppose r <= k,
total jet degree <= B0, X-degree <= D0, r and B0 fixed, D0 polynomial in n,
and characteristic zero or greater than max(k,B0).

Take s the highest active jet of a nonzero equation R, starting at Q.
If R depends only on X it has no identity solutions. Otherwise let
H=partial R/partial Y_s, nonzero by the characteristic condition.
Process solutions with H(X,f,...) nonzero, and recurse on the equation H
itself for those with H(X,f,...)=0 identically. This recursion may produce
extra candidates which are tested at the end. Jet degree decreases strictly,
so there are at most B0 active layers.

At a regular layer try D0+k B0+1 distinct anchors a. At least one
works for every solution at that layer by the degree of H(X,f,...).
If necessary, use an auxiliary finite extension of minimum degree with
that many elements. When an extension is needed its size is at most
(D0+k B0+1)^2, so enumeration and trial division find a defining
irreducible in polynomial time. A fit over the auxiliary field necessarily
descends to the input field by interpolation at k+1 hits.

Write f(a+t)=sum_j c_j t^j. Use just the s+2 indeterminates
c_0,...,c_s,v. Impose

    R(a,c_0,...,c_s)=0,   v H(a,c_0,...,c_s)=1.

For h=1,...,k-s the t^h coefficient of R after Taylor substitution is

    binom(s+h,s) H(a,c_0,...,c_s) c_{s+h} + G_h,

where G_h uses only earlier coefficients. Indeed a perturbation at
position s+h enters jet s in order h and earlier jets in larger order.
The binomial is invertible. Define c_{s+h} as the polynomial
-v G_h / binom(s+h,s). Its degree in these variables is at most
(B0+1)(2h-1). To see this, a term of G_h using positive excess indices
s+i_1,...,s+i_j has sum i_l <= h and never uses a lone i_1=h.
Thus sum (2 i_l-1) <= 2h-2. Initial coefficients contribute at most B0
and v contributes one. This proves the bound by induction. The expansions
can be computed by truncated polynomial arithmetic in fixed dimension.

The final constraint is the single product congruence

    product_i [T + f(x_i) - w_i] = 0 modulo T^A.

It says exactly that at least A factors have zero constant term. It works
in every characteristic, even for repeated nonzero discrepancies. The
A coefficient equations have polynomial degree and can be computed by
multiplication. The resulting variety is **finite over the algebraic
closure**. Any solution gives a degree-at-most-k polynomial through
k+1 received pairs, hence one of finitely many interpolants. Each such
polynomial determines the initial c's and the inverse v uniquely.
Higher-order residual equations from R are unnecessary. Verify hits
on every output and remove duplicates.

## 3. Elementary fixed-dimensional projection

Here is a bit-complexity justification that avoids a factor q^s from
enumeration of arbitrary extension-field seeds. It applies to a finite
zero set in a fixed number of variables. Work over an algebraic closure
for projection and use the ground field for all coefficient arithmetic.

For one branch take equations f_i=0 and a single inequation g!=0
(multiply inequations, and start with g=1), with degrees at most D>=1.
View them as univariates in the coordinate X to be removed. At any
specialized base point there exists a valid X if and only if

    g^D is outside the ideal (f_i) in the univariate ring.

When some f_i is nonzero, its common gcd with the others has root
multiplicities <=D. Divisibility of g^D by the gcd is exactly the failure
of a valid root. The all-zero specialization gives the same test since
the closure is infinite. For membership one may use multipliers of
degree <=D^2+2D. Reduce all but one multiplier modulo a nonzero f_j,
absorbing the changes into its multiplier. Comparing degrees then gives
the bound for that last multiplier as well. The all-zero case is immediate.

Build the coefficient matrix M of X^a f_i for a in this range as columns,
and append g^D to get M'. Pad by zeros through degree D^2+3D. The required
condition is rank(M')>rank(M). For each possible integer t take the
conjunction rank(M)<t and rank(M')>=t.

To represent these rank tests with polynomially many equations, let
U be any matrix to test. With **formal** parameters z,w,l,h use

    V_z[a,i] = z^(a i)  for 0 <= a < t, 0 <= i < number of rows,
    V_w[a,j] = w^(a j)  with columns indexed by the columns of U,
    P = det( V_z diag(l^i) U diag(h^j) transpose(V_w) ).

Rank at least t is equivalent to P being a nonzero polynomial in the
four parameters. Indeed Cauchy-Binet gives a sum indexed by t-row and
t-column sets. If any t-minor is nonzero, the greedy first t independent
rows have the unique minimum sum of indices among independent t-sets.
Their j-th index is at most the j-th index of any independent t-set
by prefix rank. For those rows the greedy columns have the analogous
property. The lexicographically lowest pair of exponents in l,h thus
has a single contributing nonzero minor, multiplied by two nonzero
formal Vandermondes. No evaluation of this certificate on small-field
scalars is justified. For example U=[1,1], t=1 gives 1+h, zero at
the only nonzero binary scalar.

Equating all parameter coefficients to zero expresses rank<t. Branch
on a nonzero coefficient to express rank>=t. Dimensions, determinant
degrees and the number of coefficients are polynomial in the previous
input size because the number of variables is fixed. Determinants use genuinely division-free polynomial arithmetic, specifically Berkowitz's recursive characteristic-polynomial algorithm (1984) or Mahajan-Vinay clow sequences (1997) (never Faddeev-LeVerrier, which divides by 1..t and fails in positive characteristic when t >= ell). Repeating a fixed number of projections creates
only polynomially many branches of polynomial degree. Project the finite
solution set to each coordinate separately. In one remaining variable,
a branch with all equations identically zero and a nonzero inequation
polynomial would be infinite, so it cannot occur. All other branches
are empty or covered by the roots of a nonzero equation. Enumerate
the Cartesian product of these polynomial-size finite supersets for the
fixed number of variables, then filter.

Over a finite field restrict roots of a univariate P to the field by
gcd with X^q-X using modular powering, adjusting q for the anchor field.
Standard random splitting takes expected polynomial time. For odd q
one can use a uniformly random residue modulo the split squarefree gcd
and partition roots by zero and quadratic character, using a gcd for
each class. Residues at two distinct roots are independent uniform
samples by interpolation, hence separate with probability at least 1/2.
For small characteristic ell including 2, split deterministically using
the values of each F_ell-linear trace functional Tr(theta X), with theta
running over a field basis. Try the ell possible values by gcd. The
trace pairing is nondegenerate, so the resulting cells are singletons.
All field operations use polynomial bit complexity in log q.

## 4. Deterministic bit algorithm over the cyclotomic field

Write the n=p received values in the standard power basis with a common
positive integer denominator D and numerator coefficients, all bounded
in absolute value by 2^b. Clearing input denominators gives b polynomial
in the input size. There is no claim of a bit bound independent of word
length.

Fix one genuine answer f and choose k+1 hits I for analysis only. For
each nonhit j, take the determinant E_j on I plus j with columns
1,X,...,X^k and the numerator word. It is a nonzero cyclotomic integer
by interpolation. In every embedding its absolute value is at most
(k+2)! p 2^b by the determinant expansion. Consequently the number of
distinct prime divisors of D times the product of the absolute norms is
at most

    B_bad = b + p(p-1) [b+p+(p+1)^2].

For an explicit search let T=B_bad+p+B0+4, and enumerate the primes
up to 8 T^2. More than T primes occur there. Indeed with m=4 T^2 the
central binomial coefficient is at least 2^m by averaging the binomial
sum. For each prime l its valuation is at most floor(log_l(2m)) by
the factorial valuation formula. Hence 2^m <= (2m)^pi(2m), and
8 T^2 < 2^(4T). Trial division suffices. Discard primes <=max(p,B0)
and primes dividing D.

For each remaining prime ell take any irreducible factor of Phi_p
modulo ell and reduce the word and sites into its residue field.
This factor can be found deterministically in polynomial time for
these polynomial-size primes. For instance the kernel of Frobenius
minus the identity on F_ell[X]/Phi_p consists of constants on each
factor by the Chinese remainder theorem. Split with a nonscalar
kernel element by gcd at each of the ell possible values and recurse.
Phi_p is squarefree here. The reduced sites are distinct because
each reduced generator has order p.

For the chosen f, at least one tested prime avoids all the bad norms.
At this prime the interpolant on I reduces by its invertible
Vandermonde, preserving every hit, and every nonhit stays a nonhit by
the determinant test. Run the finite-field decoder at every tested
prime. For each modular result lift its **support** by interpolating the
first k+1 modular hits over the original field. Verify the resulting
polynomial over the original field. The good prime for each answer
guarantees recovery. Different answers can use different primes, so
the proof pays no union bound over unknown hit sets. Original-field
interpolation uses polynomial bit complexity by rational linear algebra
in the p-1 dimensional power basis. The matrices for multiplication
by roots of unity reduce via X^p=1 and 1+X+...+X^(p-1)=0, with bounded
integer entries. The finite-field steps use polynomial-size ell and
extension degrees at most p-1 before any anchor extension.

## 5. Arbitrary fixed gap and attribution

For this extension (and only for this extension, separate from the 100% self-contained 160A>=111p theorems of Sections 1 through 4), invoke F. G. Jeronimo,
[arXiv:2609.05870](https://arxiv.org/abs/2609.05870) (September 2026 / ECCC TR26-169), Corollary 3.9
and Lemma 4.1, using singleton lists. For dimension k+1 and
A >= (k+1)+gamma n, these supply, for all sufficiently large n, a padded
dimension K <= A, order r<K, m=r^3 and a nonzero interpolant with
jet degree B0 bounded in terms of gamma alone and X-degree < m A.
The linear system works over arbitrary fields. Use K-1 in place of k
during Taylor lifting, then filter by the original degree. For ell>=n
the binomials and nonzero partials used above are valid once n>B0.
This is the only external interpolation input needed for the arbitrary
gap conclusion. The local Taylor recursion is the one in that paper's
Lemmas 5.6 and 5.7, with the inverse retained as an indeterminate here.
The search with the agreement product uses the full word in the root
stage and handles positive-dimensional families before agreement.
No claim of priority for hidden-derivative decoding is made.

## 6. Falsification and replay

Run `python3 decoder.py`. For n=13, ell=53, k=2, A=5 the test
uses (m,c,b)=(4,2,10). There are 300 columns against the bound 299.
The actual rank is 270. Exhaustive search of all 53^3 messages returns
exactly the two recovered fits, and 5^2<13*2. For a second test on the
same word, (Z-3-14X)^3(Y-4-5X) loses both fits if only the initial
regular locus is used. The first reappears at partial-derivative depth
two and the second at depth three, after an order drop. Further tests
check the product rule on all primes 11 to 103 and the unique
minimum-weight minor argument on all binary 3 by 3 and ternary 2 by 3
matrices. A cyclotomic support check uses the same two polynomials,
placing the first on indices 0 through 6, the second on 7 through 12,
and adding 53 at index zero. Reduction at 53 gains spurious hits at
0 and 2 respectively, whereas the selected reduction at 79 preserves
both exact supports. These are finite Python certificates. The proofs above
cover inputs outside the tests.
