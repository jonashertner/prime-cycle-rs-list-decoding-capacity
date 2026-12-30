# Half rate in minimal binary extension fields

**Finite counterexamples.** At each prime length p in this table the
smallest binary field containing the p-th roots of unity has size
q = 2^m. There exists a word on that cycle and three distinct
polynomials of degree at most k = (p-3)/2, each agreeing at least A
times. All rows satisfy

    288 p^2 < q < p^3,   40 A > 29 p,   A^2 > (k+1)p.

The middle row even has q > 10^12 p^2. These are simultaneous
agreements above Johnson, giving counterexamples to a two-fit cap
at that agreement. They violate the sharp three-fit Singleton
prediction by a positive fraction of the length. They do not violate
the usual Johnson list-size bound.

|p|m|A|
|---:|---:|---:|
|291280009243618888211558641|184|211810217735751273143446819|
|82280195167144119832390568177|232|59725010034161351016435359603|
|20988936657440586486151264256610222593863921|296|15262635158221578438987470302948934311842321|

A second construction gives a full three-color marking at each length,
with two polynomials and their sum all nonzero, each vanishing on
its assigned color, of degrees at most D with 1000 D < 451 p.
This permits common zeros. It is a separate example from the list.

**Scope.** The size of a field containing the cycle can be inflated
arbitrarily by extension. Here the indicated field is minimal in the
given characteristic. Section 3 gives sufficient arithmetic conditions
for asymptotic failures even with a large cofactor. Infinitude of
the relevant primes, the unrestricted polynomial-field asymptotic,
and the split prime-field case are open in this result.

## 1. Projective compression of trace pairs

Let t = 2^b with even b >= 4, p > t prime, and ord_p(2) = 2bv.
In q = t^(2v), use the prime cycle of all p-th roots. Suppose a
nonzero j modulo p and a start B satisfy

    0 <= (j t^i - B mod p) <= W,   0 <= i < 2v,

where the residue is least nonnegative. Use the compressed trace
polynomials from v4

    U_a(X) = sum_i a^(t^i) X^((j t^i - B) mod p).

At x on the cycle the value is x^(-B) Tr(a x^j) for the trace
to the t-element field. For two independent uniform coefficients
a,c, after removing this scalar the pair U=U_a, V=U_c is uniform on
the t by t grid and independent between each two distinct sites.
Indeed the trace pairing is nondegenerate, and (x/y)^j of order p
cannot be in the small field for x distinct from y.

The key change from v4 is to **combine many directions per equality**
before spending the degree budget. Let P,Q be binary forms of degree
e in U,V. Suppose three finite values a1,a2,a3 have exactly e
projective preimages each under P/Q over the small field, with no
common projective zero of P,Q there. Use

    F = (a2+a3)(P+a1 Q),   G = (a1+a3)(P+a2 Q).
    F+G = (a1+a2)(P+a3 Q).

All have degree at most eW. Away from the origin their three zero
classes are disjoint. Two choices work.

* For lists take e=t/4, Q=V^e, P=V^e L(U/V), where
  L(z)=z+z^4+...+z^e is the trace to the four-element field. It is
  nonzero by degree, hence onto by linearity. Use the three nonzero
  values in that field.
* For full markings take e=(t-1)/3, P=U^e, Q=V^e. Use all three
  nonzero elements of the four-element field. Cyclicity gives the
  three fibers of size e.

In both cases the forms are homogeneous, so the common scalar
x^(-B) is harmless. At V=0, U nonzero, P is nonzero.

Write C for the origin count and n_i for the three class counts,
r=e(t-1), E=floor(sqrt(p))+1. The means are p/t^2 and rp/t^2,
respectively. There is a choice with all four errors less than E.
Indeed the expected sum of squared deviations is p times the sum
of the four individual Bernoulli variances by pairwise independence.
That sum is strictly less than one since the classes are disjoint.
This argument is existential.

## 2. Exact cost of padding

For lists set s=k-eW and

    A = floor((p+2k+floor((3r+2)p/t^2)-2eW-5E)/3).

The checks required are

    s >= 0,   rp > E t^2,
    s+(1+3r)p/t^2+4E <= p,
    A >= s+(1+2r)p/t^2+3E.

Choose s sites outside the four classes and let H be their monic
vanishing product. The three fits 0, HF, HG are distinct by
nonempty zero classes. Set the word equal to the repeated value
where it exists. This gives each fit at most A hits so far. With
one agreement on each remaining site, the total is

    p+2(C+s)+sum_i n_i >= p+2k-2eW+(3r+2)p/t^2-5E >= 3A.

Thus each deficit can be filled before placing any surplus.
For full markings use the other e and multiply F,G by the vanishing
product of **all** sites outside the four classes. Then every site
has a vanishing member of F,G,F+G after this multiplication.
Assign common zeros arbitrarily. Every color is nonempty when
rp > E t^2, and the degrees and color sizes are at most

    D = eW+p-floor((1+3r)p/t^2)+4E.

For t=16 the list tests use e=4 and r=60. The marking tests use
e=5 and r=75. The orbit certificates follow in table order.
Here v=m/8, H0=(16^v+1)/p and B is the minimum orbit residue.

|v|H0|j|W|
|---:|---:|---:|---:|
|23|17|136001801693588573749909256|19276405856441740711740129|
|29|1009681|38397507803356792723533715208|5485179560430534385323137761|
|37|17|11111789995114481708745623874333861869181417|1388973749389450576289421899334500500161249|

## 3. An arithmetic criterion with a large predictable cofactor

Put H0=(t^v+1)/p, an odd integer by the order assumption. Seek
signs with S=sum_{i<v} sign_i t^i divisible by H0. Define
M by 2(M+1)=t^v+1+S. Its digits are t/2-1 and t/2, and
j=(M+1)/H0 is an integer strictly between zero and p. The fraction
j/p repeats the v digits of M followed by their digitwise
complement, since

    (M t^v+t^v-1-M)/(t^(2v)-1)=(M+1)/(t^v+1).

Rotations therefore have width at most 1/(t-1), so W<=p/(t-1).
All three examples above obey this test.

For fixed t and p tending to infinity through such primes the list
checks eventually hold. In fact W >= p(q/t-1)/(q-1) by averaging
the number of zeros of U_a over nonzero a. Each such polynomial is
nonzero by distinct exponents, and at each site q/t-1 nonzero
coefficients give zero. Thus s/p is at most 1/4+o(1) and bounded
away from zero by the upper bound on W. The room in the third
check divided by p has lower limit at least 3/(4t)-1/t^2, and
the last check at least one third of that. Consequently

    liminf A/p >= [2+(2+3e(t-1))/t^2-2e/(t-1)]/3  > 29/40.

Indeed at e=t/4 the bracket equals
9/4 - 3/(4t) + 2/t^2 - 1/(2(t-1)), increasing for t>=16.
The bound tends to the pairwise maximum 3/4 as t grows.

**An orbit gap, with converse.** For every j write w for the
minimum cyclic width of its t-orbit. For t>=4 under the order
assumption there is a gap with no intermediate widths. Precisely,

    w/p < 2/(t+1)
    iff j H0 - 1 has only digits t/2-1 and t/2 in v positions
    iff w/p <= 1/(t-1).

Only the first implication needs proof. Divide the residues by p.
The orbit is stable under negation since t^v = -1 modulo p. The
shortest enclosing arc of length below half a turn is unique, by
uniqueness of a complementary gap longer than half a turn. Its center
must be 0 or 1/2. At center 0 all signed representatives x_i satisfy
|x_i| < 1/(t+1), so each integer t x_i - x_(i+1) vanishes.
This contradicts periodicity of a nonzero representative. At center
1/2 all the first base-t digits are the two indicated digits. Since
the orbit shifts the expansion, and floor(t^v j/p)=j H0 - 1, the
claim follows. The strict endpoint matters. At p=17, t=16, j=1,
the two residues 1 and 16 give exactly w/p=2/17, and the digit
test fails. This is a width obstruction for this trace construction.

**Exact small-divisor obstruction.** For each odd divisor l>1 of
v put a=v/l. Then t^a+1 divides H0 because p cannot divide t^a+1.
Reduction of S modulo t^a+1 groups its digits into a columns, each
an alternating sum of l signs. If l<t, each resulting digit is
odd and has absolute value at most t-1. The resulting integer
is nonzero modulo t by its units digit but has absolute value at
most t^a-1, impossible. Conversely, for the sole modulus t^a+1,
every odd l>=t+1 works. Choose grouped digits t+1 in position
zero and t-1 everywhere else. Their value is exactly t^a+1.

**Larger cofactors.** For odd l>=t+3 suppose H0=(t^a+1)h.
Reserve positions i,i+a in each column i<a, with the two signs
equal. The other l-2 signs still realize the preceding grouped digits.
Starting the reserved pairs at -1, each flip to +1 changes
S/(t^a+1) by 2t^i. For h=1 nothing further is required. For odd h>=3
put L=ceil(log_t h). The signed criterion therefore holds whenever

    a >= 2 t^2 L ceil(log_2(8 t L)).

Indeed apply the finite digit lemma in v4 finite4.md Section 4 to
the desired residue multiplied by the inverse of two. For clarity,
a short verification is as follows. For a uniform subset sum of
1,t,...,t^(a-1), each nonzero Fourier coefficient modulo h has
modulus product_i |cos(pi z t^i/h)|. Use the first L times
J=2t^2 ceil(log_2(8tL)) factors in J consecutive blocks. Holder's
inequality and invertibility of t bound the sum over nonzero z by
the sum of J-th powers of the first block. Center z t^i/h modulo
one at x_i in [-1/2,1/2). The digits t x_i-x_(i+1) are integers
in [-t/2,t/2] and the first L determine z, since equal digits give
initial distance strictly less than t^(-L)<=1/h. Each nonzero digit
forces |x_i|>=1/(2t), so its cosine factor is at most 1-1/(2t^2)
by the sine chord bound. The J-th power is at most 1/(8tL).
Counting digit strings gives a sum at most (1+1/(8L))^L-1<=1/7.
Fourier inversion gives positive probability for every residue.

Thus for fixed t,l as above, along any such prime family with
a tending to infinity and log(2h) loglog(4h)=o(a), one would get

    q = p^(2l/(l-1)+o(1))

and the stated agreement guarantee. Here H0 can itself grow as
t^(a+o(a)), exponential in v. This is a conditional implication.
No unbounded prime family is asserted.

## 4. Verification boundaries

Run `python3 -B finite5.py`. It checks primality recursively using
complete factorizations of n-1 and a unit of order n-1, orbit
ranges, exact order, the padding inequalities and the finite digit
controls. Its live field uses X^16+X^12+X^3+X+1. All 65535 nonzero
elements occur as powers of X. With p=257, j=B=120, U and V from
coefficients 1 and X^3, the script forms the actual polynomials and
word. It gets 190,190,189 hits under degree 127 and a separate
full marking at degree at most 101. The orbit sweep covers every eligible nonzero j for primes 7 through
307 and t in {4,16,64}, giving 5016 cases, 26 narrow orbits counted
with origin j, and two exact boundary cases. The other three lengths use
the proven moment argument, without enumerating the words.

`Finite5.lean` checks the middle row's orbit range, order congruences,
size comparisons and padding arithmetic, plus small numerical controls.
The three theorems print no axiom dependencies. The general arguments
and primality proofs are outside Lean.
