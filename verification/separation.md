# A finite separation of the two maximum agreements

For degree cap k let A3(p,k,E) be the largest A for which **some**
word on the prime cycle over field E has three distinct polynomial
messages agreeing in at least A positions each. Use k=(p-3)/2.
Here are universal comparisons between the maxima, allowing the
extremal words to be completely different in the two fields.

| Size bound on q | Strict lower endpoint for p | Primes through 5000 |
|---|---:|---:|
| p^2 | 109 | 640 |
| p^3 | 211 | 622 |
| p^4 | 283 | 608 |
| p^5 | 397 | 591 |
| p^6 | 487 | 576 |

**Theorem.** In each row, for every prime above the indicated endpoint
through 5000 and **every** finite field of size q at most the indicated
bound with p dividing q-1,

    A3(p,k,F_q) > A3(p,k,Q(zeta_p)).

These are sufficient ranges. There is no assumption about the
multiplicative order of the characteristic beyond containing the sites.
This uses a field-native lower bound in tandem with the characteristic
zero all-markings upper bound.

**Proof.** Let B be the second column of bounds.csv. By parity.md the
right side is at most floor((p+2k+B)/3). Let A be one larger and
b=3A-p-2k. For q<=p^j try the following exact inequalities.

1. Set d=floor((p+b-k)/3). Test 3<=b<=d<=k and
   binom(p-b,d) > (p^j-1)^(b-1).
2. Set c=ceil(b/2) and m=floor((p+2c-k)/6). Test 2<=c<=m,
   2m<=k and binom(floor(p/2)-c,m) > (p^j-1)^(c-1).

The first test uses the direct normalized products at the end of
split.md. The second uses the inverse-pair version with 2c>=b.
The chosen degrees meet the padding inequalities before cancellation,
so they also meet them after cancellation. Either success implies
A3(p,k,F_q)>=A. The exact loop in verify.py checks at least one
success on every stated prime, and counts all fields symbolically
by using the upper bound for q. No search for the actual exponentially
many candidate products is required to prove this existence statement.

At p=4999, k=2498, B=4, the characteristic zero upper bound is 3333.
Here are stronger lower bounds from test 1 with a larger b.

| j | d | b | Finite A3 at least | Example split prime q in (p^(j-1),p^j] |
|---:|---:|---:|---:|---:|
| 2 | 878 | 135 | 3376 | 19997 |
| 3 | 863 | 90 | 3361 | 25034993 |
| 4 | 856 | 67 | 3354 | 124925069989 |

The three binomial inequalities are checked again by Count.separation
in Arithmetic.lean. The actual 4999 entry of bounds.csv is a C
computation. At p=43 the complementary Parity43.lean and Witness.lean
provide a smaller separation with both finite parts checked directly
in the kernel. That example also has agreement above the Johnson
threshold. The displayed 4999 lower bounds do not reach that threshold.
This distinction matters for interpreting the failures of exact transfer.
