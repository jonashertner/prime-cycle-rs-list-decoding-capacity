# Large local degree in the exponent reduction

This supplementary lemma is over the **reduced** exponent field, before
testing the lift in overlap.md. Examples here are witnesses at that stage
only. The proof uses an ordinary first derivative of a rational function
of degree p in characteristic p.

Use the notation of overlap.md. Set $j=p-n+\beta$ and let J be the monic
product for the j omitted or incorrectly colored exponents. Thus
$2d+j<p$ and $3d+j\ge p$. Suppose also $2d<p-1$, as holds in the
full-density range $27D\le 11p$ for $p\ge 7$. Take the primitive reduced
pair $f,g_0$ of degrees $d,d-r$ and denote the second coordinate here by
$G=g_0$. If infinity is a color in these coordinates then
$r\le3d+j-p$, by multiplying the three linear factors. Otherwise translate
the three finite colors so that they sum to zero, changing f by a multiple
of G. Let $z^3+a z+b$ have these roots.

**Reduced rigidity lemma.**

* For $a=0$, either $3r\le4d+2j-p-1$ or the function is exactly
  $f/G=\lambda(X-\alpha)^{(p-1)/3}$, where $p=1\bmod 3$,
  $\lambda^3=-b$, and $J(\alpha)=0$.
* For $a\ne0$, one has $2r\le4d+2j-p-1$. Under the extra conditions
  $2d+2j\le p$ and $5d+2j<2p$, one also has $4r\le5d+2j-p-1$.

In particular on the full cycle, if $5\delta<2p$ and $a\ne0$, then
$4(\delta-r)\ge p-\delta+1+3\beta$. At $p=13$ equality is possible.

## Proof

Set $H_0=f^3+a fG^2+b G^3$. All the correct marks give a polynomial U with
\[
       J H_0=(X^p-X)U,\qquad w=\deg U=3d+j-p<d.
\]
Since U divides $H_0$, it is coprime to G. For any polynomial v write
\[
   L(v)=3v' JU+v(J'U-JU'),\qquad A=L(f),\quad B=L(G).
\]
We have
\[
 \frac{f^2 A}{U^2}
   =\left(\frac{J f^3}{U}\right)'
   =-1-\left(\frac{J(a fG^2+b G^3)}{U}\right)'.
\]
Put $l=2$ for $a\ne0$ and $l=3$ otherwise. The fraction being
differentiated on the right has numerator degree minus denominator
degree $p-lr$. If $p-lr>1$, it is strictly less than p, so its
derivative has degree difference exactly $p-lr-1$. Comparing degrees
gives
\[
               \deg A=4d+2j-p-lr-1.
\]
If $p-lr\le1$, the right side has no pole at infinity, forcing $A=0$
because $w<d$. This is possible only for $a=0$ by $2d<p-1$.
The derivative kernel in $\mathbb F_p(X)$ is $\mathbb F_p(X^p)$,
as follows by expansion in the basis $1,X,\ldots,X^{p-1}$. Hence
$Jf^3/U$ is a p-th power. Its denominator degree after cancellation
is below p, so it is a polynomial. It is monic of degree p and must
be $(X-\alpha)^p$ for some $\alpha\in\mathbb F_p$. Subtraction
gives $b JG^3/U=\alpha-X$. Dividing the two identities yields
$(f/G)^3=-b(X-\alpha)^{p-1}$. Unique factorization proves exactly
the stated exceptional form. Its value at the center is zero, which
is not a color.

For the last restriction suppose $a\ne0$. Differentiating $JH_0$
and using homogeneity gives
\[
          (3f^2+aG^2)A+(2afG+3b G^2)B=-3U^2.
\]
With $z_0=3b/(2a)$ this implies
\[
         f+z_0 G\ \mid\ (3z_0^2+a)G^2 A+3U^2.
\]
Here G is nonconstant, since otherwise $r=d$ and the formula for
$\deg A$ would give $2d+2j-p-1<0$. Thus the dividend is nonzero
by coprimality. Since $2w<d$ by $5d+2j<2p$, its first term must
have degree at least d. Substitution yields $4r\le5d+2j-p-1$.

## Checks and limits

Run `python3 -B rigidity.py`. It verifies polynomial divisions and
the differentiated identity at every prime in the range and tests
the exceptional family at each admissible prime. For the sharp
non-equilateral example take $p=13$, $j=1$, $J=X-9$, $a=4$, $b=0$,
\[
       f=4X^4+12X^3+7X^2+10X,\qquad G=11X^2+10X+7.
\]
The twelve other points take the three colors. Assign the last
point a different projective value from its image, so $\beta=1$.
The minimal reduced degree is 5 by uniqueness of the projective
ratio in degree at most 5, and $r=2$. For a control with $a=0$
outside the pure family the script takes $J=X-2$, $b=-1$ and
the pair with ascending coefficients $(5,9,8,6,9)$ and $(6,11,1,2)$.
These constraints reduce the possibilities for a large gap. They
alone do not give a uniform bound crossing $11/27$.
