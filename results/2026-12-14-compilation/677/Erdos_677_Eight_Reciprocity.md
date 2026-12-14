# Erdős #677: a reciprocity obstruction for two full-degree length-eight ratios

**Theorem (computer-assisted).** Let \(P(n)=\prod_{i=1}^8(n+i)\) and \(M(n)=\operatorname{lcm}_{1\le i\le8}(n+i)\). For integers \(n\ge0,\ m\ge n+8\), if \(M(n)=M(m)\), then
\[
                P(m)/P(n)\notin\{21/5,15\}.
\]

This excludes both classes **at all heights**, without assuming abc, a bound for integral points, or another collision. It is not a resolution of all of length eight or of #677. The eighth roots of both ratios have degree eight (a valuation equal to \(1\), at 3, suffices). The decisive test is a sum over places; no one-prime obstruction is claimed.

The numerical certificate is the list `DATA` in **verify_677_eight_reciprocity.py**. Run `python -B verify_677_eight_reciprocity.py` with Python 3.10+ and SymPy, with assertions enabled. All tests use integer or rational arithmetic, including in the two-dimensional quadratic algebras. The proof below describes every check independently of the search for that list.

## 1. The quotient and the real place

Set \(r=b/a\) in lowest terms, \(X=2n+9,\ Y=2m+9\), and
\[
 U=(X^2-1)/8=(n+4)(n+5)/2,\qquad V=(Y^2-1)/8,\qquad F(t)=t(t-1)(t-3)(t-6).
\]
Pairing opposite terms gives \(P(n)=16F(U)\), so the equations are
\[
          aF(V)=bF(U),\qquad 8U+1=X^2,\qquad 8V+1=Y^2. \tag{1}
\]
For clarity, the product-defect reduction gives exactly thirteen formal candidates at length eight. At a prime \(p\), \(v_p(P(n)/M(n))\) is the sum, over powers \(q=p^j\), of the excess number of multiples of \(q\) over one or zero if none. Powers \(q\ge8\) contribute nothing and the counts at 2 and 4 are constant. The independent variations of the counts at 3, 5 and 7 are exactly one each (each extreme can be chosen independently by the Chinese remainder theorem). Thus the candidates greater than one are
\[
 \{3,5,7,15,21,35,105,5/3,7/3,7/5,15/7,21/5,35/3\}.
\]
This lists defect possibilities, not assertions of common LCM. None is a perfect-power ratio with exponent dividing eight. The earlier exact-power test therefore excluded none of these thirteen. The present two exclusions leave eleven, including six for which even the full equal-LCM condition occurs with **overlapping** blocks: \((n,m)=(1,2),(3,4),(5,6),(6,7),(11,12),(19,20)\) give respectively \(5,3,7/3,15/7,5/3,7/5\). These examples are not disjoint and are not counterexamples.

A useful feature of the quotient in \(U,V\) is the grid \(\{0,1,3,6\}^2\). A line through two grid points generally has only a **quadratic** residual intersection with the quotient. This makes tame residues of many quaternion symbols easy to certify. The square conditions in (1) make some further residues trivial.

Each row of the line dictionary is indexed by a nonnegative integer \(i\) and specifies \(L_i=A_iU+B_iV+C_i\). Negative indices \(-1,-2,-3,-5,-7\) mean the constants \(-1,2,3,5,7\), respectively. The list of triples \((i,j,w)\) specifies six Brauer classes \(\mathcal B_0,\ldots,\mathcal B_5\): include the quaternion \((L_i,L_j)\) in the sum for \(\mathcal B_h\) exactly when bit \(h\) of \(w\) is 1. At a local point off the lines, let \(B_p\in\{0,\ldots,63\}\) be the six-bit encoding of their Hilbert symbols (split = 0, nonsplit = 1); addition of vectors is XOR. For a rational point off the lines, Hilbert reciprocity gives
\[
                 B_\infty=\bigoplus_{p<\infty} B_p. \tag{2}
\]

For \(U,V>6\) write \(\rho=r^{1/4}<2\). Then \(\rho(U-6)<V<\rho U+6\). Hence for \(n<50\) one has \(V<3000\), so \(m\le100\); direct checking finds no disjoint pair even for the product equation. Otherwise \(U>1000\), and the ratio \(V/U\) lies in \([1.41,1.45]\) or \([1.95,1.99]\), respectively, by comparing fourth powers. The four corners of this interval times \(0\le1/U\le1/1000\) give the same strict sign for each \(L_i/U\). Thus all selected line forms are nonzero, and evaluating signs gives respectively **27** and **61** at infinity.

## 2. Why primes above seven contribute zero

Use the affine integral model in \(X,Y\) of (1) over \(\mathbb Z[1/210]\), eliminating \(U,V\). We show that every selected Brauer class extends to its smooth locus over this base and that every relevant integral section lands there. Prime-to-characteristic Brauer purity suffices; see [Colliot-Thélène and Skorobogatov, The Brauer–Grothendieck Group, Theorem 3.7.2 and Corollary 3.7.3](https://wwwf.imperial.ac.uk/~anskor/brauer.pdf#page=94).

### 2.1. Smoothness along integral sections

Put
\[
 D(t)=(4096t-11025)(16t^3+567t^2-3402t-18225),\quad
 R=\operatorname{Res}_t(D(t),a^4 D(rt)).
\]
Direct polynomial division verifies \((8z+1)F'(z)^2\mid D(F(z))\) over \(\mathbb Z[1/2]\) (the leading coefficient of the divisor is a power of two). The absolute resultant after removing factors \(2,3,5,7\) is squarefree, with prime factors:

* \(21/5:\ 159403,\ 199457,\ 229781,\ 352739,\ 128328220597\).
* \(15:\ 13,\ 97,\ 137,\ 181,\ 1249,\ 521753,\ 2648123,\ 33024620843\).

In particular the resultant is nonzero. The generic curve is smooth: a singular point would have \(XF'(U)=YF'(V)=0\), giving a common root of the two polynomials. Its degree-eight projective closure is smooth at infinity by the distinct roots of the leading binary form \(aY^8-bX^8\), hence geometrically integral by Bézout. The model over the indicated ring is integral by primitivity; its smooth locus is regular. If an integral point reduced to a singular point at \(p>7\), then \(p\mid XF'(U)\) and \(p\mid YF'(V)\), hence \(p^2\mid D(F(U)),D(F(V))\). By the integral resultant identity \(p^2\mid R\), impossible.

### 2.2. Vertical divisors

Every selected line is primitive, and no component of a fibre at \(p>7\) is contained in its zero set. Indeed the projection to \(U,V\) is finite, so the image of a curve component still has dimension one. A vertical or horizontal line cannot be a component of \(F(V)=rF(U)\). For a line of nonzero slope, shift both variables by \(5/2\) to remove the cubic coefficient of \(F\). Comparing cubic coefficients forces the intercept in the shifted coordinates to vanish. Comparing constants now gives \(r=1\) modulo \(p\), since \(F(5/2)=105/16\) is nonzero there. But \(p\nmid ab(b-a)\) for either ratio. Thus all the entries of the symbols are units at the generic points of the vertical divisors. This argument does not require the special fibre to be irreducible.

### 2.3. Horizontal divisors

For a rational grid or other rational intersection point \((u,v)\), use \(\delta=U-u\) on the quartic, checking \(F'(v)\ne0\). If \(L_i=c_i\delta^{e_i}+\cdots\), the residue of a quaternion \((L_i,L_j)\) modulo squares is
\[
                 (-1)^{e_ie_j} c_i^{e_j} c_j^{e_i}.
\]
The verifier multiplies these residues for each of the six sums. For a line \(A U+B V+C=0\) through the point with \(B\ne0\), put \(m=-A/B\). The first nonzero coefficient \(c\delta^e\) in
\(F(v+m\delta)-rF(u+\delta)\) gives \(e_i=e,\ c_i=-Bc/F'(v)\), by the divided-difference identity. For \(B=0\) the coefficient is simply \(A\), of order one.

Factoring all line restrictions over \(\mathbb Q\) gives 21 distinct rational intersection points for each certificate, and respectively 13 and 16 irreducible quadratic factors. The quadratic factors are simple and no such point is shared by two distinct lines, as checked by substitution. At such a point only the single vanishing form has order one, so the residue is just the product of the corresponding partner forms. For every intersection point with field \(K\), and each of the six classes, the resulting residue \(z\) satisfies
\[
    z,\quad z(8u+1),\quad z(8v+1),\quad z(8u+1)(8v+1)
        \quad\text{includes a square in }K.
\]
Both extra factors are checked nonzero. In particular the residue becomes a square at every point of the lift (1), which is étale here: both \(X,Y\) have nonzero residues, so adjoining these square roots does not change the order of a parameter. The leading coefficients map to the extension residue field, where \(8u+1\) and \(8v+1\) are squares. Consequently the displayed residue calculation on the quartic gives the trivial residue for each lifted class, with no implicit choice of a rational square-root branch. In a quadratic field \(K=\mathbb Q(\sqrt d)\), a nonrational \(w=c+e\sqrt d\) is a square precisely when its norm is a rational square \(s^2\) and at least one of \((c+s)/2,(c-s)/2\) is a rational square. This follows by expanding \((x+y\sqrt d)^2\); for rational \(w\) test \(w\) or \(w/d\) in \(\mathbb Q\).

This exhausts all horizontal divisors where any entry can fail to be a unit; infinity is not in the affine model. Sections through the regular locus therefore evaluate the classes in \(\mathrm{Br}(\mathbb Z_p)=0\) for every \(p>7\), by purity and the vanishing of the Brauer group of the finite residue field.

## 3. Exhaustive small-prime calculation

The remaining check covers whole \(p\)-adic balls, including arbitrary proximity to the selected lines. Here are the details, so the distinction between exhaustive local bounds and sampled evaluations is explicit.

For \(p=3,5,7\) put \(d_p(n)=\max(0,\#\{1\le i\le8:p\mid n+i\}-1)\). Because \(p^2>8\), counting excess multiples gives \(v_p(P(n)/M(n))=d_p(n)\). Start with all residue pairs modulo \(p\) for \(n,m\) satisfying \(d_p(m)-d_p(n)=v_p(r)\), and map these to \(U,V\). At 2 start with all four residue pairs for \(U,V\). These are necessary conditions only; supersets suffice.

A box \(U\equiv x,V\equiv y\bmod p^e\) is discarded if the equation fails modulo \(p^e\), or if in its Taylor expansion in \(U=x+p^es,V=y+p^et\) the nonzero constant has strictly smaller valuation than every nonconstant coefficient. At odd primes an impossible square class of \(8x+1\) or \(8y+1\) already fixed modulo \(p^e\) also discards the box.

Write \(K=3\) at 2 and \(K=1\) at odd primes. A line has fixed square class if \(v_p(L_i(x,y))\le e-K\), since \(1+p^K\mathbb Z_p\) consists of squares. If only one line is uncertain, allow every square class for it, using the result if the output vector is constant. If several are uncertain, try a common rational zero \((u,v)\) of the uncertain lines inside the box from the checked intersection list. For a nonvertical uncertain line, use \(m,\delta,c,e_i\) from §2.3. The exact identity is
\[
 L_i=-B\frac{F(v+m\delta)-rF(u+\delta)}
                  {F[V,v+m\delta]},\qquad
 F[t,s]=\frac{F(t)-F(s)}{t-s}
\]
with the polynomial divided difference. The check \(e+\min(0,v_p(m))\ge v_p(F'(v))+K\) makes the denominator equal to \(F'(v)\) times a square unit: both arguments are that close to \(v\), and \(v\in\mathbb Z_p\). Every higher coefficient \(c_j\) of the numerator must satisfy
\(v_p(c_j)+(j-e_i)e\ge v_p(c)+K\).
Then \(L_i\) has the class of \(c_i\delta^{e_i}\). Vertical lines give this directly. Here \(\delta\ne0\): otherwise the nonzero divided difference forces equality with the selected zero, or a vertical form vanishes, contrary to §1. Try **one common** square class of \(\delta\) for all these lines, including all possibilities. The representatives used are \(1,3,5,7,2,6,10,14\) at 2, and \(1,p,g,pg\) for \(g=2,2,3\) respectively at \(3,5,7\).

Any undecided box splits into all \(p^2\) children. The program fails on reaching a depth greater than 26; it in fact finishes at a maximum depth of 15. It uses the standard Hilbert symbol formulas. For \(x=p^\alpha u,y=p^\beta v\) with units \(u,v\), the nonsplit bit at odd \(p\) is
\(\alpha\beta(p-1)/2+\beta\ell(u)+\alpha\ell(v)\pmod2\), where \((-1)^{\ell(u)}\) is the Legendre symbol. At 2 it is
\((u-1)(v-1)/4+\alpha(v^2-1)/8+\beta(u^2-1)/8\pmod2\).

## 4. Certificate output

Each list contains all necessary possibilities, not necessarily only realized ones.

| Ratio | Place | Vectors |
|---|---|---|
| \(21/5\) | 2 | 0, 1, 3, 7, 8, 11, 18, 23, 24, 27, 29, 34, 36, 37, 38, 41, 42, 45, 49, 50, 55, 56, 57, 58, 62 |
| | 3 | 63 |
| | 5 | 21, 30 |
| | 7 | 5, 29 |
| | real | **27** |
| \(15\) | 2 | 7, 10, 11, 13, 15, 16, 17, 21, 32, 33, 37, 38, 44, 47, 53, 58, 59, 63 |
| | 3 | 55 |
| | 5 | 28, 31 |
| | 7 | 33, 39, 49 |
| | real | **61** |

For the first ratio, (2) would force the 2-adic vector to belong to \(\{39,44,52,63\}\) [computed by XOR against the three odd-prime rows]; for the second ratio the corresponding requirement is \(\{36,39,49,50,52,55\}\). In each case the intersection with the listed 2-adic set is empty. This contradicts (2) and proves the theorem.

**Context.** [Julsgaard, *Erdős's least common multiple problem for block lengths five and six*](https://aixiv.online/abs/2612.03214), December 2026, reports the disjoint equal-length conjecture through six and a large finite exclusion at seven. Its product-defect reduction is the starting point here. This note concerns two different fixed ratios at eight; it makes no claim to priority or independent peer review.

## Appendix: all thirteen ratios up to a large, finite start bound

The standalone Python verifier **verify_677_eight_height.py** checks all thirteen ratios, including those not covered by the theorem, for smaller start (n<10^{1200}) (with no independent bound on (m)). This search used neither a finite list of prime factors of the block nor the Brauer obstruction.

Let (G(T)=prod_{j=1,3,5,7}(1-j^2/T^2)^{1/8}), and write (alpha=r^{1/8}<2). The equation for centered coordinates (X=2n+9,Y=2m+9) says (YG(Y)=alpha XG(X)). As (G) increases, (Y<alpha X). For (Xge16),
[
0<alpha X-Ylealpha X(1-G(X))
le rac{21}{X(1-49/X^2)}<rac{26}{X}.
]
The second bound uses (1-e^{-t}le t), (-log(1-u)le u/(1-u)), and (sum_{j=1,3,5,7}j^2=84). Directly check (X<16) using (X+16le Y<2X).

In the computer test take (R/S=lfloor Salpha
floor/S), with (S) chosen so (X^2/S<1/64) throughout the search. Thus (lvert (R/S)X-Y
vert Xle27). For each dyadic window (Lle X<2L), choose the last continued-fraction convergent (p/q) of (R/S) with (qle L), check (lvert pS-qR
vert Lle S), and put (z=pX-qY), (E=pS-qR). Any solution must satisfy
[
 left|EX-zS
ight|le leftlfloor 27qS/L
ight
floor,qquad
 Xequiv p^{-1}zpmod q .
]
The first inequality at the window endpoints bounds (z), then for each (z) it cuts the window down to one integer interval. The inverse of (p) is read from the convergent determinant (the (q=1) test is vacuous). The exceptional progression (z=0) has (X=qt,Y=pt) with (t) integral. Substituting in the equation for (prod_{j}(T^2-j^2)) gives (t^2mid 11025(b-a)) from the constant term, so this progression is bounded directly. Exact product comparison follows a necessary check modulo 65,537. There are no floating-point steps; the bound above is finite, not an effective height ceiling for the still-open ratios.

All thirteen runs passed: 701,090 surviving pairs tested modulo 65,537, 10 checked by exact multiplication, no disjoint pair. Reproduce with `python -B verify_677_eight_height.py 1200`.

```text
7/5 sieved=53830 exact=0 PASS
5/3 sieved=53984 exact=0 PASS
15/7 sieved=54245 exact=3 PASS
7/3 sieved=53693 exact=1 PASS
3/1 sieved=53827 exact=0 PASS
21/5 sieved=54050 exact=0 PASS
5/1 sieved=53605 exact=1 PASS
7/1 sieved=54025 exact=0 PASS
35/3 sieved=54287 exact=2 PASS
15/1 sieved=53934 exact=1 PASS
21/1 sieved=53830 exact=0 PASS
35/1 sieved=53987 exact=1 PASS
105/1 sieved=53793 exact=1 PASS
```
