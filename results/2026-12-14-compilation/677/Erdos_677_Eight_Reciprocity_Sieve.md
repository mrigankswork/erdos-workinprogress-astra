# Erdős #677: a uniform reciprocity sieve for every length-eight ratio

**Theorem (computer-assisted, no height restriction).** Set
\(M(t)=\operatorname{lcm}(t+1,\ldots,t+8)\),
\(P(t)=\prod_{i=1}^8(t+i)\), \(U(t)=(t+4)(t+5)/2\).
If \(m\ge n+8,\ n\ge0\) and \(M(m)=M(n)\), then the ordered pair
\((n,m)\bmod1680\) belongs to a set of at most **7,536** pairs.
The elementary product-defect restriction alone admits **1,103,360** pairs.
This is a sieve on residue classes, not an upper bound on the number of actual collisions, nor a demonstration that any collision exists.

The table gives the exact size of the explicitly computed *superset* for each
\(r=P(m)/P(n)\), as well as its projection onto \((U(n),U(m))\bmod8\).
A pair in the last column is a two-digit string; e.g. 63 denotes (6,3).
The counts use joint conditions, not products of the separate projections.

| Ratio | Defect-only classes | Joint upper bound | Modulo 8 pairs |
|---|---:|---:|---|
|7/5|46,080|256|44|
|5/3|113,664|608|00, 10, 11|
|15/7|18,432|416|27, 33, 36, 63, 72|
|7/3|39,936|144|16, 57|
|3|246,272|1,696|01, 11, 31, 42, 44, 57, 60, 63, 66, 77|
|21/5|18,432|0|none|
|5|284,160|1,536|52, 57, 63, 74, 75|
|7|99,840|448|16, 30, 66|
|35/3|18,432|192|63|
|15|113,664|0|none|
|21|39,936|320|31, 42, 66|
|35|46,080|1,344|31, 36, 44, 57|
|105|18,432|576|01, 42, 45|
|**Total**|**1,103,360**|**7,536**| |

For example, \(r=35/3\) forces
\(2n+9\equiv \pm7,\ 2m+9\equiv\pm5\bmod32\):
indeed \(8U(t)+1=(2t+9)^2\), so the congruences are equivalent
to \(U(n)\equiv6,\ U(m)\equiv3\bmod8\).
For \(r=7/5\), \(U(n)\equiv U(m)\equiv4\bmod8\), so each block's
highest power of 2 is exactly 8: the normalized product
\(F(U)=U(U-1)(U-3)(U-6)\) has 2-adic valuation 3 in this class and
\(P(t)=16 F(U(t))\), while \(v_2(P/M)=4\).
The ratios \(21/5\) and \(15\) had already been excluded by the earlier two-ratio certificate.
No further ratio was eliminated completely.

## Proof and reproducibility

The companion **verify_677_eight_reciprocity_sieve.py** is standalone (Python 3.10+, SymPy).
Use Python with assertions enabled:

```sh
python -B verify_677_eight_reciprocity_sieve.py
python -B verify_677_eight_reciprocity_sieve.py 35/3 7/5
```

The second invocation checks just two rows. The symbol lists, rather than any discovery heuristic, are embedded in DATA.

**Elementary reduction.** At prime \(p\), the product excess \(v_p(P/M)\) is the sum of
\(\max(0,\#\{\text{multiples of }q\}-1)\) over \(q=p^j\).
For eight terms, the only varying counts are at \(3,5,7\), each varying by one.
As \(r>1\), necessarily \(r=3^e5^f7^g\) with \(e,f,g\in\{-1,0,1\}\) and positive logarithm. The ratio is uniquely determined by the two start residues modulo 105.
At the three primes the numbers of ordered residue pairs with equal counts are
\(5,13,37\), respectively. Modulo \(1680=16\cdot3\cdot5\cdot7\), the number
with ratio greater than one is therefore \((1680^2-16^2\cdot5\cdot13\cdot37)/2=1,103,360\) by symmetry.

**Reciprocity.** Put \(X=2n+9,\ Y=2m+9,\ U=U(n),V=U(m)\), so
\(F(V)=rF(U)\), \(X^2=8U+1,\ Y^2=8V+1\).
Write \(r=b/a\) in lowest terms. Each nonnegative index names an integral primitive linear
form \(L_i=A_i U+B_i V+C_i\). Negative indices name the constants
\((-1,2,3,5,7)\) at \((-1,-2,-3,-5,-7)\).
For each triple \((i,j,w)\), add the quaternion \((L_i,L_j)\) to each component whose bit in \(w\) is set. All arithmetic on evaluation vectors of local Hilbert symbols (nonsplit = 1) is bitwise XOR. Hilbert reciprocity at any rational point off these lines requires the real vector to equal the XOR of the finite ones.

To see these forms do not vanish on the required branch, use \(\rho=r^{1/4}\).
For \(U,V>6\), \(\rho(U-6)<V<\rho U+6\). The checker encloses
\(\rho\) between consecutive multiples of \(10^{-10}\) by integer fourth roots.
For sufficiently large \(n\), the resulting rectangle for \((V/U,1/U)\) has all
four corners strictly on the same side of each chosen line after division by \(U\).
The finitely many smaller \(n\) are checked directly: the program verifies
\(aF(U(4n+100))>bF(U(n))\) and uses binary search in the strictly increasing function
\(m\mapsto aF(U(m))\) for \(m\ge n+8\).

**Primes outside the explicit list.** Work over \(\mathbb Z[1/\prod_{p\in S}p]\) with
\(S=\{2,3,5,7\}\) and add 13 for \(r=7,105\), 17 for \(r=35\), 31 for \(r=7/5\).
For
\[
 D(t)=(4096t-11025)(16t^3+567t^2-3402t-18225)
\]
the checker verifies \((8z+1)F'(z)^2\mid D(F(z))\) and that
\(\operatorname{Res}_t(D(t),a^4D(rt))\) is nonzero and squarefree outside \(S\).
A section reducing to a singular affine point would satisfy
\(p\mid XF'(U),YF'(V)\), hence \(p^2\mid D(F(U)),D(F(V))\), contradicting the
integral resultant identity. In characteristic zero the corresponding curve in \(X,Y\) is smooth, also at infinity by its leading form \(aY^8-bX^8\), and geometrically integral by Bézout. Its primitive model's relative smooth locus is regular.

No vertical component lies in a selected line. Its finite projection to
\(U,V\) would have dimension one. A projected line cannot be horizontal or vertical by the equation.
For a nonzero slope, center both coordinates at \(5/2\) to remove the cubic term.
Comparison of cubic coefficients forces zero centered intercept; comparison of constants forces \(r=1\) since \(F(5/2)=105/16\ne0\bmod p\). The checker verifies that every prime dividing \(ab(b-a)\) is in \(S\).

For horizontal divisors the checker factors each line restriction. At rational points \((u,v)\) it verifies \(F'(v)\ne0\) and uses local parameter \(\delta=U-u\).
For \(L_i=c_i\delta^{h_i}+\cdots\), the tame residue of \((L_i,L_j)\) modulo squares is
\((-1)^{h_i h_j}c_i^{h_j}c_j^{h_i}\). On a nonvertical line let \(m_i=-A_i/B_i\).
The first nonzero coefficient \(c\,\delta^h\) of \(F(v+m_i\delta)-rF(u+\delta)\) gives
\(h_i=h,\ c_i=-B_ic/F'(v)\); a vertical form has leading term \(A_i\delta\).
Any nonrational factors are checked simple quadratic, at points on exactly one selected line, so its residue is the product of the partner values. In each residue field, every resulting product \(z\) is checked to become square after multiplication by one of \(1,8u+1,8v+1,(8u+1)(8v+1)\). The two latter square-root arguments are nonzero, making the lift étale here and killing the residue. In \(\mathbb Q(\sqrt d)\), a nonrational \(w=c+e\sqrt d\) is square exactly when its norm is \(s^2\in\mathbb Q^2\) and one of \((c\pm s)/2\) is a rational square; this follows by expanding the square. For rational \(w\), test \(w\) or \(w/d\) in \(\mathbb Q\).

By [prime-to-characteristic Brauer purity, Colliot-Thélène and Skorobogatov, Theorem 3.7.2](https://wwwf.imperial.ac.uk/~anskor/brauer.pdf#page=94), the classes extend over the relative smooth locus, hence evaluate in \(\mathrm{Br}(\mathbb Z_p)=0\) at these sections. Only the places in \(S\) and the real place are left.

**Local covering at \(p\in S\).** Start with all \((U,V)\bmod 2\), and at odd primes with the images of the start classes satisfying the excess condition. In a box \(U=x+p^e s,\ V=y+p^e t\), reject if the equation fails mod \(p^e\), if the constant term has valuation strictly less than every nonconstant Taylor coefficient, or if a fixed odd-prime square class for \(8U+1\) or \(8V+1\) is impossible. Otherwise, for \(K=3\) at 2 and 1 elsewhere, any line value with \(v_p(L_i(x,y))\le e-K\) has fixed square class. For one uncertain form test all square classes and use the output if constant.

For several uncertain forms the code tests whether they meet at a common rational point \((u,v)\) in the box. The exact identity for a nonvertical uncertain line is
\[
  L_i=-B_i\frac{F(v+m_i\delta)-rF(u+\delta)}{F[V,v+m_i\delta]},
  \qquad F[z,w]=\frac{F(z)-F(w)}{z-w}
\]
where the denominator is the polynomial divided difference. It verifies
\(e+\min(0,v_p(m_i))\ge v_p(F'(v))+K\), so the denominator divided by \(F'(v)\) is a square unit. For each higher numerator coefficient \(c_j\) it verifies \(v_p(c_j)+(j-h)e\ge v_p(c)+K\), making the leading term correct up to a square unit. Vertical forms already have the exact leading expression. Thus all uncertain lines can be tested using a single common square class for \(\delta\), which cannot be zero here because a selected line would vanish. The standard Hilbert formulas for \(p^\alpha u,p^\beta v\), with \(u,v\) units, give the odd-prime bit
\(\alpha\beta(p-1)/2+\beta\ell(u)+\alpha\ell(v)\) modulo two, where \((-1)^{\ell(u)}=(u/p)\); at two the bit is \((u-1)(v-1)/4+\alpha(v^2-1)/8+\beta(u^2-1)/8\) modulo two.

Unresolved boxes subdivide into all \(p^2\) children. The verifier fails rather than skips a box exceeding depth 26. Every accepted box is refined at least to depth 3 at 2, and to depth 1 at odd primes, so each possible evaluation vector carries its set of residue pairs \((U,V)\bmod 8\) at 2 and \((U,V)\bmod p\) otherwise.

**Joint count.** Retain only tuples of vectors satisfying reciprocity. For each such tuple, pull the first four sets of pairs back to residues of \(n,m\) modulo \(16,3,5,7\), respectively, still enforcing the elementary excesses. Here \(U(n+16)\equiv U(n)\bmod8\). The Cartesian product of these sets is the corresponding set modulo 1680 by CRT. Take the union over compatible tuples *before* counting, to avoid double counting. Any extra place in \(S\) is used to enforce reciprocity but is not counted in the modulus. Different ratios have disjoint pairs by the elementary reduction, so the table sums give the stated bound. The construction proves a necessary condition, not sufficiency.

**Context.** [Julsgaard's preprint](https://aixiv.online/abs/2612.03214) reports a complete treatment through length six, not length eight. This draft does not claim independent peer review or literature priority.

