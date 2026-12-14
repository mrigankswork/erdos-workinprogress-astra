# Length seven: an exact limit on the monomial abc route

**Scope.** This is an optimization for a *specific* way of deriving high-quality abc triples from a hypothetical Erdős #677 collision. It is not a proof of nonexistence. It only limits the exponent obtained by charging one full cross-grid factor for every nonzero valuation and using the ordinary size bound on the remaining difference. A further factorization, a smaller radical, or a different map is not ruled out.

Let \(F(T)=\prod_{i=-3}^3(T+i)\), \(F(Y)=rF(X)\), with \(r=b/a>1\) one of the 22 length-seven ratios, and let \(\alpha=r^{1/7}\). Write \(X=n+4,\ Y=m+4\). Then \(\alpha\) has degree 7, and \(Y/X\to\alpha\) on the positive branch at infinity. The input on grid factors is [Julsgaard, Proposition 10.2](https://aixiv.online/pdf/2612.03214#page=23). The exponent optimization below is distinct from his Theorem 10.6 on approximation to an irrational value.

## 1. Normalization and score

Consider any rational monomial in the fourteen entries, i.e. a nonzero rational coefficient times a product with arbitrary integer exponents, tending to 1 on this branch and not identically 1. It can be written
\[
 f=\prod_i(X+i)^{u_i}\prod_j(Y+j)^{-v_j},\qquad
 \sum_i u_i=\sum_j v_j=0.
\]
Indeed in the original expression the sums agree and equal \(s\), and the coefficient must be \(\alpha^s\). Thus \(7\mid s\), and multiplying by \((F(Y)/(rF(X)))^{s/7}=1\) normalizes both sums.

Let \(t\) be the least positive integer with \(\sum_i u_i i^t\) or \(\sum_i v_i i^t\) nonzero. The Vandermonde determinant gives \(t\le6\). Expanding \(\log f\) shows \(|1-f|\asymp X^{-t}\): the coefficient of \(X^{-t}\) equals \((-1)^{t+1}(\sum u_i i^t-\alpha^{-t}\sum v_i i^t)/t\) and cannot vanish because \(\alpha^t\) is irrational.

Set
\[
 D=\tfrac12\sum_{i,j}|u_i-v_j|,\quad S=\#\{(i,j):u_i\ne v_j\},\quad
 \sigma=(7t-S)/D.
\]
Writing \(f=U/V\) in lowest terms, the asymptotic grid sizes give
\[
 \max(U,V)=X^{D/7+o(1)},\qquad
 \operatorname{rad}(UV)\le X^{S/7+o(1)},\qquad
 |U-V|=X^{D/7-t+o(1)}.
\]
In fact each entry factors into its seven pairwise coprime cell factors \(W_{ij}=X^{1/7+o(1)}\) up to bounded factors, since the omitted prime powers are bounded. The positive and negative exponent sums of \(u_i-v_j\) both equal \(D\). These are asymptotic estimates with fixed exponents at any sufficiently large hypothetical collision, not an assumption of infinitely many points. Charging \(\operatorname{rad}(|U-V|)\le|U-V|\) thus delivers the abc exponent \(1/(1-\sigma)\) at leading order when \(\sigma>0\).

**Claim.** The maximum of \(\sigma\) is \(4/35\), giving exponent \(35/31\). Equality holds only for
\[
 u=v=\pm(2,-5,2,2,2,-5,2),
\]
equivalently \(f=((Y^2-4)/(X^2-4))^7/r^2\) or its reciprocal.

## 2. Proof of the optimization

It suffices to treat \(S<7t\). Neither vector is zero: if one vanishes, the other has at least \(t+1\) nonzero entries by the Vandermonde determinant, giving \(S\ge7(t+1)\). Denote by \(m_u(x)\) the multiplicity of the value \(x\) in \(u\), and similarly for \(v\). Put \(E=49-S=\sum_x m_u(x)m_v(x)\). Since each nonzero vector has sum zero, its largest multiplicity is at most six, and \(E\le37\) by Cauchy–Schwarz. This excludes \(t=1\).

* **\(t=2\).** We need \(E>35\). Each vector must have multiplicity six, since \(E\le7\max m_u\) and likewise for \(v\). The sixfold value \(a\ne0\) has exceptional entry \(-6a\) necessarily at offset zero by the vanishing first moment. The two sixfold values must match, else \(E\le12\). Hence \(S=12,\ D=42|a|\), giving \(\sigma\le1/21\).

* **\(t=3\).** A sixfold value is impossible since the preceding pattern has second moment \(28a\ne0\). We need \(E>28\), so both largest multiplicities are five. To exceed 28 the remaining two entries must coincide in each vector and both value patterns must match: otherwise Cauchy–Schwarz bounds \(E\) by \(\sqrt{29\cdot27}<28\), or a mismatched value reduces it directly. For five entries \(a\) and two entries \(b\) one has \(b=-5a/2\). The two exceptional offsets are \(\pm d\) by the first moment, and \(28a+2d^2(b-a)=0\) gives \(d=2\). But this symmetric pattern also has third moment zero in each vector, contradicting \(t=3\).

* **\(t=4\).** We need \(E>21\), so each largest multiplicity is at least four. Fix such a repeated value \(a\) in one vector. It is nonzero by Vandermonde. Enlarge the exceptional offsets to three distinct offsets \(x,y,z\) if necessary. The deviations from \(a\) on these offsets integrate every polynomial of degree at most three against \(-a\) times counting measure on \(\{-3,\ldots,3\}\), by the four vanishing moments. Applying this to \((T-x)(T-y)(T-z)\) gives \(4(x+y+z)+xyz=0\). Among the 35 possible triples the solutions are precisely those containing both \(-2,2\), together with \(\{-1,0,1\},\{-3,0,3\}\). In the first case the deviations are \(-7a/2\) at each of \(\pm2\) and zero elsewhere by the first three moments and uniqueness. In the latter two cases the exceptional entries at \(\pm d,0\) are respectively \((1-14/d^2)a\) at both outer offsets and \((-6+28/d^2)a\) at zero, for \(d=1,3\). Their multiplicity patterns are \(4,2,1\) with sum of squared multiplicities 21. Hence both vectors cannot be of this latter kind. A mixed pairing with a \(5,2\) vector cannot exceed 21 equalities: the fourfold and fivefold values must match to exceed 21, and then neither other value equals \(-5a/2\). The only remaining case is two \(5,2\) patterns with identical repeated value, so \(u=v=c(2,-5,2,2,2,-5,2)\), \(c\) a nonzero integer. Here \(S=20,\ D=70|c|\), proving the bound and equality statement.

* **\(t=5\).** Every vector in the kernel of moments zero through four equals
\[
 (a,-5a+b,10a-5b,-10a+10b,5a-10b,-a+5b,-b),
\]
by the fifth-difference identity and dimension two. The sum of squared multiplicities is at most 13 for every nonzero vector. For a short exact check, each repetition of entries \(i,j\) forces \((a,b)\) proportional to the perpendicular of the difference of their coefficient pairs. The following checks all 21 pairs, including repetitions of slopes:
~~~python
from itertools import combinations
from collections import Counter
rows = [(1,0),(-5,1),(10,-5),(-10,10),(5,-10),(-1,5),(0,-1)]
for (u,v),(w,z) in combinations(rows,2):
    vals = Counter(x*(v-z) + y*(w-u) for x,y in rows)
    assert sum(n*n for n in vals.values()) <= 13
~~~
Without repetition the sum is seven. Thus \(E\le13\) by Cauchy–Schwarz, impossible since \(E>14\).

* **\(t=6\).** Both vectors are nonzero integer multiples of \((1,-6,15,-20,15,-6,1)\), so \(E\le13\) and \(S\ge36\). The triangle inequality gives \(D\ge(7/2)\sum_i|u_i|\ge224\), and \(\sigma\le6/224<4/35\).

This exhausts all possibilities. In particular the \(9/8\) numerical threshold in the companion note lies close to the leading-order limit \(35/31\) of this restricted abc method.
