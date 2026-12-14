# Length seven: a sharp limit for every rational transformation of the symmetric quotient

**Result and scope.** This is a barrier theorem, not an exclusion of the first collision. For each of the 22 ratios arising at length seven in Erdős #677, put
\[
 F(X)=X(X^2-1)(X^2-4)(X^2-9),\quad C:\ F(Y)=rF(X),
 \qquad t=\frac{Y^2-4}{X^2-4}.
\]
Use the smooth projective model of \(C\). A cusp means a point at infinity. For a nonconstant \(f:C\to\mathbf P^1\), put
\[
 \sigma(f)=1-\frac{S(f)}{\deg f},\qquad
 S(f)=\#\bigl(f^{-1}\{0,1,\infty\}\setminus\{\text{cusps}\}\bigr)
\]
counting distinct geometric points.

**Theorem.** For every nonconstant \(\Phi\in\mathbf Q(T)\), at all 22 ratios,
\[
 \sigma(\Phi(t))\le \frac4{35}.
\]
Equality holds precisely for \(t^7/r^2\) up to permuting the three target marks \(0,1,\infty\).

This treats arbitrary rational postcomposition, not just powers or monomials. The charge for each noncuspidal geometric point is one, so the maximum abc quality obtainable by this bookkeeping is \(35/31\). Indeed the pullback height is \((\deg f/7+o(1))\log X\) at a large integral point on the positive branch, and charging the reduced noncuspidal divisor gives a log radical bound of \((S(f)/7+o(1))\log X\). These are the usual height comparisons on a curve: compare either divisor with the line section of degree seven by taking multiples and rounding the degree ratio on either side; positive-degree differences are ample and have heights bounded below. At all but finitely many primes an integral point cannot reduce to the cusp divisor, and a prime dividing the primitive abc triple gives at least one copy of its log in the local height of the remaining reduced divisor. The theorem does not bound the actual quality if there are additional arithmetic savings. In particular, other maps on \(C\) and sharper bounds on the radical are not ruled out.

## 1. Two branch orbits

The background on these curves and on \(t\) is [Julsgaard, §10](https://aixiv.online/pdf/2612.03214#page=22). The ratios are \(r=2^a3^b5^c>1\), with \(|a|\le2,\ |b|,|c|\le1\). The quotient \(D=C/\langle(X,Y)\mapsto(-X,-Y)\rangle\) has genus six. The double cover is branched only at the seven cusps and the origin. The function \(t\) has degree ten on \(C\) (four common simple zeros of its quadratic forms) and degree five on \(D\). The seven cusp values are the roots of \(P(T)=T^7-r^2\). They are distinct and conjugate, and each cusp on \(D\) has index two: writing \(z=X^2-4\), the identity
\[
 F(X)^2=z^7\left(1-42z^{-2}-44z^{-3}+465z^{-4}+900z^{-5}\right)
\]
shows \(t^7-r^2=42r^2(t^{-2}-1)z^{-2}+O(z^{-3})\) at the cusps, where \(1/z\) is a uniformizer on \(D\).

In the following formulas the first argument \(T\) represents \(t\). Define
\[
 B=(T^7-r^2)z^5-42(T^5-r^2)z^3-44(T^4-r^2)z^2
       +465(T^3-r^2)z+900(T^2-r^2).
\]
The functions \(z,t\) generate the field of \(D\): they determine \(X^2,Y^2\) and \(Y/X\) by the original equation. They satisfy \(B(t,z)=0\). The discriminant in \(z\) is
\[
 -1555200r^4T^4(r^2-T^7)(T-1)^4(3T+5)^2(5T+3)^2 Q(T).
\]
This defines \(Q\) up to a scalar if primitive normalization is used. The accompanying exact verifier checks that \(Q\) is irreducible of degree thirteen at each ratio. Its roots have simple discriminant zero and the leading coefficient in \(z\) is nonzero there, so each gives simple ramification. For example, the discriminant of the local power basis has valuation one, so its index in the integral closure is a unit and the extension ramifies. The resulting \(7+13=20\) simple ramification points exhaust Riemann–Hurwitz on \(D\).

## 2. The potential improvements are nearly Belyi

Write \(m=\deg\Phi\), \(A=\Phi^{-1}\{0,1,\infty\}\) and \(h=\#A-m-2\ge0\). By Riemann–Hurwitz \(h\) is the total ramification away from the three marked fibers. Let \(I,J,K\) indicate respectively whether \(A\) contains the roots of \(P\), the roots of \(Q\), or the point \(1\). Each root orbit belongs wholly to one marked fiber if it belongs to \(A\) at all. Counting first on \(D\), removing the seven cusps if present, and then lifting to \(C\) (the origin has \(t=1\)) gives
\[
 S(\Phi(t))=10\#A-28I-26J-K,\qquad
 \sigma(\Phi(t))=\frac{28I+26J+K-20-10h}{10m}.
\]

If \(I=0\), a positive score requires \(J=1\), hence \(m\ge13\), and the score is strictly below \(4/35\). If \(I=1,J=0\), a score at least \(4/35\) requires \(h=0,m=7\). One fiber then consists of the seven simple roots of \(P\); the other two each consist of a single point. Thus the homogenization of \(P\) is a sum of two scalar multiples of seventh powers of independent linear forms. Its binary Hessian is proportional to the fifth power of their product, while directly it is proportional to \(T^5 U^5\) in coordinates \([T:U]\). The two points are therefore \(0,\infty\), giving exactly the equality case.

Suppose \(I=J=1\). If \(h\ge2\), a positive score needs \(h\le3\) and \(m\ge20-2-h\); the displayed formula gives strictly less than \(4/35\). The only cases left for a score at least \(4/35\) are
\[
 h=0,\quad m\le30,\qquad\text{or}\qquad h=1,\quad m\le21.
\]

## 3. Excluding \(h=0\)

A rational map of degree \(m\) branched only above \(0,1,\infty\) has potentially good reduction at every prime \(\ell>m\), by Beckmann's theorem (see [Sijsling–Voight, Theorem 5.1](https://www.numdam.org/item/10.5802/pmb.5.pdf#page=35)); the monodromy group is a subgroup of \(S_m\). In good coordinates the marked preimages have distinct reductions: the reduced map is separable and tame, so its three fibers have at least \(m+2\) distinct points by Riemann–Hurwitz, and these are reductions of the original \(m+2\) points by factoring the three homogeneous fiber polynomials. Consequently all cross-ratios of four such points are units, in any coordinates.

The verifier checks that the primitive \(Q\) has a discriminant divisible by some prime \(\ell>30\) and both leading coefficients are units there (using primitive polynomials). Its two colliding roots, together with two roots of \(P\) having distinct reductions outside the collision, give a cross-ratio of positive valuation. Here \(P\) is separable modulo \(\ell\) because \(r\) is a unit and \(\ell>30\). This is impossible.

## 4. Excluding \(h=1\) by logarithmic derivatives

Now \(\#A=m+3\), so there are at most four marked preimages besides the twenty prescribed roots. Choose homogeneous fiber polynomials \(U,V,W\) in linear relation, with \(U\) containing \(Q\), and \(V\) containing \(P\) if \(U\) does not. Each has degree \(m\), with pairwise disjoint supports. The exponent of \(Q\) is one. In \(U/V\) the part supported on the twenty roots is \(Q/P^i\), where \(i\in\{1,2,3\}\) if these orbits lie in different fibers, and \(i=-1\) if they lie in the same one.

Let \(c\) count the points of \(W\), and \(d\) the additional points of \(UV\). Then \(c+d=m-17\le4\), and \(d\ge1\): without extras the two fibers cannot have equal positive degree. Some point \(w\) of \(W\) has multiplicity \(k\ge\lceil m/c\rceil\). Thus \(1\le d\le3\) and \(k\ge 2d+2\) (use \(m\ge19,\ c\le4-d\)).

Choose any projective coordinate in which all these points are finite. Give the roots \(a\) of \(Q\) weight \(\lambda_a=1\) and the roots of \(P\) weight \(\lambda_a=-i\). Define
\[
 s_j(x)=\sum_a\lambda_a (x-a)^{-j}\quad(j\ge0),\qquad
 D_d(x)=\det(s_{u+v}(x))_{0\le u,v\le d}.
\]
At \(x=w\), \(U/V\) takes a nonzero finite value with contact order \(k\); its logarithmic derivative therefore vanishes to order \(k-1\). Expanding the logarithmic derivative in partial fractions, the moments \(s_j(w)\), \(1\le j\le k-1\), are canceled by the corresponding moments of the \(d\) extra points with their signed multiplicities. The same holds for \(j=0\) since the two degrees agree. Because \(s_j'=-j s_{j+1}\), the whole moment matrix agrees to first order at \(w\) with the negative of the extra-point matrix, using \(2d+1\le k-1\). The latter is a sum of \(d\) rank-one matrices, so \(D_d\) has at least a double zero there.

Let \(H=PQ\). Up to scalar \(H^{2d}D_d\) is a binary form of degree \(2d(19-d)\) with coordinate-independent zero multiplicities. Indeed Cauchy–Binet expresses it as a sum over \((d+1)\)-element subsets \(E\) of the twenty roots of
\[
 \left(\prod_{a\in E}\lambda_a\right)
 \left(\prod_{a<b\text{ in }E}(a-b)^2\right)
 \prod_{a\notin E}(x-a)^{2d}.
\]
In homogeneous brackets every root occurs with degree \(2d\) in every summand. The proposed \(w\) would be a repeated projective root, regardless of the chosen coordinate.

For all 22 ratios, the four weights \(i\) and the three sizes \(d\), the verifier checks that the binary form is squarefree modulo 1009 and thus in characteristic zero. For reproduction, generate \(S_j=H^j s_j\) by
\[
 S_0=13-7i,\quad S_1=Q'P-iP'Q,\qquad
 S_{j+1}=H'S_j-H S_j'/j\quad(j\ge1).
\]
Then the form is \(\det(S_{u+v})/H^{d(d-1)}\) up to scalar. Its dehomogenization has gcd one with its derivative and loses at most one degree, including the check at infinity. This contradiction finishes the proof.

**Reproduction.** Run `python verify_677_seven_postcomposition.py` with SymPy. It verifies the polynomial identities, irreducibility, the required large-prime divisibility without factoring large cofactors, and all 264 binary forms. These are fixed algebraic checks; no range of possible collision heights is scanned.
