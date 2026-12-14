# Length seven: an effective one-exception reduction

**Partial result.** For each of the 22 length-seven ratios there is an effectively computable threshold above which there is **at most one** positive integral point of the block-product equation. The threshold is not evaluated here. It may be far beyond Julsgaard's finite exclusion, and the single remaining point has no effective height bound from this method.

The proof uses the companion one-window lemma and [Julsgaard §10, Propositions 10.1 and 10.7(d)](https://aixiv.online/pdf/2612.03214#page=22), in particular the non-torsion of a difference of two cusps that he reports via finite certificates. It does not require an effective form of abc or of Vojta's conjecture. This is a research draft, not a verification of those external certificates.

Write \(F(X)=\prod_{i=-3}^3(X+i)\), \(C:F(Y)=r F(X)\), with \(r=b/a>1\) an admissible ratio. Use the smooth projective septic with cusps \(Q_i=[1:\rho_i:0]\), \(\rho_i^7=r\). Let \(Q_+\) be the one with real slope \(\rho>1\). At this cusp \(Y=\rho X+c/X+O(X^{-3})\), with \(c=2(\rho^{-1}-\rho)\ne0\). All positive points with \(Y>X\) and large \(X\) approach this cusp, where \(Y/X\) is strictly increasing with \(X\). All such local assertions have effective thresholds by polynomial substitution, or by isolating the finitely many critical points of the rational functions.

## 1. Two large points satisfy one of finitely many fixed auxiliary equations

Suppose \(P_i=(X_i,Y_i)\) are integral points with \(X_2>X_1\). By the one-window lemma, for \(X_1\) sufficiently large we have \(1\le\theta=\log X_2/\log X_1\le10^6\), allowing for the change from doubled to ordinary centers. Fix any rational \(v\in[1,10^6]\). Choose \(e\) sufficiently divisible and large and \(d=ve\). Take polynomial sections of bidegree \((d,e)\) in the two pairs of affine coordinates, with each \(Y\)-degree below seven. The space has dimension \((7d-14)(7e-14)\), and a nonzero section is not identically zero on \(C\times C\).

Using \(s=1/X_1,\ t=1/X_2\), expand \(s^d t^e G\) at each of the seven pairs \((Q_i,Q_i)\). Impose vanishing of the coefficients of \(s^j t^\ell\) for
\[
 j+v\ell<\tfrac{11}{10}(d+ve)=\tfrac{11}5 ve .
\]
The number of rational linear equations is at most
\[
 7\,\frac{(11ve/5)^2}{2v}+O_v(e)
 = 16.94\,de+O_v(e),
\]
strictly below the available dimension for sufficiently large \(e\). The coefficients at the cusps are conjugate and can be handled together in the degree-seven field. Choose any nonzero integral solution \(G\) by linear algebra. All remaining exponents satisfy \(j+\theta\ell>d+\theta e\) with a uniform positive margin when \(0.98v<\theta<1.02v\), since \(j+\theta\ell\ge0.98(j+v\ell)\). Thus \(|G(P_1,P_2)|<1\) for sufficiently large \(X_1\) in this interval by convergence with Cauchy bounds, effectively as in the one-window note. Hence \(G(P_1,P_2)=0\). Cover the compact interval by finitely many such neighborhoods with rational centers.

## 2. On a fixed correspondence only the fully aligned case survives

Decompose the zero sets of these nonzero sections on the product into their finitely many irreducible components over \(\mathbf Q\). Components of dimension zero and those with a constant projection have computably bounded smaller height. If a curve component is not geometrically irreducible, rational points lie in intersections of distinct conjugate components and again form an effectively computable finite set. The singular points of each remaining curve form such a set as well.

Normalize a remaining curve to \(Z\), with nonconstant projection morphisms \(f,g:Z\to C\) of degrees \(a',b'\) respectively. Let \(B\) be the union of the two inverse images of the cusps. A rational pair away from the finite exceptions lifts to a rational point on \(Z\). If \(B\) has more than one Galois orbit, Runge's elementary argument bounds all such integral pairs effectively. For clarity, for each orbit choose a nonconstant rational function over \(\mathbf Q\) with poles only on a different orbit, by Riemann–Roch. On the affine normalization such a function is integral over the coordinate ring, so after a fixed integer scaling it takes integral values at all the integral pairs. Near a given boundary point the corresponding scaled function is bounded and hence takes one of finitely many integers, each giving a finite fiber. This is effective: one can find the functions and monic integral-dependence relations by algebraic computation, choose small neighborhoods with bounded function values and bound the affine coordinates on their complement by real algebraic quantifier elimination. In fact a single function with poles avoiding the entire orbit of a limit point suffices.

If \(B\) has only one Galois orbit, then both inverse-image sets equal \(B\). If no point above \((Q_+,Q_+)\) occurs, all pairs near that limit are excluded effectively by compactness or algebraic elimination. Otherwise all points in \(B\) map to pairs \((Q_i,Q_i)\) by conjugation. The ramification indices of \(f\) and \(g\) are each constant along \(B\), and hence
\[
 b'f^*Q_i=a'g^*Q_i\quad\text{for every cusp }Q_i.
\]

## 3. The two degrees must coincide

Choose a nontorsion cusp difference \(D=Q_i-Q_j\) as in Julsgaard. On Jacobians let \(T=g_* f^*\). Its transpose for the canonical principal polarizations is \(T^\dagger=f_*g^*\) by functoriality of the Jacobian (pullback and norm are dual). The divisor identities give \(TD=a'D\) and \(T^\dagger D=b'D\), since \(g_*g^*=b'\) and \(f_*f^*=a'\). The positive canonical height pairing gives
\[
 a'\langle D,D\rangle=\langle TD,D\rangle
 =\langle D,T^\dagger D\rangle=b'\langle D,D\rangle.
\]
Therefore \(a'=b'\).

In particular at each point above infinity the two projections approach the same cusp with equal pole orders. The regular affine function
\[
 X_1Y_2-Y_1X_2
\]
has no pole on \(Z\): at a shared cusp the linear terms cancel, and \(Y_i-\rho_j X_i=O(1/X_i)\) there. It is constant. At a point above the origin under \(f\), the other projection is finite, so the constant is zero. The two slopes \(Y_i/X_i\) thus agree, impossible for distinct sufficiently large positive points by the monotonicity at the real cusp. This eliminates the last type of component and proves the one-exception result.

**Remaining issue.** The use of two distinct points is essential. None of these steps excludes a single exceptional point at arbitrarily high, effectively unknown height.
