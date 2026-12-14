# Erdős #677: an effective one-exception theorem at every length

**Theorem.** For every integer \(k\ge3\) and fixed admissible product ratio \(r>1\) there is a computable \(B(k,r)\) such that the equation
\[
 \prod_{j=1}^k (m+j)=r\prod_{j=1}^k (n+j),\qquad m>n\ge0
\]
has **at most one** integral solution with \(n>B(k,r)\). Here admissible means the reduced numerator and denominator both divide \(\mathrm{lcm}(1,\ldots,k)\); in particular this covers all equal-LCM pairs of fixed length and fixed ratio.

**Scope.** The algorithm is not evaluated here and may give a very large threshold. It does not give an upper bound for the possible single exception or even prove that it is absent. The point is the one-exception guarantee, not a practical extension of any finite scan. This argument uses the companion one-window lemma, not an effective form of abc, Roth, or Vojta. The prior work [Julsgaard, §10](https://aixiv.online/pdf/2612.03214#page=22) treats the obstacles at length seven; the argument here does not require any of its computational certificates.

## 1. Setup and a finite list of auxiliary equations

Use doubled centers \(X=2n+k+1,\ Y=2m+k+1\) and \(F(T)=\prod_{j=1}^k(T+2j-k-1)\). Write \(C\) for the smooth projective normalization of \(F(Y)=r F(X)\). Absolute irreducibility follows as in the one-window lemma from [Rakaczki, Theorem 4](https://www.impan.pl/shop/en/publication/transaction/download/product/83210#page=4). The \(k\) points at infinity \(Q_i=[1:\rho_i:0]\), \(\rho_i^k=r\), are smooth on the original curve and each has uniformizer \(1/X\); both \(X,Y\) have simple poles there and no poles elsewhere, including above affine singularities. We may discard the finite, computably bounded singular locus when lifting solutions. At each cusp
\[
 Y=\rho_i X+A(\rho_i^{-1}-\rho_i)/X+O(X^{-3}),\qquad A=(k^2-1)/6 .
\]
Large positive solutions with \(Y>X\) tend to the real cusp \(Q_+\) of slope \(\rho=r^{1/k}>1\), where \(Y/X\) is strictly increasing with \(X\) since the \(X^{-2}\) coefficient is negative. Local bounds are effective by the power series estimates of the one-window lemma, or by isolating the critical points of these rational functions.

Suppose two such solutions have \(X_2>X_1\). The one-window lemma bounds
\[
 1\le\theta=\log X_2/\log X_1\le10^5 k
\]
once \(X_1\) is sufficiently large, effectively. Fix a positive rational \(v\ge1\). Choose \(e\) sufficiently divisible and large, \(d=ve\). Seek a polynomial \(G\) of bidegree at most \((d,e)\) in the two pairs of affine coordinates, with each \(Y\)-degree below \(k\). The space has dimension
\[
 (kd-k(k-3)/2)(ke-k(k-3)/2)
\]
for \(d,e\ge k\), and a nonzero polynomial in this space does not vanish identically on \(C\times C\), by polynomial division in each \(Y\).

Using \(s=1/X_1,\ t=1/X_2\), expand \(s^d t^e G\) at each of the \(k\) pairs \((Q_i,Q_i)\). Impose vanishing of the coefficients of \(s^j t^\ell\) for
\[
 j+v\ell<\tfrac{11}{10}(d+ve)=\tfrac{11}5ve.
\]
For every such pair of exponents there are at most \(k\) rational linear equations, by simultaneous reduction in \(\mathbf Q[R]/(R^k-r)\), whether or not the slopes are all conjugate. In total these cost at most
\[
 k(2.42\,de+O_v(e)),
\]
strictly below the available dimension for large \(e\) because \(k\ge3\). Choose any nonzero integral solution \(G\) by linear algebra. For every real \(\theta\in(0.98v,1.02v)\) all remaining exponents satisfy \(j+\theta\ell>d+\theta e\) with a uniform positive margin, since \(j+\theta\ell\ge0.98(j+v\ell)\). Thus \(|G(P_1,P_2)|<1\) for sufficiently large \(X_1\) in this interval, effectively by convergence and Cauchy bounds. More explicitly one can reserve a small fixed positive fraction of each remaining exponent for summing the geometric tails, as \(0.98\cdot2.2>2.02\). Hence \(G(P_1,P_2)=0\). A finite list of rational centers \(v=(101/100)^j\), \(j\ge0\), through the first one exceeding \(10^5k\), suffices.

## 2. One boundary orbit is the only obstruction to Runge's argument

Decompose the zero sets of the resulting nonzero equations on the product into their finitely many irreducible components over \(\mathbf Q\), taking closures from the affine part. Components of dimension zero and those with a constant projection have computably bounded smaller height. If a curve component is not geometrically irreducible, rational points lie in intersections of distinct conjugate components, hence form an effectively computable finite set. Discard also the finitely many singular points of each remaining component.

Normalize a remaining curve to \(Z\), with nonconstant projection morphisms \(f,g:Z\to C\) of degrees \(a,b\). Let \(\mathcal B\) denote the union of the two inverse images of the cusps. A rational pair away from the finite exceptions lifts to a rational point on \(Z\). If \(\mathcal B\) has at least two Galois orbits, Runge's elementary argument bounds the integral pairs effectively. Indeed, for each orbit choose a nonconstant rational function over \(\mathbf Q\) with poles only on another orbit, by Riemann–Roch. On the affine normalization this function is integral over the coordinate ring of the affine component, so after a fixed integer scaling it has integral values at every integral pair lifting to a rational point. Near the chosen orbit the function is bounded and thus takes only finitely many integer values, each with finite fibers. The complement of all the neighborhoods is compact and the affine coordinates bounded there. These procedures are effective: normalization, divisors, Riemann–Roch functions and their monic integral-dependence relations are algebraic computations; bounds on closed neighborhoods or their complement are obtainable, for example, by real algebraic quantifier elimination on a projective model. Integral-dependence relations can also be found by enumerating polynomial coefficients and testing identities.

Suppose \(\mathcal B\) has just one Galois orbit. Both inverse-image sets then equal \(\mathcal B\). Unless a point above \((Q_+,Q_+)\) occurs, the real limit of the large pairs is excluded effectively by compactness or algebraic elimination. Otherwise every point in \(\mathcal B\) maps to a pair \((Q_i,Q_i)\) by conjugation. The ramification indices of \(f\) and \(g\) are each constant along \(\mathcal B\), and summing indices in each fiber gives
\[
 b f^*Q_i=a g^*Q_i\qquad\text{for every }i.
\]

## 3. A third cusp forces equal degrees

On \(C(\mathbf C)\) choose a meromorphic differential \(\omega\) with simple poles of residues \(+1,-1\) at two cusps, no other poles, and all periods purely imaginary. For completeness, Riemann–Roch gives a one-dimensional increment over the holomorphic differentials on allowing these two simple poles, and the residue theorem gives opposite nonzero residues, which can be scaled. To kill the real parts of the periods subtract a holomorphic differential. Indeed real periods on a homology basis give an injective real-linear map from holomorphic differentials to \(\mathbf R^{2g_C}\): a differential in the kernel has a globally defined real part of its integral, harmonic on a compact surface and thus constant. Equal dimensions give surjectivity. The loops about the poles already have imaginary periods.

The differential \(b f^*\omega-a g^*\omega\) is holomorphic by the divisor identities, since pullback of a simple pole multiplies its residue by the ramification index. It has purely imaginary periods and so vanishes. At any point above a third cusp, where \(\omega\) has order \(u\ge0\), the order of its pullback by \(f\) is \(e_f(u+1)-1\), and likewise for \(g\). Therefore \(e_f=e_g\), hence \(a=b\). This argument needs neither a torsion calculation nor simplicity of the Jacobian.

## 4. Exact rigidity of the aligned correspondence

Both projections now have the same pole orders at every common boundary point and approach the same cusp there. Write \(X_i,Y_i\) for the coordinate functions on \(Z\) furnished by the two projections, and put \(M=2A\). The functions
\[
 \Delta=X_1Y_2-Y_1X_2,\qquad
 E=(X_1^2-M)(Y_2^2-M)-(Y_1^2-M)(X_2^2-M)
\]
are regular everywhere, hence constant. Indeed at each common cusp
\(Y_j-\rho_i X_j=O(1/X_j)\) and \(Y_j^2-M-\rho_i^2(X_j^2-M)=O(1/X_j^2)\), so all apparent poles cancel. Affine points cause no poles.

Suppose \(\Delta=c\ne0\). Substitute \(Y_2=(Y_1 X_2+c)/X_1\) into the second identity and multiply by \(X_1^2\). This gives a quadratic equation in \(X_2\) over the first function field with quadratic and linear coefficients
\[
 M(X_1^2-Y_1^2),\qquad 2cY_1(X_1^2-M).
\]
Its quadratic coefficient is not identically zero. Since the function field of the correspondence is generated by the two coordinate pairs, \(a\le2\). In case \(a=2\), the trace of \(X_2\) to the first function field must be
\[
 -\frac{2cY_1(X_1^2-M)}{M(X_1^2-Y_1^2)}.
\]
It has a pole at the smooth grid point \(X_1=Y_1=k-1\), since \((k-1)^2\ne M\) for \(k\ge3\). But \(X_2\) has no pole over this point, so its trace is regular there (the local ring is integrally closed). This is impossible.

In case \(a=b=1\) the correspondence is the graph of a real automorphism of \(C\) fixing all cusps. This automorphism has finite order: in genus at least two by the finiteness theorem for automorphisms of a compact curve, in genus one because it fixes a point, and in genus zero because it fixes three points. Its derivative at \(Q_+\) is real of finite order, hence \(+1\) or \(-1\). Consequently \(X_2/X_1\to\lambda=\pm1\) there; the first-order expansion gives
\[
 c=A(\rho^{-1}-\rho)(\lambda^{-1}-\lambda)=0,
\]
another contradiction.

Thus \(\Delta=0\) on every such component. The positive slopes \(Y_i/X_i\) agree, impossible for distinct sufficiently large points by strict monotonicity on the positive branch. This finishes the effective one-exception theorem.

**What is not proved.** Two hypothetically distinct solutions were used essentially. This argument cannot exclude a first isolated counterexample to Erdős #677. It gives a finite procedure to bound the *smaller* member of any pair, without having to produce or assume an explicit bound for the larger one.
