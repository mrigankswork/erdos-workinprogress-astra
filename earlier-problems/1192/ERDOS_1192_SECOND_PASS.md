# Erdős #1192: second proof attempt

**Status: open for r ≥ 3.** This note proves an obstruction to a different class of constructions, not a disproof of the conjecture. The previous signed-moment-curve obstruction does not enter the proof.

## A geometric obstruction

Fix \(r\ge2\) and positive constants \(c,C\). Let \(B_p\) be a finite subset of \((\mathbb Z/p)^r\), with \(cp\le |B_p|\le Cp\), where \(p\to\infty\). Let \(E_r(B_p)\) count ordered equalities between two \(r\)-term sums in \(B_p\), modulo \(p\) in each coordinate.

**Theorem.** If \(E_r(B_p)=O(p^r)\), then every weak limit of the normalized counting measures of \(p^{-1}B_p\) on the unit torus gives mass zero to every Lipschitz curve. In particular, no family that can visit all its points along lattice-grid tours of total length \(O(p)\) can have \(E_r(B_p)=O(p^r)\). The same holds for a bounded number of tours of length \(O(p)\) each, or for sets obtained by \(o(p)\) rounding perturbations of a bounded number of such paths.

This applies to the usual construction by taking one short, gently bent curve per summand direction and filling bounded rounding gaps. It does not apply to arbitrary sets of \(O(p)\) points in the \(r\)-dimensional grid.

### Continuous lemma

If a compactly supported positive finite measure \(\mu\) on \(\mathbb R^r\) gives positive mass to the image of a Lipschitz curve, then \(\mu^{*r}\) does not have an \(L^2\) density.

To prove it, select a nonzero submeasure of \(\mu\) on that image and pull it back along a measurable parameter choice on \([0,1]\). Such a choice can be the smallest parameter of each image point: its sublevel sets are images of compact subintervals. Write \(\gamma\) for the curve and \(\nu\) for the pulled-back measure. If \(\nu\) has a nonzero part supported on a Lebesgue-null set \(T\), then the image of \(T^r\) under
\[
F(t_1,\ldots,t_r)=\gamma(t_1)+\cdots+\gamma(t_r)
\]
is null, since \(F\) is Lipschitz in equal dimensions. The convolution then has a nonzero singular component. Otherwise, by restricting further, one can take \(\nu=h(t)\,dt\) with \(h\) bounded and nonzero. A convolution of the submeasure is dominated as a positive measure by \(\mu^{*r}\); thus it suffices to rule out \(L^2\) for the submeasure.

At differentiability points put \(J(t)=|\det(\gamma'(t_1),\ldots,\gamma'(t_r))|\). If \(J=0\) on a set of positive \(\nu^{\otimes r}\) mass, its image is null by the area formula, again giving a singular component. Otherwise the area formula gives, for almost every \(y\), the pushforward density
\[
g(y)=\sum_{F(t)=y,\ J(t)>0}\frac{\prod_i h(t_i)}{J(t)} .
\]
All summands are nonnegative. Squaring, retaining the squared individual terms, and applying the area formula again yields
\[
\|g\|_2^2\ \ge\ \int_{J(t)>0}\frac{\prod_i h(t_i)^2}{J(t)}\,dt.
\]
The area formula used here is the equal-dimensional case of [Federer, Geometric Measure Theory, §3.2.3](https://books.google.com/books/about/Geometric_Measure_Theory.html?id=TALvAAAAMAAJ).

Normalize \(h^2\,dt\) to a probability measure. It has the same null sets as \(h\,dt\). For almost every first \(r-2\) parameters, their derivative vectors span an \((r-2)\)-plane \(W\); the other two derivatives have nonzero projections onto \(W^\perp\) almost surely. If \(r=2\), use \(W=\{0\}\). Let \(\theta\) be the acute angular distance between the projected directions, taken modulo antipodes. If \(\gamma\) is \(L\)-Lipschitz, the determinant is bounded above by \(L^r\sin\theta\le L^r\theta\). The last two directions are independent draws from the same probability measure on the circle of unoriented directions. Partition that circle into \(O(1/\epsilon)\) arcs of length at most \(\epsilon\). The probability of the two draws lying in a common arc is at least the reciprocal of the number of arcs, by Cauchy–Schwarz. Therefore \(\Pr(\theta\le\epsilon)\gg\epsilon\), and integrating the tail of \(1/\theta\) gives expectation \(+\infty\). This proves the lemma.

The torus version follows by lifting the Lipschitz parameter path to Euclidean space, where its image is bounded. The pushforward modulo the unit lattice sums the nonnegative convolution masses on the lifted unit cubes. If the torus convolution had an \(L^2\) density, the restriction of the Euclidean convolution to each unit cube would be dominated by a translated copy of that density and would be \(L^2\). There are only finitely many relevant cubes, a contradiction.

### Discrete-to-continuous argument

Write \(m=|B_p|\) and let \(\mu_p\) be its uniform counting measure on the unit torus after dividing coordinates by \(p\). Let \(\phi_p=p^r\mathbf 1_{[0,1/p)^r}\), a probability kernel. Each mass of \(\mu_p^{*r}\) is at a point of the \(p\)-grid, so the half-open cubes translated from that kernel are pairwise disjoint up to boundaries. Exactly
\[
\|\mu_p^{*r}*\phi_p\|_2^2=p^r E_r(B_p)/m^{2r}.
\]
Under the energy hypothesis these norms are bounded. Along any weakly convergent subsequence \(\mu_p\to\mu\), the smoothed convolutions converge weakly as measures to \(\mu^{*r}\), because convolution on the compact torus respects weak convergence and \(\phi_p\) tends to point mass at zero. Boundedness in \(L^2\), weak compactness, and uniqueness of the measure limit give an \(L^2\) density for \(\mu^{*r}\). Apply the torus lemma.

For the tour statement, divide distances by \(p\), parametrize each tour with constant bounded speed on the unit interval, and pass to uniformly convergent subsequences by Arzelà–Ascoli. Every weak limit is supported on the finite union of the limiting Lipschitz curves, even if all points only lie at normalized distance \(o(1)\) from the tours. This contradicts the theorem. No smoothness of the paths is required.

## An exact bound for the one-offset ruled-surface candidate

For \(p>r\) and \(b:\mathbb F_p\to\mathbb F_p^{r+1}\), consider the earlier energy-efficient candidate
\[
A_b=\bigl\{(t,t^2,\ldots,t^{r-1}, b(t)+s(1,t,\ldots,t^r)):
                                   t,s\in\mathbb F_p\bigr\}.
\]
The earlier argument gives \(E_r(A_b)=O_r(p^{2r})\), uniformly in \(b\). It cannot be an \(r\)-basis, irrespective of the choice of offset: it covers at most \(1/r+O_r(1/p)\) of **each** fiber of the projection onto the first \(r-1\) coordinates.

Fix the first \(r-1\) target coordinates. Newton's identities fix the first \(r-1\) elementary symmetric functions of the \(r\) parameters \(t_i\). Thus their multiset, if it exists, consists of the roots of a polynomial \(f(T)+d\), where \(f\) is fixed monic of degree \(r\), and \(d\) is the constant term. Each \(t\in\mathbb F_p\) is a root for exactly one \(d\). Every squarefree split polynomial uses \(r\) distinct roots, so at most \(p/r\) constants yield squarefree split polynomials. At most \(r-1\) other constants give a polynomial with a repeated root, because such a root is a root of \(f'\). For each feasible constant there is only one unordered multiset and its possible last-coordinate sums occupy an affine subspace of dimension at most \(r\), with at most \(p^r\) points. Divide the union bound \((p/r+r-1)p^r\) by the fiber size \(p^{r+1}\).

For several offset functions, the test becomes covering a plane by lines with normals in a prescribed pencil. The normals come from the coefficient vectors of the split polynomials in the same constant-term pencil. There may now be several parallel lines per direction, so the bound above does not rule out a bounded union of *different* offsets.

## Strengthening: any fixed-dimensional Lipschitz patch

The geometric theorem extends from curves in dimension \(r\) to \(d\)-dimensional Lipschitz patches in dimension \(n=rd\), for every fixed \(d\ge1\). The critical finite quantities are \(|B_p|\asymp p^d\) and \(E_r(B_p)=O(p^{rd})\). In the cubical smoothing identity simply replace \(p^r\) by \(p^{rd}\); the right side remains bounded.

In the continuous argument, \(\gamma\) now maps a compact \(d\)-cube into \(\mathbb R^{rd}\). A Borel parameter selection exists on its compact image (for example, recursively choose the first closed dyadic subcube whose image contains the point). The singular-parameter case, the formula for the pushforward and the \(L^2\) lower bound all apply to \(F\) on the \(r\)-fold product of the parameter cube. The Jacobian is the absolute determinant of \(r\) concatenated \(n\times d\) derivative blocks. Normalize the squared parameter density as before, so the derivative blocks \(M_1,\ldots,M_r\) are independent and identically distributed, with bounded operator norm. For any such deterministic blocks the Gaussian integral gives, allowing infinite values,
\[
|\det[M_1\ \cdots\ M_r]|^{-1}
 =\pi^{-n/2}\int_{\mathbb R^n}
       \exp\!\left(-\sum_i |M_i^\top v|^2\right)\,dv .
\]
In the nonsingular case this is a linear substitution, and in the singular case both sides are infinite. Tonelli and independence now turn the expectation into the integral of \((\mathbb E\,e^{-|M^\top v|^2})^r\). On the sphere \(|v|=R\), for any bounded \(M\), a spherical neighborhood of angular width \(c/R\) around an \((n-d)\)-dimensional linear subspace of \(\ker M^\top\) has normalized surface measure \(\gg_{n,d}R^{-d}\); within it \(|M^\top v|\) is bounded. Therefore the spherical average of \(\mathbb E\,e^{-|M^\top v|^2}\) is \(\gg R^{-d}\). Jensen's inequality makes the spherical average of its \(r\)th power \(\gg R^{-rd}\). Polar integration diverges like \(\int_1^\infty dR/R\). This proves the claim for patches; the torus lift works on the simply connected parameter cube.

## A concrete constructive target that survives

Let \(S_p\) be a set of \(O_r(p)\) projective directions in \(\operatorname{PG}(2r-1,p)\), and let \(A_p\subset\mathbb F_p^{2r}\) be the union of the corresponding one-dimensional vector lines, including zero. If every vector is in the span of at most \(r\) directions of \(S_p\), then \(rA_p=\mathbb F_p^{2r}\). This is a covering-radius condition for a linear code whose columns are the directions.

For the ordered \(r\)-energy, Fourier analysis gives an exact test. For nonzero \(\xi\), write \(H_\xi\) for its orthogonal projective hyperplane. Then
\[
\widehat{1_{A_p}}(\xi)=1+p\,|S_p\cap H_\xi|-|S_p|.
\]
Indeed the character sum on the nonzero part of a line is \(p-1\) when orthogonal and \(-1\) otherwise; the origin is counted once. Since \(|A_p|=1+(p-1)|S_p|=O_r(p^2)\), Parseval shows that \(E_r(A_p)=O_r(p^{2r})\) **if and only if** the average of \(|S_p\cap H|^{2r}\) over projective hyperplanes is \(O_r(1)\). In particular, a constant upper bound on every hyperplane intersection would suffice, but the average-moment condition is weaker.

Thus at \(r=3\) the specific remaining search is for \(O(p)\) columns in \(\operatorname{PG}(5,p)\) with covering radius 3 and bounded sixth moment of hyperplane intersections. Standard easy coverage by entire projective lines fails the moment test: the fraction of hyperplanes containing one given projective line is \(\asymp p^{-2}\), and each such hyperplane has at least \(p+1\) columns. No family meeting both requirements was obtained. A family over primes of comparable successive sizes would feed into the known finite-to-integer gluing method; coverage alone, low energy alone, and calculations at finitely many primes do not provide it.


## Obstruction to an odd-parity cyclic covering construction

A separate approach uses the cyclic group \(G=\mathbb F_{q^4}^{\times}/\mathbb F_q^{\times}\), with \(q=2^n\). One can ask for a stronger certificate than coverage: every group element should have an odd number of representations as a product of a point on one projective line, a point on another (inversion allowed), and a point of a third set \(C\). For two projective lines of full field degree four, this forces \(|C|\ge q^2+1\), far above the desired \(O(q)\).

Here is the parity calculation. Work with Fourier values in characteristic two; the cyclic group has odd order, so inversion is valid in a splitting field. A character of \(G\) can be written \([x]\mapsto x^k\), with \(k\) divisible by \(q-1\), taken modulo \(q^4-1\). Take the nontrivial exponents \(k=d(q^2-1)\), \(1\le d\le q^2\). The low \(2n\) bits of \(k\) are \(q^2-d\) and the upper \(2n\) bits are \(d-1\), bitwise complements. Thus, viewing \(k\) as four \(n\)-bit blocks, exactly two of the four bits in each bit-column are one.

After multiplication by a fixed unit a projective line of full degree four is \(\{[x+y\theta]:(x,y)\in\mathbb F_q^2\setminus\{0\}\}\) for a degree-four element \(\theta\). Each projective point occurs \(q-1\) times in the displayed sum, which is 1 in characteristic two. Expanding \((x+y\theta)^k\) by the bit-columns of \(k\), the contribution of each column is the product of two linear forms \((x+y\theta^{q^j})(x+y\theta^{q^\ell})\), raised to the corresponding binary power. Only the coefficient of \(x^{q-1}y^{q-1}\) survives summing over \(\mathbb F_q^2\): the total degree is \(2(q-1)\), and a power sum over \(\mathbb F_q\) vanishes unless the exponent is a positive multiple of \(q-1\). To reach \(y^{q-1}\), a binary no-carry check forces exactly one \(y\) in every column, starting with the least significant bit. The surviving coefficient is the product of the appropriately Frobenius-powered differences \(\theta^{q^j}+\theta^{q^\ell}\); these are all nonzero because \(\theta\) has degree four. Multiplicative shifts do not affect nonvanishing. The same applies to inverted lines because this set of exponents is preserved by negation.

If the three-fold convolution is identically 1 modulo two, all its nontrivial Fourier coefficients vanish. At the selected exponents the two line factors are nonzero, so \(C\) must vanish at all nontrivial characters of the quotient of order \(q^2+1\) (the selected characters are exactly those trivial on the subgroup of order \(q+1\)). The total cardinality of \(C\) must be odd, since the group and both lines have odd cardinalities. Fourier inversion on this quotient makes the mod-two coset counts of \(C\) identically 1. In particular \(|C|\ge q^2+1\). This refutes the stronger parity certificate, not the existence of a direct cover.

## Scope

[Ruzsa](https://doi.org/10.1007/BF01302934) settled the original question at order two. [Erdős #1192](https://www.erdosproblems.com/1192) at higher orders still needs finite blocks with both coverage and critical-scale energy, or a new integer construction. None of the proofs here establishes nonexistence for arbitrary blocks. No external messages were sent.
