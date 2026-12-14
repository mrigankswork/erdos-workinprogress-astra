# Erdős #404: lifting by exact annihilation on a torus

**Research draft.** This strengthens the previous growing-jump bound; it does not give a fixed prime with an infinite sequence. No priority claim is made.

## Result

There are absolute constants \(c,c'>0\) such that for every sufficiently large prime \(p\), the subset sums of
\[
 b_j=(-1)^j/j!\pmod {p^g},\qquad \lceil\sqrt p\rceil\le j<p,
\]
cover all residues for every integer \(1\le g\le c\sqrt{\log p/\log\log p}\). Consequently the largest attainable \(p\)-adic valuation \(f(1,p)\) of a finite sum of distinct factorials beginning at \(1!\), possibly infinite, satisfies
\[
 f(1,p)\ge \exp\!\left(c'\frac{(\log p)^{3/2}}{\sqrt{\log\log p}}\right).
\]
Logs are natural. The novelty of the method relative to the previous draft is **exact** cancellation of the low-energy characters using one set of terms, rather than small errors multiplied across many disjoint sets.

## 1. Carries and the large spectrum

Write \(q=p^g\), \(e(u)=\exp(2\pi i u)\), and let \(z_j(t)\) be the centered representative of \(t b_j/q\pmod1\). Use the dyadic bands \(N\le j<2N\) with \(\sqrt p\le N\) and \(2N\le p\). For every nonzero \(t\bmod q\), each group of \(3g+1\) consecutive indices in a band has an adjacent pair for which \(jz_j(t)+z_{j-1}(t)\) is a nonzero integer: it is always integral, and if all the carries vanished the last absolute value would be at most \((1/2)N^{-3g}<1/q\), which is impossible since \(b_j\) is a unit. At such a pair one absolute value is at least \(1/(2N+1)\). Taking disjoint groups gives
\[
 \sum_{N\le j<2N}\min(|z_j(t)|,1/N)\ge 1/(24g).
\]

Partition the chosen indices independently and fairly into \(A,B\). There exists a partition simultaneously satisfying the following for all nonzero \(t\):

* In each band the clipped sum on \(A\) is at least \(1/(100g)\).
* If \(E(t)=\sum_j z_j(t)^2\ge100\log q\), the energy on \(B\) is at least \(E(t)/4\).

Indeed, for weights in \([0,1]\) of total \(W\), the probability of retaining less than \(W/4\) is at most \(\exp(-W/16)\) by the multiplicative Chernoff bound. Apply this to the clipped weights multiplied by \(N\), and to \(4 z_j(t)^2\). The total failure probability is bounded by
\(q(\log_2 p)\exp(-\sqrt p/(384g))+q\exp(-25\log q)=o(1)\).
Fair independent subset selection on \(B\) therefore has Fourier magnitude at most \(q^{-50}\) on the high-energy characters by \(|\cos(\pi z)|\le e^{-2z^2}\) for \(|z|\le1/2\).

There are more than \((\log p)/4\) bands for large \(p\). Deleting up to \(p^{2/5}\) coordinates from \(A\) loses at most \(p^{-1/10}\) of the total clipped sum. On the remaining set \(I\) we thus have, for all nonzero \(t\),
\[
 \sum_{j\in I}|z_j(t)|\ge M:=\frac{\log p}{1000g}. \tag{1}
\]

Let \(T\) be the nonzero low-energy characters, \(E(t)<100\log q\). If \(T\) is empty, \(B\) alone suffices by Fourier inversion. Otherwise set \(\eta=p^{-1/20}\). While some \(t\in T\) has a surviving coordinate with \(|z_j(t)|>\eta\), record \(t,j\) and delete all coordinates \(i\) with \(|z_i(t)|>\eta^2\). Each step costs at most \(100(\log q)\eta^{-4}\) coordinates. There are at most \(\lfloor\log_2 q\rfloor\) steps: otherwise, among the first \(\lfloor\log_2 q\rfloor+1\) recorded characters two different subsets would have equal sum modulo \(q\). In their signed difference take the last nonzero term. At its recorded coordinate it contributes a value of absolute magnitude between \(\eta\) and \(1/2\), while earlier contributions total at most \((\log_2 q)\eta^2<\eta/2\) in absolute value. They cannot sum to an integer. Thus the deletion cost is \(O(p^{1/5}(\log q)^2)=o(p^{2/5})\).

The surviving vectors \(x_t=(z_j(t))_{j\in I}\), \(t\in T\), span a real space \(V\) of dimension \(r\le50g\). Otherwise take \(50g\) independent vectors and all combinations with coefficients from 0 through \(\lfloor p^{1/40}\rfloor\). There are more than \(q\) combinations. Two represent the same character; their difference is integral of sup norm at most \(50g p^{1/40}\eta<1\), contradicting independence. The integer span \(\Lambda\) of the vectors is a full lattice in \(V\), being contained in \(q^{-1}\mathbb Z^I\). Every nonintegral lattice vector is coordinatewise congruent modulo one to some nonzero character vector, so has \(\ell^1\) norm at least \(M\) by (1). If a nonzero integral lattice vector has smaller norm, delete its support and project onto the remaining coordinates. This strictly reduces dimension and costs fewer than \(M\) coordinates. Repeat. The additional cost is at most \(50gM=o(p^{2/5})\), so (1) remains true. At the end no \(x_t\) vanishes, \(\|x_t\|_\infty\le\eta\), and the minimum nonzero \(\ell^1\) lattice norm is at least \(M\).

## 2. From continuous coverage to exact binary cancellation

Let \(K\) be the inherited \(\ell^1\) unit ball in \(V\), \(K^\circ\subset V^*\) its polar, and \(\Lambda^*\) the lattice of linear functionals taking integer values on \(\Lambda\). By [Banaszczyk's symmetric transference theorem, Corollary 1](https://link.springer.com/content/pdf/10.1007/BF02711514.pdf), the covering radius of \(\Lambda^*\) with respect to \(K^\circ\) is at most \(C r\log(2r)/M\). For \(c\) sufficiently small in the statement, \(r\le50g\) and \(M=(\log p)/(1000g)\) make this at most \(1/2\). By Hahn–Banach, \(K^\circ\) is the image of \([-1,1]^I\) under the restriction map \(\pi:\mathbb R^I\to V^*\). Hence \(\pi([0,1]^I)\) covers the torus \(G=V^*/\Lambda^*\) after reduction modulo the lattice, by translating the centered cube.

Choose \(r\) coordinate evaluation functionals \(v_1,\ldots,v_r\) of maximal absolute determinant among all such choices in \(V^*\). They form a basis, and every coordinate evaluation has coefficients of absolute value at most one in this basis by the determinant replacement formula. For every \(y\in G\), lift \(y\) to a point of \(\pi([0,1]^I)\) and take a vertex of the fiber over that lift. At most \(r\) coordinates of the vertex are fractional, since otherwise there is a nonzero kernel direction supported on those coordinates and one can perturb both ways. Rounding these coordinates produces a binary vertex whose image on \(G\) has the form
\[
 y+\sum_{i=1}^r h_i v_i,\qquad |h_i|\le r. \tag{2}
\]

We claim there is a probability on the binary vertices whose pushforward to \(G\) kills **all** characters \(y\mapsto e(y(x_t))\), \(t\in T\), exactly. To see this, consider any real trigonometric polynomial \(F\) on \(G\) with frequencies in \(\{\pm x_t:t\in T\}\). It has mean zero because all these frequencies are nonzero. Write \(\|\cdot\|_1\) here for integration of absolute value against Haar probability. For each directional derivative \(D_i\) along \(v_i\),
\[
 \|D_i F\|_1\le C_1\eta\|F\|_1.
\]
Indeed the real-line function \(s\mapsto F(y+s v_i)\) has all frequencies in \([-\eta,\eta]\), since \(v_i\) evaluates one coordinate. Choose a Schwartz function \(\psi\) on the line whose Fourier transform equals one on \([-1,1]\), and convolve on that line with \(\eta\psi(\eta s)\), which leaves the function unchanged. Differentiating the kernel costs \(C_1\eta\) in its \(L^1\) norm, \(C_1=\|\psi'\|_1\). Integration in \(y\) and translation invariance prove the inequality. It iterates for all mixed derivatives, since they have the same frequency constraint. Absolute Taylor expansion and the multinomial theorem now give
\[
 \int_G\sup_{|h_i|\le r}\left|F\!\left(y+\sum_i h_i v_i\right)-F(y)\right|\,dy
 \le (\exp(C_1r^2\eta)-1)\|F\|_1
 < \tfrac12\|F\|_1
\]
for \(F\not\equiv0\) and sufficiently large \(p\). If \(F\) were nonnegative at every projected binary vertex, (2) would bound the integral of its negative part by the left-hand side. But that integral is \(\|F\|_1/2\) by mean zero. This is a contradiction.

Consequently zero belongs to the convex hull over the real numbers of the vectors
\[
 \big(e(\pi(u)(x_t))\big)_{t\in T},\qquad u\in\{0,1\}^I :
\]
if not, strict real separation would give a polynomial as above strictly positive at every vertex. Convex coefficients expressing zero give the asserted probability distribution. As \(\pi(u)(x_t)\equiv t\sum_{j\in I}u_j b_j/q\pmod 1\), this is a distribution on actual subset sums, with Fourier transform zero at every \(t\in T\). Convolving with the independent fair subset sum on \(B\) leaves every other nontrivial Fourier magnitude at most \(q^{-50}\). Their sum is less than one, so finite Fourier inversion gives positive mass at every residue modulo \(q\).

## 3. Application to factorials

If \(n\) is a positive multiple of \(p\) and \(h=v_p(n)\le g\), the \(p\) factorials indexed from \(n-p\) through \(n-1\) all have the same valuation \(v=v_p((n-1)!)\). After division by \(p^v\), the ratio of the term at \(n-1-j\) to the last term is
\[
 \prod_{i=1}^j(n-i)^{-1}\equiv(-1)^j/j!\pmod{p^h}.
\]
Projecting coverage modulo \(p^g\) to \(p^h\), we may therefore extend any incoming sum divisible by \(p^v\) to one divisible by \(p^{v+h}\). Begin with \(1!+(p-1)!\), divisible by \(p\) by Wilson's theorem. Apply this step successively at \(n=2p,3p,\ldots,p^{g+1}-p\). All these jumps have height at most \(g\), so \(f(1,p)\ge v_p((p^{g+1}-p)!)\ge p^g-1\). Taking the largest allowed \(g\) proves the claim.

For each **fixed** prime, the next jump of height \(g+1\) is not covered by this argument. Thus it does not settle [the infinite-sequence question](https://www.erdosproblems.com/404).

