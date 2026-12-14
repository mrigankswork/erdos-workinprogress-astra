# Erdős #404: determinant bounds for factorial carries and exact torus quadrature

**Research draft.** This strengthens the previous growing-jump and exact-annihilation bounds. It does not give a fixed prime with an infinite sequence. No priority claim is made.

## Result

There are absolute constants \(c,c'>0\) such that, for all sufficiently large primes \(p\), the subset sums of
\[
 b_j=(-1)^j/j!\pmod{p^g},\qquad \lceil\sqrt p\rceil\le j<p,
\]
cover every residue for each integer
\[
 1\le g\le c\,\frac{\log p}{\log\log\log p}.
\]
Consequently the supremum \(f(1,p)\) of the \(p\)-adic valuations of finite sums of distinct factorials beginning at \(1!\) satisfies
\[
 f(1,p)\ \ge\ \exp\!\left(c'\frac{(\log p)^2}{\log\log\log p}\right).
\]
All logs are natural unless indicated. The new ingredient is a determinant argument showing that a short list of small integer carries cannot recur too often. The resulting lower bound in \(\ell^1\) yields exact cancellation of the low-energy Fourier characters by a single probability distribution on binary vectors.

## 1. A determinant bound for recurring carries

Write \(L=\log p,\ \ell=\log L\), and fix
\[
 g=\left\lfloor cL/\log\ell\right\rfloor,\qquad
 q=p^g,\qquad H=10g,\qquad K=\lceil g\ell\rceil,
\]
where \(c>0\) is sufficiently small and fixed. It suffices to prove coverage for this \(g\), by projection to all smaller powers. Use the dyadic bands \(N\le j<2N\) with \(N\) a power of two, \(\sqrt p\le N\) and \(2N\le p\). For a nonzero \(t\bmod q\), let \(z_j\) be the centered representative of \(t b_j/q\pmod 1\), and let \(q_0=q/\gcd(t,q)\). Thus \(X_j=q_0 z_j\) is an integer prime to \(p\), since \(q_0\) is a positive power of \(p\) and \(b_j\) is a unit. Within a band the carries
\[
 c_i=i z_i+z_{i-1}
\]
are integers. We claim, uniformly in the band and \(t\), that
\[
 \sum_{N\le j<2N}\min(|z_j|,K/N)\ge K/(66g). \tag{1}
\]

For an endpoint \(j\) with \(N+H\le j<2N\), its pattern is the ordered list \((c_j,c_{j-1},\ldots,c_{j-H+1})\). Call it small if its absolute sum is at most \(K\). There are at most
\[
 2^H {K+H\choose H}\le [2e(1+K/H)]^H \le N^{1/300}
\]
possible small patterns for large \(p\), because the logarithm is \(O(g\log\ell)=O(cL)\) with an absolute implied constant and \(c\) can be chosen small enough.

Fix a single small pattern \((d_1,\ldots,d_H)\), and consider its endpoints inside an interval of length \(D=\lfloor N^{1/20}\rfloor\). Recursively applying \(z_i=(c_i-z_{i-1})/i\) gives at each such endpoint
\[
 \frac{X_j}{q_0}=R(j)+\epsilon_j,\qquad
 R(x)=\sum_{s=1}^H\frac{(-1)^{s-1}d_s}{x(x-1)\cdots(x-s+1)},\qquad
 |\epsilon_j|\le N^{-H}.
\]
Take any \(m=6g\) distinct such endpoints, if available. The integer evaluation matrix with columns
\[
 j^a\quad(0\le a<5g),\qquad j^b X_j\quad(0\le b<g)
\]
has determinant zero, as follows.

First scale the columns to \(u^a,\ u^b X_j/q_0\), respectively, with \(u=j/N\). For each column, all divided differences of orders \(0\) through \(m-1\) at distinct nodes among the chosen \(u\)'s have size \(\exp(O(g))\) or smaller. Indeed, the analytic functions \(u^a\) and \(u^b R(Nu)\) are bounded by \(\exp(O(g))\) on the complex \(1/2\)-neighborhood of \([1,2]\): every denominator factor has magnitude at least \(N/2-H>N/3\), and \(\sum |d_s|\le K\). The bound follows by Cauchy's derivative estimate on disks of radius \(1/3\) and the real divided-difference mean value formula (order \(k\) divides the derivative by \(k!\)). For the error terms \(u^b\epsilon_j\), the order-\(k\) divided difference has absolute value at most \((k+1)2^g N^{k-H}\), by the explicit sum formula and separation \(1/N\).

Replacing successive rows by the divided differences on successive initial segments divides the determinant by the Vandermonde product. This product has magnitude at most \((D/N)^{\binom m2}\). Bounding the remaining determinant by the expansion in permutations and undoing the column scaling gives the original determinant an absolute bound
\[
 \begin{aligned}
 q_0^g N^{\binom{5g}2+\binom g2}
    (D/N)^{\binom{6g}2}\exp(O(g^2))
 &=q_0^g N^{-5g^2}D^{\binom{6g}2}\exp(O(g^2))\\
 &\le N^{(2-5+18/20)g^2}\exp(O(g^2))<1,
 \end{aligned}
\]
using \(q_0\le p^g\le N^{2g}\). Integrality proves the assertion.

All full minors therefore vanish modulo \(p\). When there are at least \(6g\) such endpoints, there are polynomials \(A,B\) over \(\mathbb F_p\), not both zero, with \(\deg A<5g,\ \deg B<g\) and
\[
 A(j)+B(j)X_j=0\pmod p
\]
at every one of them. In fact both are nonzero because these \(j\)'s are distinct mod \(p\) and every \(X_j\) is a unit. For two endpoints \(j,j+d\) we have
\[
 (j+1)\cdots(j+d)X_{j+d}\equiv(-1)^d X_j\pmod p.
\]
Hence \(j\) is a root of
\[
 (x+1)\cdots(x+d)A(x+d)B(x)-(-1)^d A(x)B(x+d).
\]
For \(d>0\) the first term has degree exactly \(d\) larger than the second, so there are at most \(d+6g\) such pairs per gap \(d\). Among consecutive endpoints of this pattern in the interval, there are at most \(D^{2/3}\) gaps larger than \(D^{1/3}\); the smaller gaps number at most \(\sum_{1\le d\le D^{1/3}}(d+6g)=O(D^{2/3})\), as \(g=o(D^{1/3})\). Thus the pattern has \(O(D^{2/3})\) occurrences, trivially also true if it had fewer than \(6g\).

Summing over intervals and small patterns, the number of endpoints with small pattern in the band is
\[
 O\!\left((N/D+1)D^{2/3}N^{1/300}\right)=o(N).
\]
At least \(N/2\) endpoints therefore have absolute carry sum greater than \(K\). For each, the sum of \(|z_i|\) over the \(H+1\) underlying coordinates is at least \(K/(2N+1)\), since each carry is \(i z_i+z_{i-1}\). Clipping each summand at \(K/N\) preserves this lower bound. Each coordinate occurs at most \(H+1\) times. This gives (1), since \(2N+1\le3N\) and \(H+1\le11g\).

## 2. Restricting the large spectrum

Write \(z_j(t)=z_j\) to show the dependence on \(t\), and \(e(u)=\exp(2\pi i u)\). Partition the indices of the bands independently and fairly into \(A,B\) (unrelated to the preceding polynomials). There exists a partition simultaneously satisfying the following for all nonzero \(t\):

* In each band the clipped sum on \(A\) is at least \(K/(300g)\).
* If \(E(t)=\sum_j z_j(t)^2\ge100\log q\), the energy on \(B\) is at least \(E(t)/4\).

For weights in \([0,1]\) of total \(W\), the probability of retaining less than \(W/4\) is at most \(\exp(-W/16)\) by the multiplicative Chernoff bound. Apply this to the clipped weights multiplied by \(N/K\), and to \(4 z_j(t)^2\). The total failure probability is bounded by
\(q(\log_2 p)\exp(-\sqrt p/(1056g))+q\exp(-25\log q)=o(1)\).
Fair independent subset selection on \(B\) therefore has Fourier magnitude at most \(q^{-50}\) on the high-energy characters by \(|\cos(\pi z)|\le e^{-2z^2}\) for \(|z|\le1/2\).

There are more than \(L/4\) bands for large \(p\). Deleting up to \(p^{2/5}\) coordinates from \(A\) loses at most \(Kp^{-1/10}\) of the total clipped sum. On the remaining set \(I\), for every nonzero \(t\),
\[
 \sum_{j\in I}|z_j(t)|\ge M:=\frac{K L}{2000g}\ge\frac{L\ell}{2000}. \tag{2}
\]

Let \(T\) be the nonzero low-energy characters, \(E(t)<100\log q\). If \(T\) is empty, \(B\) alone suffices by Fourier inversion. Otherwise set \(\eta=p^{-1/20}\). While some \(t\in T\) has a surviving coordinate with \(|z_j(t)|>\eta\), record \(t,j\) and delete all coordinates \(i\) with \(|z_i(t)|>\eta^2\). Each step costs at most \(100(\log q)\eta^{-4}\) coordinates. There are at most \(\lfloor\log_2 q\rfloor\) steps: otherwise, among the first \(\lfloor\log_2 q\rfloor+1\) recorded characters two different subsets would have equal sum modulo \(q\). In their signed difference take the last nonzero term. At its recorded coordinate it contributes a value of absolute magnitude between \(\eta\) and \(1/2\), while earlier contributions total at most \((\log_2 q)\eta^2<\eta/2\) in absolute value. They cannot sum to an integer. Thus the deletion cost is \(O(p^{1/5}(\log q)^2)=o(p^{2/5})\).

The surviving vectors \(x_t=(z_j(t))_{j\in I}\), \(t\in T\), span a real space \(V\) of dimension \(r\le50g\). Otherwise take \(50g\) independent vectors and all combinations with coefficients from 0 through \(\lfloor p^{1/40}\rfloor\). There are more than \(q\) combinations. Two represent the same character; their difference is integral of sup norm at most \(50g p^{1/40}\eta<1\), contradicting independence. The integer span \(\Lambda\) of the vectors is a full lattice in \(V\), being contained in \(q^{-1}\mathbb Z^I\). Every nonintegral lattice vector is coordinatewise congruent modulo one to some nonzero character vector, so has \(\ell^1\) norm at least \(M\) by (2). If a nonzero integral lattice vector has smaller norm, delete its support and project onto the remaining coordinates. This strictly reduces dimension and costs fewer than \(M\) coordinates. Repeat. The additional cost is at most \(50gM=o(p^{2/5})\), so (2) remains true. At the end no \(x_t\) vanishes, \(\|x_t\|_\infty\le\eta\), and the minimum nonzero \(\ell^1\) lattice norm is at least \(M\).

## 3. From continuous coverage to exact binary cancellation

Let \(\mathcal K\) be the inherited \(\ell^1\) unit ball in \(V\), \(\mathcal K^\circ\subset V^*\) its polar, and \(\Lambda^*\) the lattice of linear functionals taking integer values on \(\Lambda\). By [Banaszczyk's symmetric transference theorem, Corollary 1](https://link.springer.com/content/pdf/10.1007/BF02711514.pdf), the covering radius of \(\Lambda^*\) with respect to \(\mathcal K^\circ\) is at most \(C r\log(2r)/M\). For \(c\) sufficiently small in the statement, \(r\le50g\) and \(M\ge L\ell/2000\) make this at most \(1/2\). By Hahn–Banach, \(\mathcal K^\circ\) is the image of \([-1,1]^I\) under the restriction map \(\pi:\mathbb R^I\to V^*\). Hence \(\pi([0,1]^I)\) covers the torus \(G=V^*/\Lambda^*\) after reduction modulo the lattice, by translating the centered cube.

Choose \(r\) coordinate evaluation functionals \(v_1,\ldots,v_r\) of maximal absolute determinant among all such choices in \(V^*\). They form a basis, and every coordinate evaluation has coefficients of absolute value at most one in this basis by the determinant replacement formula. For every \(y\in G\), lift \(y\) to a point of \(\pi([0,1]^I)\) and take a vertex of the fiber over that lift. At most \(r\) coordinates of the vertex are fractional, since otherwise there is a nonzero kernel direction supported on those coordinates and one can perturb both ways. Rounding these coordinates produces a binary vertex whose image on \(G\) has the form
\[
 y+\sum_{i=1}^r h_i v_i,\qquad |h_i|\le r. \tag{3}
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
for \(F\not\equiv0\) and sufficiently large \(p\). If \(F\) were nonnegative at every projected binary vertex, (3) would bound the integral of its negative part by the left-hand side. But that integral is \(\|F\|_1/2\) by mean zero. This is a contradiction.

Consequently zero belongs to the convex hull over the real numbers of the vectors
\[
 \big(e(\pi(u)(x_t))\big)_{t\in T},\qquad u\in\{0,1\}^I :
\]
if not, strict real separation would give a polynomial as above strictly positive at every vertex. Convex coefficients expressing zero give the asserted probability distribution. As \(\pi(u)(x_t)\equiv t\sum_{j\in I}u_j b_j/q\pmod 1\), this is a distribution on actual subset sums, with Fourier transform zero at every \(t\in T\). Convolving with the independent fair subset sum on \(B\) leaves every other nontrivial Fourier magnitude at most \(q^{-50}\). Their sum is less than one, so finite Fourier inversion gives positive mass at every residue modulo \(q\).

## 4. Application to factorials

If \(n\) is a positive multiple of \(p\) and \(h=v_p(n)\le g\), the \(p\) factorials indexed from \(n-p\) through \(n-1\) all have the same valuation \(v=v_p((n-1)!)\). After division by \(p^v\), the ratio of the term at \(n-1-j\) to the last term is
\[
 \prod_{i=1}^j(n-i)^{-1}\equiv(-1)^j/j!\pmod{p^h}.
\]
Projecting coverage modulo \(p^g\) to \(p^h\), we may therefore extend any incoming sum divisible by \(p^v\) to one divisible by \(p^{v+h}\). Begin with \(1!+(p-1)!\), divisible by \(p\) by Wilson's theorem. Apply this step successively at \(n=2p,3p,\ldots,p^{g+1}-p\). All these jumps have height at most \(g\), so \(f(1,p)\ge v_p((p^{g+1}-p)!)\ge p^g-1\). Taking the largest allowed \(g\) proves the claim.

For each **fixed** prime, the next jump of height \(g+1\) is not covered by this argument. Thus it does not settle [the infinite-sequence question](https://www.erdosproblems.com/404).
