# Erdős #404: a linear logarithmic jump range

**Research draft.** This is a finite, growing-prime result, not a solution at any one fixed prime. No priority claim is made.

### Theorem

There are absolute constants \(c,c'>0\) such that for every sufficiently large real \(Y\), every prime \(p\ge Y\) and every integer \(h\ge1\) with
\[
 q=p^h\le Y^{\lfloor c\log Y\rfloor},
\]
the subset sums of \(b_j=(-1)^j/j!\bmod q\), \(\sqrt Y\le j<Y\), cover every residue modulo \(q\). In particular
\[
 f(1,p)\ \ge\ \exp(c'(\log p)^2),
\]
where \(f(1,p)\) is the supremum of the valuations of finite sums of distinct factorials starting with \(1!\).

All logs are natural unless indicated. We first prove that the factorial recurrence forces a large total logarithmic cost in each dyadic band of indices. A seed collection of bands supplies a large support, of density at least \(\exp(-O(\log q/\log Y+1))\), using a volume bound rather than full torus coverage. Further bands force growth until the density exceeds one half. Two disjoint collections give full coverage.

## 1. Carry patterns with small logarithmic cost

Put \(L=\log Y\), \(g=\lceil\log q/L\rceil\le \lfloor cL\rfloor\), \(H=10g\). Take an absolute constant \(B\ge1\) to be chosen sufficiently large in Section 2; thereafter \(c>0\) is sufficiently small depending on \(B\). In each dyadic band \(N\le j<2N\), \(\sqrt Y\le N\), \(2N\le Y\), write \(z_j=z_j(t)\) for the centered representative of \(t b_j/q\bmod1\), for \(t\ne0\bmod q\). With \(q_0=q/\gcd(t,q)\), the integer \(X_j=q_0z_j\) is prime to \(p\), and \(q_0\le q\le N^{2g}\). The carries \(c_i=i z_i+z_{i-1}\) are integers by the factorial recurrence. We will show, uniformly for all such bands and characters, that
\[
 \sum_{N\le j<2N}\log(1+N|z_j|)\ \ge\ BN/20,\qquad
 \sum_{N\le j<2N}\min(|z_j|,g/N)\ \ge\ 1/66. \tag{1}
\]

For each \(N+H\le j<2N\) take its ordered pattern \((c_j,c_{j-1},\ldots,c_{j-H+1})\). A small pattern is one with \(\sum_{i=j-H+1}^j\log(1+|c_i|)\le BH\). The total number of such integer patterns is at most
\[
 e^{2BH}\left(\sum_{n\in\mathbb Z}(1+|n|)^{-2}\right)^H
 \le N^{1/300}
\]
by choosing \(c\) sufficiently small. Every such pattern has \(\sum |c_i|\le H e^{BH}<N^{1/4}\).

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

First scale the columns to \(u^a,\ u^b X_j/q_0\), respectively, with \(u=j/N\). For each column, all divided differences of orders \(0\) through \(m-1\) at distinct nodes among the chosen \(u\)'s have size \(\exp(O(g))\) or smaller. Indeed, the analytic functions \(u^a\) and \(u^b R(Nu)\) are bounded by \(\exp(O(g))\) on the complex \(1/2\)-neighborhood of \([1,2]\): every denominator factor has magnitude at least \(N/2-H>N/3\), and \(\sum |d_s|< N^{1/4}\). The bound follows by Cauchy's derivative estimate on disks of radius \(1/3\) and the real divided-difference mean value formula (order \(k\) divides the derivative by \(k!\)). For the error terms \(u^b\epsilon_j\), the order-\(k\) divided difference has absolute value at most \((k+1)2^g N^{k-H}\), by the explicit sum formula and separation \(1/N\).

Replacing successive rows by the divided differences on successive initial segments divides the determinant by the Vandermonde product. This product has magnitude at most \((D/N)^{\binom m2}\). Bounding the remaining determinant by the expansion in permutations and undoing the column scaling gives the original determinant an absolute bound
\[
 \begin{aligned}
 q_0^g N^{\binom{5g}2+\binom g2}
    (D/N)^{\binom{6g}2}\exp(O(g^2))
 &=q_0^g N^{-5g^2}D^{\binom{6g}2}\exp(O(g^2))\\
 &\le N^{(2-5+18/20)g^2}\exp(O(g^2))<1,
 \end{aligned}
\]
using \(q_0\le N^{2g}\). Integrality proves the assertion.

All full minors therefore vanish modulo \(p\). When there are at least \(6g\) such endpoints, there are polynomials \(A,B\) (local notation only) over \(\mathbb F_p\), not both zero, with \(\deg A<5g,\ \deg B<g\) and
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
At least \(N/2\) endpoints therefore have logarithmic cost greater than \(BH\). Since
\[
 \log(1+|c_i|)\le 2\log(1+N|z_i|)+\log(1+N|z_{i-1}|),
\]
and each carry occurs at most \(H\) times, the first estimate in (1) follows. For each such endpoint the sum of absolute carries exceeds \(BH\ge g\), so the sum of \(|z_i|\) over its underlying \(H+1\) positions is at least \(g/(2N+1)\). Clipping each summand at \(g/N\) preserves this lower bound. Each position occurs at most \(H+1\le11g\) times. This proves (1).

## 2. A uniform log-growth lemma

Let \(A_0\) be any nonempty subset of \(\mathbb Z/q\). Adjoin all subset sums from one band \(J=[N,2N)\cap\mathbb Z\), writing \(A_S=A_0+\{\sum_{j\in U}b_j:U\subseteq S\}\) for \(S\subseteq J\). We claim
\[
 |A_J|\le q/2\quad\Longrightarrow\quad
 \Delta:=\log|A_J|-\log|A_0|\ge1. \tag{2}
\]
To prove it, set \(F(S)=\log|A_S|\). For independent inclusion with probability \(\theta\) write \(P(\theta)=\mathbb E_\theta F(S)\). Differentiating its multilinear extension along the diagonal gives
\[
 P'(\theta)=\mathbb E_\theta\sum_{j\in J}
 [F(S\cup\{j\})-F(S\setminus\{j\})].
\]
Integrating on \([0,1]\) gives \(\Delta\), so for some \(S\) the sum is at most \(\Delta\). Fix \(A=A_S\) and let \(\delta_j=|(A+b_j)\setminus A|/|A|\). If \(j\notin S\), then the bracket is \(\log(1+\delta_j)\ge\delta_j/2\). If \(j\in S\), with \(A_-=A_{S\setminus\{j\}}\), we have \(A=A_-\cup(A_-+b_j)\) and
\[
 |(A+b_j)\setminus A|\le |(A_-+2b_j)\setminus(A_-+b_j)|=|A|-|A_-|.
\]
Hence in this case \(\delta_j\le\log(|A|/|A_-|)\). Altogether \(\sum_j\delta_j\le2\Delta\).

Write \(e(u)=\exp(2\pi i u)\) and give \(t\bmod q\) probability proportional to \(|\sum_{a\in A} e(ta/q)|^2\). Its mass at zero is \(|A|/q\le1/2\). For each integer \(n\ge0\),
\[
 \mathbb E_t e(nz_j(t))=|A\cap(A+nb_j)|/|A|\ge 1-n\delta_j
\]
by orthogonality and the symmetric-difference triangle inequality. Use \(z_j(0)=0\). Conditioning on \(t\ne0\) henceforth, the expected real part is at least \(1-2n\delta_j\). For \(0<u\le1/2\), average over \(0\le n<k=\lceil1/u\rceil\). Whenever \(|z_j(t)|\ge u\), the absolute value of that geometric average is at most \(1/(2ku)\le1/2\). It follows that
\[
 \Pr(|z_j(t)|\ge u\mid t\ne0)\le \min(1,C_1\delta_j/u).
\]
In particular \(\mathbb E\sqrt{|z_j|}\le C_2\sqrt{\delta_j}\), by integrating \(\min(1,C_1\delta_j/s^2)\) over \(s>0\). As \(\log(1+x)\le2\sqrt x\), Cauchy–Schwarz gives
\[
 \mathbb E\sum_{j\in J}\log(1+N|z_j|)\le C_3 N\sqrt{\Delta}.
\]
All constants here are absolute. Choosing \(B>20C_3\) makes the first part of (1) imply (2).

## 3. A large seed support

The complete dyadic bands can be divided into four disjoint groups, each of at least \(L/10\) bands, for sufficiently large \(Y\). On any one group we show the subset sums have size at least \(q\exp(-C_4 g)\) for an absolute \(C_4\). In this section \(j\) ranges only over this group's indices.

### 3.1. Restricting the large spectrum

Write \(z_j(t)=z_j\) to show the dependence on \(t\), and \(e(u)=\exp(2\pi i u)\). Partition the indices of the bands independently and fairly into \(A,D\) (unrelated to the preceding polynomials). There exists a partition simultaneously satisfying the following for all nonzero \(t\):

* In each band the clipped sum on \(A\) is at least \(1/300\).
* If \(E(t)=\sum_j z_j(t)^2\ge100\log q\), the energy on \(D\) is at least \(E(t)/4\).

For weights in \([0,1]\) of total \(W\), the probability of retaining less than \(W/4\) is at most \(\exp(-W/16)\) by the multiplicative Chernoff bound. Apply this to the clipped weights multiplied by \(N/g\), and to \(4 z_j(t)^2\). The total failure probability is bounded by
\(q(\log_2 Y)\exp(-\sqrt Y/(1056g))+q\exp(-25\log q)=o(1)\).
Fair independent subset selection on \(D\) therefore has Fourier magnitude at most \(q^{-50}\) on the high-energy characters by \(|\cos(\pi z)|\le e^{-2z^2}\) for \(|z|\le1/2\).

Deleting up to \(Y^{2/5}\) coordinates from \(A\) loses at most \(gY^{-1/10}\) of the total clipped sum. On the remaining set \(I\), for every nonzero \(t\),
\[
 \sum_{j\in I}|z_j(t)|\ge M:=L/4000. \tag{3}
\]

Let \(T\) be the nonzero low-energy characters, \(E(t)<100\log q\). If \(T\) is empty, \(D\) alone suffices by Fourier inversion. Otherwise set \(\eta=Y^{-1/20}\). While some \(t\in T\) has a surviving coordinate with \(|z_j(t)|>\eta\), record \(t,j\) and delete all coordinates \(i\) with \(|z_i(t)|>\eta^2\). Each step costs at most \(100(\log q)\eta^{-4}\) coordinates. There are at most \(\lfloor\log_2 q\rfloor\) steps: otherwise, among the first \(\lfloor\log_2 q\rfloor+1\) recorded characters two different subsets would have equal sum modulo \(q\). In their signed difference take the last nonzero term. At its recorded coordinate it contributes a value of absolute magnitude between \(\eta\) and \(1/2\), while earlier contributions total at most \((\log_2 q)\eta^2<\eta/2\) in absolute value. They cannot sum to an integer. Thus the deletion cost is \(O(Y^{1/5}(\log q)^2)=o(Y^{2/5})\).

The surviving vectors \(x_t=(z_j(t))_{j\in I}\), \(t\in T\), span a real space \(V\) of dimension \(r\le50g\). Otherwise take \(50g\) independent vectors and all combinations with coefficients from 0 through \(\lfloor Y^{1/40}\rfloor\). There are more than \(q\) combinations. Two represent the same character; their difference is integral of sup norm at most \(50g Y^{1/40}\eta<1\), contradicting independence. The integer span \(\Lambda\) of the vectors is a full lattice in \(V\), being contained in \(q^{-1}\mathbb Z^I\). Every nonintegral lattice vector is coordinatewise congruent modulo one to some nonzero character vector, so has \(\ell^1\) norm at least \(M\) by (3). If a nonzero integral lattice vector has smaller norm, delete its support and project onto the remaining coordinates. This strictly reduces dimension and costs fewer than \(M\) coordinates. Repeat. The additional cost is at most \(50gM=o(Y^{2/5})\), so (3) remains true. At the end no \(x_t\) vanishes, \(\|x_t\|_\infty\le\eta\), and the minimum nonzero \(\ell^1\) lattice norm is at least \(M\).

By choosing \(c\) small, \(M\ge r\). Distinct \(t\in T\) give distinct \(x_t\), since every retained \(b_j\) is a unit and at least one index remains.

### 3.2. An approximate transference lemma

Let \(V\) be an \(r\)-dimensional real vector space with a full lattice \(\Lambda\), and \(\mathcal K\) a symmetric convex unit ball. Suppose the minimum nonzero lattice norm is at least \(r\). Then the image of \(\tfrac12\mathcal K^\circ\) in \(G=V^*/\Lambda^*\) has Haar probability at least \(\exp(-C_5r)\) for an absolute \(C_5\). Here \(\Lambda^*\) denotes the integer-valued dual and \(\mathcal K^\circ\) the polar.

Indeed choose Euclidean coordinates by [Milman's ellipsoid theorem, as stated in Bobkov, Theorem 1.1](https://www-users.cse.umn.edu/~bobko001/papers/2011_Contemp.%20Math.On.Milman%27s.ellipsoids.pdf), so the Euclidean ball \(E\) is covered by \(C_6^r\) translates of \(\mathcal K\), and the Euclidean dual ball \(E^\circ\) by \(C_6^r\) translates of \(\mathcal K^\circ\). To see this from the theorem's volume formulation, take a maximal packing of disjoint interiors of translates of \(\mathcal K/2\) centered in \(E\); their number is at most \(2^r|E+\mathcal K|/|\mathcal K|\le C_6^r\), and doubling yields a cover. The polar argument is identical.

For \(s\ge1\), one has
\[
 \#(\Lambda\cap sr E)\le C_6^r(1+2s)^r.
\]
Indeed cover \(sr E\) by translates of \(sr\mathcal K\), and in each use that the interiors of the balls \(r\mathcal K/2\) around the lattice points are disjoint. Now reduce a centered Gaussian of covariance \(I_r/(16r)\) in \(V^*\) modulo \(\Lambda^*\); its density \(w\) with respect to normalized Haar measure satisfies
\[
 \int_G w^2=\sum_{\lambda\in\Lambda}\exp(-\pi^2|\lambda|_2^2/(4r))
 \le \sum_{a=0}^{\infty} [C_6(3+2a)]^r\,e^{-\pi^2 a^2r/4}
 \le e^{C_7 r}
\]
by the Gaussian Fourier transform and Parseval, counting shells \(ar\le|\lambda|_2<(a+1)r\). At least \(3/4\) of the original Gaussian lies in \(E^\circ/2\) by Markov's inequality, since its expected squared length is \(1/16\). Hence some translate of \(\tfrac12\mathcal K^\circ\) has projected Gaussian mass at least \((3/4)C_6^{-r}\). Cauchy–Schwarz and translation invariance of Haar measure prove the lemma.

### 3.3. Binary rounding on a positive-measure subset

Apply this lemma to the inherited \(\ell^1\) unit ball \(\mathcal K\) of the final space \(V\). Under the restriction map \(\pi:\mathbb R^I\to V^*\), the centered cube \([-1,1]^I\) maps onto \(\mathcal K^\circ\) by Hahn–Banach. Thus the image \(S\) of \([0,1]^I\) modulo \(\Lambda^*\) has Haar measure \(\sigma\ge e^{-C_5r}\).

Choose a basis \(v_1,\ldots,v_r\) from the coordinate evaluation functionals of largest absolute determinant. Every coordinate evaluation has coefficients of absolute value at most one in this basis by determinant replacement. For each \(y\in S\), lift it to a point of \(\pi([0,1]^I)\), then take an extreme point of the cube fiber. At most \(r\) coordinates are fractional, since otherwise there is a nonzero kernel direction supported on these coordinates, allowing perturbation both ways. Rounding them gives a binary vertex \(u(y)\) with image
\[
 R(y)=y+\sum_{i=1}^r h_i v_i\quad\text{in }G,\qquad |h_i|\le r.
\]
One may choose the first admissible binary vertex in a fixed ordering: admissibility is closed for each vertex by compactness of the possible errors, so this choice is measurable.

If \(F\) is a trigonometric polynomial with frequencies among \(\{x_t:t\in T\}\subset\Lambda\), its directional derivatives \(D_i\) along \(v_i\) have \(L^2(G)\) norm at most \(2\pi\eta\|F\|_2\), by Parseval and \(|v_i(x_t)|\le\eta\). The same bound iterates for all mixed derivatives. Expanding \(F\) into its absolutely convergent Taylor series and applying the triangle inequality in \(L^2\) gives
\[
 \left\|\sup_{|h_i|\le r}\left|F\left(y+\sum_i h_i v_i\right)\right|\right\|_2
 \le \exp(2\pi r^2\eta)\|F\|_2\le2\|F\|_2.
\]
Indeed each multi-index \(\alpha\) contributes at most \((2\pi r\eta)^{|\alpha|}\|F\|_2/\alpha!\). Thus
\[
 \left|\sigma^{-1}\int_S F(R(y))\,dy\right|\le2\sigma^{-1/2}\|F\|_2.
\]
Taking \(F(y)=\sum_{t\in T}a_t e(y(x_t))\), its norm equals \((\sum |a_t|^2)^{1/2}\) by distinctness of the frequencies. By duality the distribution \(\mu\) of \(\sum_j u_j(y)b_j\bmod q\) for \(y\) uniform on \(S\) satisfies
\[
 \sum_{t\in T}|\widehat\mu(t)|^2\le 4/\sigma,
\]
since evaluating the character \(x_t\) at \(R(y)\) gives \(e(t\sum_j u_j(y)b_j/q)\).

Convolving with the independent fair subset sum on \(D\) gives a probability \(\nu\) on subset sums of the group of bands, with \(\sum_{t\bmod q}|\widehat\nu(t)|^2\le1+4/\sigma+q^{-99}\le\exp(C_4g)\), using \(r\le50g\). Finite Parseval and Cauchy–Schwarz yield support size \(\ge q\exp(-C_4g)\), as claimed.

## 4. Full coverage and the factorial consequence

Start with the first group as a seed and add the bands of the second group one at a time. If the final support has size at most \(q/2\), (2) forces its log size to be at least
\[
 \log q-C_4g+L/10>\log q
\]
for sufficiently small fixed \(c\), since \(g\le cL\). This is impossible. The third and fourth groups similarly give support of size greater than \(q/2\). The two supports have full sumset by the pigeonhole principle and use disjoint indices, proving the theorem's coverage assertion.

For the final application take \(Y=p\) and \(g=\lfloor c\log p\rfloor\), so the coverage is available through \(p^g\). If \(n\) is a positive multiple of \(p\) and \(h=v_p(n)\le g\), the \(p\) factorials indexed from \(n-p\) through \(n-1\) all have the same valuation \(v=v_p((n-1)!)\). After division by \(p^v\), the ratio of the term at \(n-1-j\) to the last term is
\[
 \prod_{i=1}^j(n-i)^{-1}\equiv(-1)^j/j!\pmod{p^h}.
\]
Projecting coverage modulo \(p^g\) to \(p^h\), we may therefore extend any incoming sum divisible by \(p^v\) to one divisible by \(p^{v+h}\). Begin with \(1!+(p-1)!\), divisible by \(p\) by Wilson's theorem. Apply this step successively at \(n=2p,3p,\ldots,p^{g+1}-p\). All these jumps have height at most \(g\), so \(f(1,p)\ge v_p((p^{g+1}-p)!)\ge p^g-1\). Taking the largest allowed \(g\) proves the claim.

For each **fixed** prime, the next jump of height \(g+1\) is not covered by this argument. Thus it does not settle [the infinite-sequence question](https://www.erdosproblems.com/404).
