# A smaller exceptional set for Erdős problem #677

**Private research draft. Not a complete proof of #677.** This improves the prior logarithmic exceptional-set bound. It does not assert absolute literature priority.

Write \(P_k(t)=\prod_{i=1}^k(t+i)\) and \(M_k(t)=\operatorname{lcm}(t+1,\ldots,t+k)\).

**Theorem.** There is an absolute \(c>0\) such that the number of positive integers at most \(X\) participating as either start of a disjoint equal-length LCM collision is
\[
O\!\left(X\exp\{-c(\log X)^{1/3}(\log\log X)^{2/3}\}\right).
\]
A collision means \(m\ge n+k\) and \(M_k(m)=M_k(n)\), with \(n\ge0\) and \(k\ge1\). Allowing 0 as a counted start adds at most one.

The companion analytic note supplies two earlier facts. First, when \(k\) is sufficiently large there is no collision if \(m\le\exp(c_0(\log k)^{3/2}/\sqrt{\log\log k})\), by an application of [Suzuki, Lemma 7](https://arxiv.org/pdf/1811.02556#page=14). Second, the ratio \(P_k(m)/P_k(n)\) in an LCM collision is a ratio of two divisors of \(\operatorname{lcm}(1,\ldots,k)\). Here we recall needed details of the small-length count.

## Short lengths, and reduction to dyadic starts

Take the counted start \(s\in[Y,2Y)\) to be either \(n\) or \(m\). Set
\[
L=\log Y,\qquad B=L^{1/3}(\log L)^{2/3},\qquad
D=\lfloor 10^{-3}(L/\log L)^{1/3}\rfloor,\qquad z=Y^{1/D}.
\]
All claims below concern sufficiently large \(Y\). In particular \(D\ge1\).

For \(D_k(t)=P_k(t)/M_k(t)\) the \(p\)-valuation equals \(\sum_{p^j\le k}(\#\{i:p^j\mid t+i\}-1)\), because powers above \(k\) occur in at most one term, and powers at most \(k\) always occur. Across starts each count changes by at most one. Thus \(r=P_k(m)/P_k(n)=D_k(m)/D_k(n)\) has numerator and denominator dividing \(\operatorname{lcm}(1,\ldots,k)\le C_0 e^{2k}\) for an absolute constant. In any collision, \(m+1\le (C_0 e^{2k})^{1/k}(n+k)\). For \(k\ge.01L\) the sharper prime-number-theorem asymptotic for the LCM (log LCM asymptotic to k) makes the bound at most \(4(n+k)\). If \(k<Y^{1/20}\) and either start is in \([Y,2Y)\), both starts are \(O(Y)\).

For \(2\le k<.01L\) we have \(n,m\asymp Y\) by the same inequality. Put \(t=n+(k+1)/2,\ t'=m+(k+1)/2\). The centered product is \(t^k G(t)\), where \(G(t)=\prod_{a>0}(1-a^2/t^2)\) over positive offsets \(a=i-(k+1)/2\). Then \(t'/t=r^{1/k}+O(k^2/Y^2)\), since \(G(t)=\exp(O(k^3/Y^2))\). The slopes \(t'/t\) have denominators \(O(Y)\), hence are spaced by \(\gg Y^{-2}\). Each ratio \(r\) permits \(O(k^2)\) slopes. A fixed slope \(\lambda>1\) gives at most one pair for each \(r\): the ratio at that slope is
\[
\lambda^k\prod_{a>0}\left(1+\frac{a^2(1-\lambda^{-2})}{t^2-a^2}\right),
\]
strictly decreasing in \(t\). Therefore the count summed over \(2\le k<.01L\) is \(O(Y^{0.05})\); \(k=1\) is trivial. Lengths \(k\ge Y^{1/20}\) are excluded by the previous large-length theorem, since \(m=O(Y+k)=O(k^{20}+k)\).

## Determinant argument for \(.01L\le k\le \exp B\)

Suppose that at least \(.9k\) terms of the block starting at \(s\) have a prime divisor \(p>z\). If there is a collision, choose one such prime for every qualifying term and match it to a term of the other block. The primes are distinct since \(p>z>k\), and give distinct cells \((-i,-j)\) of the grid \([-k,-1]^2\) with
\[
p\mid n+i,\qquad p\mid m+j .
\]
The starts are bounded by \(13Y\).

Select exactly \(r_0=20D^2\) of these cells (possible since \(D^2=o(k)\)), and consider all \(N=(10D+1)(10D+2)/2\) monomials of total degree at most \(10D\). The integer polynomials with coefficients in \([0,k^{20D}]\) have more than \(k^{20DN}\) possibilities. For each cell, the evaluation takes fewer than \(k^{31D}\) values, since the modulus of a value is at most \(Nk^{30D}\). Since \(20N>31r_0\), two coefficient lists give the same evaluations on all selected cells. Subtract to obtain a nonzero polynomial \(H\) of degree at most \(10D\), coefficient height at most \(k^{20D}\), and vanishing on the selected cells.

Each selected prime divides \(H(n,m)\), so their product exceeds \(z^{20D^2}=Y^{20D}\) and divides that value. But \(|H(n,m)|\le Nk^{20D}(13Y)^{10D}<Y^{11D}\). Thus \(H(n,m)=0\). Take a primitive integer irreducible factor \(C\) of \(H\) vanishing at \((n,m)\). By the elementary Mahler measure bounds its coefficient height is at most \(2^{20D}M(C)\le 2^{20D}M(H)\le2^{20D}Nk^{20D}\le k^{22D}\). Here multiplicativity and the fact that nonzero integer polynomials have Mahler measure at least 1 give \(M(C)\le M(H)\); the coefficient estimate follows from the one-variable coefficient bound applied successively in each variable. For **all** the matched cells,
\[
|C(-i,-j)|\le Nk^{32D}<Y^{1/D}=z
\]
because \(33D^2 B<L\). Since their respective \(p>z\) divide \(C(-i,-j)\), every matched cell lies on \(C=0\).

If \(C\) has degree \(d\ge2\), [Binyamini–Cluckers–Novikov, Theorem 2(27)](https://arxiv.org/abs/2302.04209) bounds the number of its integer grid points by \(O(d^2k^{1/d}(\log k)^\kappa)=o(k)\), uniformly. Indeed \(d^2 k^{1/d}\) is maximized at an endpoint of \([2,10D]\). For the endpoints after division by \(k\), the functions \(k^{1/d-1}(\log k)^\kappa\) are decreasing for all \(k\ge.01L\) once \(L\) is large; at \(.01L\) both bounds tend to zero even with the factor \(D^2=O((L/\log L)^{2/3})\) for \(d=10D\). If working with a version for geometrically irreducible curves, the non-geometrically-irreducible rational case has at most \(d^2\) rational points by Bézout on two distinct conjugate factors. If \(d=1\), more than \(.9k\) grid points force the primitive integral step along the line to have max norm 1. A horizontal or vertical line through the negative grid cannot contain the nonnegative point \((n,m)\). A slope \(-1\) line has negative coordinate sum; a slope \(1\) line through the grid has absolute coordinate difference at most \(k-1\). Neither can contain \((n,m)\) either. Both cases contradict a collision.

Consequently, in this range any participating start must have at least \(0.1k\) \(z\)-smooth terms in its first \(k\) positions. A one-sided maximal covering argument shows the number of such starts, simultaneously for \(k\le\exp B\), is at most \(30\Psi(3Y,z)\): choose one violating interval per start, greedily select a longest remaining interval and discard all intersecting it. At most three times its length many starts are charged to each selected interval, and the intervals are disjoint. For the smooth count use Rankin with \(\eta=\log D/(2\log z)\), so
\[
\Psi(3Y,z)\le (3Y)^{1-\eta}\prod_{p\le z}(1-p^{-1+\eta})^{-1}.
\]
The Euler product has log \(O(\log\log z+\sqrt D\log D)\): bound its terms beyond first order absolutely, and use \(e^{\eta\log p}-1\le \eta\sqrt D\log p\) and \(\sum_{p\le z}(\log p)/p\ll\log z\). The negative term \(-\eta\log(3Y)\) is at most \(-\frac12D\log D\), so this is \(O(Y e^{-c_1B})\).

## The range \(\exp B<k<Y^{1/20}\)

Test the geometric prefix lengths \(h=\lfloor\lfloor \exp B\rfloor(1.05)^j\rfloor\le Y^{1/20}\). For each prefix, apply [Matomäki–Radziwiłł II, Theorem 1.7](https://arxiv.org/pdf/2007.04290#page=7) to the indicator of \(Y^{.55}\)-smooth numbers, with constant parameters \(\rho=.1,\delta=.0009\). The long-interval density of numbers with a prime factor greater than \(Y^{.55}\) is \(-\log(.55)+o(1)\), by counting unique such factors via prime reciprocals. Outside \(O(Yh^{-.00006}+Y^{1-c_2})\) starting points, more than \(0.58h\) terms in that prefix have a prime factor exceeding \(Y^{.55}\). Summing the exceptional counts geometrically gives \(O(Y\exp(-c_3B))\). At every surviving start and every \(k\) in the range, the largest tested prefix of length at most \(k\) provides more than \(0.53k\) such terms.

In a collision match them by their distinct large primes to terms of the opposite block, earlier terms denoted by \(x_i\), later terms by \(y_i\). The matches are distinct on each side because all terms are \(O(Y)\), less than a product of two such primes. Each \(x_i y_j-x_j y_i\) is divisible by the two associated primes, but is \(O(Yk)=o(Y^{1.10})\), so it vanishes. Hence all ratios \(x_i/y_i\) equal a reduced fraction \(a/b<1\), and \(b\ge2\) divides more than \(0.53k\) distinct terms in the later block. That is impossible. This argument works whether the counted start is earlier or later.

The dyadic bounds for both roles sum to \(O(X\exp(-cB_X))\) for \(B_X=(\log X)^{1/3}(\log\log X)^{2/3}\), for example by separating \(Y<\sqrt X\) from larger dyadic \(Y\). This proves the theorem. The method still requires a supply of rough terms at the contested intermediate lengths. It neither excludes every exceptional start nor produces a counterexample.


## A companion assertion for prime supports of the later block

The same exceptional rate holds for later starts \(m\) if the collision condition is weakened to \(\operatorname{rad} P_k(n)=\operatorname{rad} P_k(m)\) and \(k\ge2\), where \(\operatorname{rad} v=\prod_{p\mid v}p\). It is not asserted here for the earlier start. The large-, intermediate-, and determinant-range proofs already depend only on prime supports when \(s=m\), so \(n\le m<2Y\). For the determinant range we may lower the minimum length to \(H_0=\lfloor .001 L/\log L\rfloor\), since its conditions \(D^2=o(k)\) and the uniform grid bound still hold. It remains to handle \(2\le k<H_0\).

Put \(G_m=P_k(m)/\operatorname{rad}P_k(m)\), \(e_p=\max_{m<i\le m+k}v_p(i)\), and \(Q=\prod_p p^{\lfloor e_p/2\rfloor}\). The above valuation formula for \(D_k(m)\) shows \(D_k(m)\mid(k-1)!\), since for each \(p^j\le k\) there are at most \(1+\lfloor(k-1)/p^j\rfloor\) multiples. Thus \(G_m\le (k-1)!\,Q^2\). If \(G_m>Y^{.04}\), then \(Q>Y^{.018}\) because \((k-1)!\le Y^{.001}\).

If any prime-power factor \(d=p^{\lfloor e_p/2\rfloor}\) of \(Q\) is at least \(Y^{.005}\), then one term of the later block has square divisor \(d^2\). Counting over all integers \(Y^{.005}\le d\le\sqrt{3Y}\) and the \(k\) positions gives \(O(k(Y^{.995}+\sqrt Y))\) starts. Otherwise take whole prime-power factors of \(Q\) until their product \(q\) first reaches \(Y^{.005}\), so \(Y^{.005}\le q\le Y^{.01}\). For each \(p^a\parallel q\) one term is divisible by \(p^{2a}\). The \(k^{\omega(q)}\) assignments of primes to term positions give at most that many residue classes of \(m\bmod q^2\) by the Chinese remainder theorem. Summing bounds the number of starts by
\[
O\!\left(Y\sum_{Y^{.005}\le q\le Y^{.01}}\frac{k^{\omega(q)}}{q^2}\right)
\le O\!\left(Y^{.9975}\prod_p\left(1+\frac{k}{p^{3/2}-1}\right)\right)
=Y^{.9975+o(1)},
\]
where \(\omega(q)\) counts distinct prime factors and \(k=O(L/\log L)\). Union over short lengths preserves a power saving.

For remaining \(m\), if the supports coincide, \(P_k(m)/P_k(n)=G_m/G_n>1\). There are at most \(Y^{.08}\) possibilities for this ratio \(r\), and \(n\gg Y^{.96}\) since \(r\le Y^{.04}\). The centered-product argument gives \(|t'/t-r^{1/k}|\ll k^2Y^{-1.88}\); thus there are \(O(k^2Y^{.12})\) possible slopes per ratio and one pair each. The total short-length count has a power saving and is absorbed in the stated bound.

**Literature scope.** The [listed problem](https://www.erdosproblems.com/677) is pointwise and covers every length. Prior work includes [Balasubramanian–Shorey–Waldschmidt](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/ActaMathHungar54-1989.pdf) on equal prime supports and [this manuscript](https://aixiv.online/abs/2612.03214) on fixed lengths five and six. The two exceptional-set results here are not the same as either. Absolute priority has not been established.

