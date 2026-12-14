# Erdős #677: an all-height restriction on the factorization of both blocks

**Partial theorem.** Let \(k\to\infty\), \(0\le n,\ m\ge n+k\), and suppose the two length-\(k\) blocks starting at \(n+1,m+1\) have equal LCM \(M\). Write
\[
 L=\log(m+k),\qquad D=\left\lfloor\min\{k^{1/5},\sqrt{L/\log k}\}\right\rfloor.
\]
For absolute \(C,c>0\), all but \(O(k/L+\sqrt k)\) terms in **each** block have no prime-power divisor exceeding \(\exp(CL/D)\), and hence have at least \(cD\) distinct prime factors. In each block one can find \(\gg\min(L,\sqrt k)\) consecutive terms with this property. The number of distinct prime divisors of the common LCM satisfies
\[
 \omega(M)\gg kD\gg k(\log k/\log\log k)^{1/4}.
\]
Unlike the every-term bound at superexponential heights, these conclusions cover **all heights**, but allow sparse exceptional terms. No priority claim or resolution.

We use the previously proved prime-separation lemma in §1 of *Analytic partial results on Erdős problem #677* (prime exponential sums from [Suzuki, Lemma 7](https://arxiv.org/pdf/1811.02556#page=14)). It says disjoint blocks have different prime supports for all large \(k\) when \(m\le\exp(c_0(\log k)^{3/2}/\sqrt{\log\log k})\) for some absolute \(c_0>0\). Therefore
\[
 L\gg(\log k)^{3/2}/\sqrt{\log\log k},\qquad D\to\infty,\qquad\log k=o(L).       \tag{1}
\]
This is the only use of that analytic lemma: without it the argument below applies whenever \(\log k=o(L)\), omitting the last inequality for \(\omega(M)\).

As in §1 of *Erdős #677: excluding rational alignments at every block length*, the numerator and denominator of the product ratio divide \(J_k=\operatorname{lcm}(1,\ldots,k)\). Thus \(m+1\le J_k^{1/k}(n+k)\) and \(n\asymp m\) by Chebyshev and (1). The same section gives, for a reduced exact alignment \(a(n+i)=b(m+j)\), \(1\le i,j\le k\), the bound
\[
 \log(m/k)\le1.04\max(4,a+b)\quad (m\ge100k).                          \tag{2}
\]
Neither assertion uses a finite sieve. For convenience, the core of (2) is that if there are \(\ell\) such pairs, their reduced common factors \(v=(n+i)/b=(m+j)/a\) are consecutive ending at \(z\le m\). All nonzero differences \(a(n+i)-b(m+j)\) are at most \(S=(a+b)(k-1)-ab(\ell-1)\) in modulus, so \(M\mid J_S\binom z\ell\) by matching prime powers. This gives \((k-\ell)\log(m/k)\le1.04S\). If \(b\ge2\), \(S\le(a+b)(k-\ell)\); when \(b=1\) the product-ratio bound at \(m\ge100k\) forces \(a=2\), giving \(S\le4(k-\ell)\).

## The large cross-gcd cells

Pigeonhole integer coefficient lists on all \(N=\binom{D+2}2\) monomials of degree \(\le D\) with entries from 0 to \(U=\lceil\exp(4L/D)\rceil\). There are \((U+1)^N\) lists but at most \(1+NUe^{DL}\) values at \((n,m)\); the former is larger for large \(k\). Take their nonzero polynomial difference and a primitive irreducible integer factor \(F\) vanishing at \((n,m)\). It has degree \(d\le D\) and log-height \(O(L/D)\). Here is the height check.

For a polynomial \(A\), let \(\log\mathcal M(A)\) be the torus average of \(\log|A|\) on the two unit circles. This log is additive on products, and is nonnegative for nonzero integer polynomials by applying Jensen in one variable and then to its leading coefficient in the other. A coefficient of \(A\) is bounded by \(2^{2D}\mathcal M(A)\) when each variable degree is at most \(D\): for a fixed second coordinate on the unit circle apply the univariate bound \(2^D\) times Mahler measure (expand into roots and use Jensen), take logs and average, then apply the same univariate bound to that coefficient polynomial. The original measure is at most \(NU\) by the triangle inequality, so each coefficient of \(F\) is bounded by \(2^{2D}NU\), as claimed. Here \(D^2\log k\le L\).

For any cell write \(g_{ij}=\gcd(n+i,m+j)\). Since \(F(n,m)=0\), one has \(g_{ij}\mid F(-i,-j)\). But
\[
 \log\max(1,|F(-i,-j)|)\le O(L/D)+D\log k\ll L/D.
\]
Every cell with \(g_{ij}>\exp(CL/D)\) therefore lies on \(F=0\) for sufficiently large absolute \(C\).

If \(d=1\), a line through \((n,m)\) and a marked point \((-i,-j)\) has positive slope \(a/b=(m+j)/(n+i)>1\). By (1)–(2), \(a\gg L\) and distinct grid points on this line have second coordinates separated by at least \(a\). Thus there are \(O(1+k/L)\) marked cells.

If \(d\ge2\) and \(F\) is not absolutely irreducible, all rational points lie on two distinct conjugate components, giving at most \(d^2\le k^{2/5}\) such points by Bézout. Otherwise, in degree \(d\ge2\), [Binyamini–Cluckers–Novikov, Theorem 2, equations (27) and (29)](https://arxiv.org/pdf/2302.04209#page=7) bound the number of integer points of the curve in the grid by \(O(\sqrt k)\). In detail, in degree two use (29), giving \(O(\sqrt k+\log k)\); for \(3\le d\le D\) use (27), giving \(O(d^2 k^{1/d}(\log k)^\kappa)\) for an absolute \(\kappa\). The maximum of \(d^2 k^{1/d}\) on \([3,k^{1/5}]\) is at an endpoint by differentiation, so it is \(O(k^{2/5})\). This proves the asserted cell bound.

## Consequences

A prime power dividing a term appears in some opposite term, so any term violating the prime-power bound belongs to a marked row or column. Every term has log-size \(L+O(1)\); the distinct-prime count follows for each unmarked term. Deleting the marked rows or columns cuts the corresponding block into at most \(1+O(k/L+\sqrt k)\) pieces, giving the stated long runs.

Finally assign each maximal primary factor of \(M\) to one cell where it divides both terms. The packets formed at distinct cells are pairwise coprime, and the packet at each cell divides \(g_{ij}\). The marked cells together carry log-mass \(O((k/L+\sqrt k)L)=o(kL)\). But \(\log M\ge kL-O(k\log k)\) because the product of the later block divided by its LCM divides \((k-1)!\) (count excess multiples of each prime power). Thus the unmarked cells, each carrying log-mass \(\le CL/D\), include \(\gg kD\) nonempty packets. Each requires a distinct prime. This proves the theorem.

