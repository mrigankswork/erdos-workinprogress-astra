# Erdős #404: initial gates and almost-all-prime coverage

**Research addendum, not a fixed-prime solution.** This uses the uniform coverage theorem of *Determinant bounds for factorial carries and exact torus quadrature* in §§1–2. Section 3 gives an independent, elementary theorem modulo a prime. Logs are natural except for \(\log_2\). No priority claim.

## 1. Exact first-gate dichotomy

For a large prime \(p\) put
\[
 g=g(p)=\left\lfloor c\frac{\log p}{\log\log\log p}\right\rfloor,\qquad Q=p^{g+1},
\]
where \(c>0\) is the sufficiently small constant from the companion proof. For any positive starting index \(a\), let \(m=p(\lfloor a/p\rfloor+1)\), \(v=v_p(a!)\), \(h=v_p(m)\), and \(r=m-a-1\). Define
\[
 \kappa=\max_{S\subseteq\{a+1,\ldots,m-1\}}
 \min\left(h,v_p\left(1+\sum_{s\in S}s!/a!\right)\right).
\]
If \(\kappa<h\), then \(f(a,p)=v+\kappa\) exactly: factorials from \(m!\) onward vanish modulo \(p^{v+h}\). If \(\kappa=h\), put \(N=Q(\lfloor m/Q\rfloor+1)\). Then \(f(a,p)\ge v_p((N-1)!)\): after the initial sum reaches \(v+h=v_p(m!)\), the full blocks for \(m+p,m+2p,\ldots,N-p\) have jumps at most \(g\), so Section 4 of the companion proof applies. In particular, for \(1\le a<Q\), successful ignition implies \(f(a,p)\ge p^g-1\).

Write
\[
 D(p)=\frac{\#\{1\le a<Q:f(a,p)<p^g-1\}}{Q-1}.
\]
We prove, with absolute positive constants,
\[
 \frac{\log p}{p\log\log p}\ll D(p)\ll
 \frac{\exp(C\sqrt{\log p\,\log\log\log p})}{p}.
\]
For a set of primes of relative density one the tighter bounds are
\[
 D(p)\asymp\frac{\log p}{p}.
\]

## 2. Uniform bounds

The companion argument applies at any sufficiently large real scale \(Y\le p\): for any \(h\ge1\) with \(p^h\le Y^{g(Y)}\), where \(g(Y)\) uses the same formula as \(g(p)\), the subset sums of \(b_j=(-1)^j/j!\), \(\sqrt Y\le j<Y\), cover every residue modulo \(p^h\). Indeed replace the scale \(p\) in Sections 1–3 by \(Y\), use the complexity parameter \(g(Y)\) and modulus \(q=p^h\). The denominator estimate \(q_0\le q\le Y^{g(Y)}\le N_{\rm band}^{2g(Y)}\), the union bound and the rank pigeonhole only need the upper bound on \(q\); the primitive denominator and polynomial-root arguments still use the actual prime \(p\), with all indices below \(p\). The high-energy error still sums to at most \(q^{-49}\).

Take \(Y=\exp(C\sqrt{\log p\,\log\log\log p})\), with \(C\) sufficiently large, so \(Y^{g(Y)}\ge p\). If \(h=1\) and \(r\ge Y\), the terms indexed \(m-1-j\) for \(\sqrt Y\le j<Y\) are available and their ratios to \((m-1)!\) after removing the common power of \(p\) are \(b_j\bmod p\). Thus ignition succeeds. The fractions of starts with \(h>1\) or with \(r<Y\) are \(O(1/p)\) and \(O(Y/p)\), respectively.

Conversely for \(r\ge2\) and \(er!<p\) the first gate fails modulo \(p\). Indeed the normalized initial sum has an integer representative
\[
 1+\sum_{i\in S'}(-1)^i\frac{r!}{(r-i)!},\qquad S'\subseteq\{1,\ldots,r\},
\]
of absolute value \(<er!\), nonzero because it is \(1\bmod r\). Thus \(f(a,p)=v\). Restrict to \(a\le Q/2\), where \(v\le a/(p-1)<p^g-1\) for large \(p\). There are \(\gg\log p/\log\log p\) such \(r\) per full block, proving the lower bound.

## 3. Short coverage modulo almost all primes

**Claim.** Fix \(0<\varepsilon<1\). For \(X\) large, \(L=\log X\), \(R=\lceil(2+\varepsilon)\log_2 X\rceil\), the subset sums of \(b_j\), \(2\le j\le R\), fill \(\mathbb F_p\) for all but \(o(X/\log X)\) primes \(p\in[X,2X]\). Constants in this section may depend on \(\varepsilon\).

Split the integer indices \(2,\ldots,R\) at \(\lfloor R/2\rfloor\), including this index in the first interval. We show that in each interval the subset-sum set has size greater than \(p/2\); their sum then fills the field.

**Seed.** Use the first \(d_0=\lceil(1+\varepsilon/4)\log_2 X\rceil\) indices of each interval. If the last index is \(b\), multiply these terms by \(b!\) to get signed integers with magnitudes \(b!/j!\) increasing by factors at least two in reverse order. The largest magnitude in any nonempty signed difference strictly exceeds the sum of the smaller ones (finite geometric sum), so the \(2^{d_0}\) subset sums are distinct over the integers. Every nonzero difference has magnitude at most \(2R^{d_0}\), hence has \(O(\log L)\) prime divisors in \([X,2X]\). For a uniform prime in that interval, the average probability that two independent uniform subsets coincide modulo \(p\) is therefore at most
\[
 2^{-d_0}+O(L\log L/X).
\]
The first term is the diagonal probability. This uses the prime number theorem, or just \(\gg X/L\) primes in the interval. Multiplication by \(b!\) is invertible. By Markov and Cauchy–Schwarz, for all but \(o(X/L)\) primes both seed supports have size at least \(p/L^3\): a smaller support forces collision probability \(>L^3/(2X)\).

**One common character for many small shifts.** Fix one interval and let \(J\) be the contiguous tail after its seed, of length \(M\asymp L\), with all indices \(\asymp L\). Suppose the final subset-sum set has at most \(p/2\) elements. Starting with the seed support, adjoin the first \(s=\lfloor M/20\rfloor\) terms of a uniform random permutation of \(J\), one at a time, replacing \(A\) by \(A+\{0,b_j\}\). The total increase of \(\log|A|\) is at most \(3\log L\) in every ordering. At some step and some history before that step, the conditional average log increase over the uniformly remaining choices is therefore at most \(3\log L/s\). Fix this common set \(A\). By Markov, at least \(95\%\) of the remaining choices have log increase at most \(60\log L/s\). Hence at least \(90\%\) of the original tail indices satisfy
\[
 |A\cup(A+b_j)|\le (1+\delta)|A|,\qquad
 \delta=120\log L/s=o(1).
\]
For each such index and \(0\le n\le k=\lfloor1/(100\delta)\rfloor\), the triangle inequality for symmetric differences gives \(|A\cap(A+nb_j)|\ge(1-k\delta)|A|\).

Write \(e(u)=\exp(2\pi i u)\) and \(z_j(t)\) for the centered representative of \(t b_j/p\bmod1\). Give \(t\) probability proportional to \(|\sum_{x\in A}e(tx/p)|^2\), **the same distribution for every index**. Its mass at zero is \(|A|/p\le1/2\) by Parseval. Orthogonality shows that \(\mathbb E_t e(nz_j(t))=|A\cap(A+nb_j)|/|A|\). Conditioned on \(t\ne0\), the expectation of the real part averaged over \(0\le n\le k\) is thus at least \(1-2k\delta\ge0.98\). When \(|z_j(t)|\ge1/(k+1)\), the geometric series gives
\[
 \left|\frac1{k+1}\sum_{n=0}^k e(nz_j(t))\right|
 \le [2(k+1)|z_j(t)|]^{-1}\le 1/2.
\]
Hence for each cheap index the conditional probability of this event is at most \(0.04\). Averaging the number of good indices over that one distribution yields a nonzero \(t\) with
\[
 |z_j(t)|<1/(k+1)\ll\log L/L
 \quad\text{on at least }0.86 M\text{ indices in }J.
\]

**Counting via separated fractions.** Partition \(J\) greedily into consecutive disjoint windows \(j=a,\ldots,a+d\), choosing \(d\) least with \(P=\prod_{i=a+1}^{a+d}i\ge8X^2\); discard the incomplete final window. Uniformly \(d\sim2L/\log L\), so the discarded tail has length \(o(M)\). Some window has at least \(80\%\) good indices for the common character. Abbreviate \(z_j=z_j(t)\). The integers
\[
 c_i=i z_i+z_{i-1}\qquad(a<i\le a+d)
\]
have magnitude \(O(L)\) always and \(O(\log L)\) whenever \(i\) is good, hence on at least \(3d/4\) positions. Thus the number of possible patterns of carries in this window is bounded by
\[
 2^d(C_0\log L)^d(C_0 L)^{d/4}
 \le L^{0.4d}=X^{0.8+o(1)}
\]
for a suitable fixed \(C_0\). Each pattern forces \(z_{a+d}\) into a real interval of length \(1/P\) by \(z_i=(c_i-z_{i-1})/i\). This contains at most one reduced fraction with denominator in \([X,2X]\), by separation \(1/(4X^2)\). Its denominator is precisely \(p\), as \(t b_{a+d}\ne0\bmod p\). Summing over at most \(R\) windows shows that failure can occur for only \(o(X/L)\) primes outside the seed exceptions. This proves the claim.

**Consequences.** If \(h=1\), all \(r\ge R+1\) now suffice for ignition, proving \(D(p)\ll\log p/p\) outside the exceptional primes. For the lower bound, take \(2\le r\le\lfloor\tfrac12\log_2 X\rfloor\) in the integer representatives of Section 2. All are nonzero and each has \(O(\log L)\) prime divisors in the interval, so only \(O(\sqrt X\log L)\) primes allow even one such congruence. For the other primes all these \(r\) fail at the first gate. Restricting again to \(a\le Q/2\) gives \(D(p)\gg\log p/p\). Dyadic summation turns the exceptional counts into a relative-density-zero set of primes.

None of these estimates decides whether any fixed pair \((a,p)\) supports unbounded valuations.
