# Erdős #1056: a tradeoff between frequent tetrads and many growing chains

**Status.** An unconditional inequality with two possible outcomes, **not** a proof of the unbounded-chain conjecture. It sharpens the earlier alternative in Section 4 of *Simultaneous orders of shifted factorials and a midpoint dichotomy*. The two new ingredients are (i) a height bound depending on the number of repetitions, using a quotient of two nearly equal-length disjoint factorial blocks, and (ii) counting the primes of unusually large multiplicity rather than taking a worst-case bound. No claim of priority or peer review.

## The inequality

All logs are natural. At an odd prime \(p\), let
\[
 K(p)=\max_{a\in\{1,-1\}}\#\{1\le n\le p-1:n!\equiv a\pmod p\}-1 .
\]
This gives \(K(p)\) consecutive nonempty intervals of product one, each of length **at least two**: take the integers between successive cuts, including the right cut and excluding the left. A gap of one would require its right cut to equal 1 modulo \(p\), which is impossible between positive cuts in this range.

Only primes \(p\ge 7\) with \(p\equiv3\pmod4\) are counted below. Write
\[
 T(x)=\#\{p\le x:K(p)\ge3\},\qquad
 E_\rho(x)=\#\{p\le x:K(p)\ge\exp(\rho\sqrt{\log\log p})\}.
\]
Define
\[
 C_- = \liminf_{x\to\infty}\frac{T(x)\log\log x}{\log x},\qquad
 C_+ = \limsup_{x\to\infty}\frac{T(x)\log\log x}{\log x},\qquad
 D_\rho=\limsup_{x\to\infty}\frac{E_\rho(x)(\log\log x)^2}{\log x}.
\]

**Theorem.** For every fixed \(\rho>0\),
\[
 \boxed{ C_-+\rho^2 C_+ + 4 D_\rho\ \ge\ \frac34. }
\]
In particular either \(C_+\ge3/4\), or for every sufficiently small fixed \(\rho>0\) there are, along an unbounded sequence of ceilings \(x\), at least
\[
 c_\rho\frac{\log x}{(\log\log x)^2}
\]
different primes with at least \(\exp(\rho\sqrt{\log\log p})\) strict intervals at residue \(1\) or \(-1\), where \(c_\rho>0\). In fact the latter consequence holds whenever \(C_+<\infty\) and \(C_-<3/4\). The same conclusions hold if the three-interval counting function is enlarged to allow all common residues.

The earlier bounded-multiplicity alternative is immediate: if \(K(p)\) is uniformly bounded and \(C_+<\infty\), then \(D_\rho=0\) for every \(\rho>0\), so \(C_-\ge3/4\). The new theorem still gives this implication if \(K(p)=\exp(o(\sqrt{\log\log p}))\), or even when for each \(\rho>0\) the large exceptional primes are sparse enough that \(D_\rho=0\).

## 1. Two sources of primes

We may assume \(C_+,D_\rho\) finite. Fix \(0<\epsilon<1/10\) and take an integer \(N\) large, \(L=\log N\). Use the following labels and select **one** prime per label.

* For odd \(\epsilon N\le n<N\), remove cases where \(n+2\) or \(2n+1\) is prime. Select any prime \(p\equiv3\pmod4\) dividing \(n!-1\), which exists by reduction modulo four and is larger than \(n\). Wilson's formula \(n!(p-1-n)!\equiv(-1)^{n+1}\) now gives four distinct positive cuts \(1,n,p-1-n,p-2\) of residue 1; the deletions ensure distinctness.
* For \(\epsilon N\le j\le(1-2/L)N\) with \(j\equiv2\pmod4\), remove cases where \(2j+3\) is prime. Put \(W_j=(2j-1)!!/2^j\). Select any prime \(p\equiv3\pmod4\) dividing \((2j-1)!!-2^j\), a positive integer congruent to 3 modulo four because exactly \(j/2\) odd factors are \(3\bmod4\). Necessarily \(p>2j\), and with \(h=(p-1)/2\) we have \(h-j\ge3\) by parity and the deletion. The ratios \((h+j)!/h!\) and \(h!/(h-j)!\) modulo \(p\) are \(W_j\) and \((-1)^j W_j\), both 1. Wilson gives \(h!\equiv\pm1\). If it is 1, add cuts \(1,p-2\) to the three midpoint cuts \(h-j,h,h+j\); if it is \(-1\), add cut \(p-1\).

All selected primes contribute to \(T\), and are at most \(N!\), since \((2j-1)!!<2^j j!\le N!\) for this range and large \(N\). For the last inequality compare \((N-j)\log(j+1)\) to \(j\log2\). The deletions cost \(O(N/L)\) by the prime number theorem. Write \(t=t(p)\) for the number of labels selecting \(p\). Thus
\[
 \sum_p t(p)=(3(1-\epsilon)/4+o(1))N,\qquad
 t(p)\le2(K(p)+1).                                             \tag{1}
\]
For the last assertion ordinary labels have distinct cuts \(n\) of residue 1, and midpoint labels have distinct cuts \(h+j\) of residue \(h!\).

## 2. Bounds on repetition

Write \(y=\log p\). Within either type of label, two successive selected indices \(a,a+g\) give
\[
 A(a,g)=\prod_{i=1}^g(a+i-b)\equiv1\pmod p,
 \qquad b=0\ \text{or}\ 1/2
\]
respectively. Clearing denominators gives a positive nonzero multiple of \(p\) at most \((2N)^g\), so \(g\ge y/\log(2N)\). Summing the gaps within each type,
\[
 t\le 2+\frac{2N\log(2N)}y,\qquad t\ll N^{2/3}.                  \tag{2}
\]
Indeed for fixed \(g\) the congruence has at most \(g\) roots by its degree, and possible starts are distinct modulo \(p\). Count gaps \(g\le N^{1/3}\) by this bound, and larger ones by their total length.

For use at small multiplicities, two distinct labels giving the same \(p>4N\) imply
\[
                        y\ll_\epsilon N\sqrt L.                   \tag{3}
\]
Here are details to keep the argument self-contained. Denote the rational labels by \(U_v,V_w\), each an ordinary factorial or a \(W\). Dirichlet approximation gives positive integers \(a,b\ll_\epsilon\sqrt L\) with \(|av-bw|\ll N/\sqrt L\), since \(v/w\in[\epsilon,1/\epsilon]\). Then \(U_v^a/V_w^b\ne1\): dyadic valuations have opposite signs for mixed types; for two ordinary factorials, a prime between half the larger index and the larger index inclusive (Bertrand) forces equal exponents if equality holds, impossible; for two midpoint labels dyadic valuations force \(av=bw\), whereas \(W_v^{1/v}\) strictly increases with \(v\). At an odd prime \(\ell\le 2N\), either label has valuation
\[
 \frac{v}{\ell-1}+O(1+\log(2N)/\log\ell)
\]
with its own index in place of \(v\), by counting multiples at each prime power. Dyadic valuations have absolute value at most \(N\). Hence the log of the larger of the reduced numerator and denominator of the quotient is
\[
 \ll |av-bw|\sum_{\ell\le2N,\ \ell\ \mathrm{prime}}\frac{\log\ell}{\ell-1}
 +(a+b)(N+\pi(2N)\log(2N))\ll_\epsilon N\sqrt L.
\]
The nonzero difference of numerator and denominator is divisible by \(p\), proving (3).

### The close-gap estimate

For \(t\ge L^{1/4}\), \(y\ge N^{9/10}\) we have
\[
 ty\ll N(\log t+L/t).                                          \tag{4}
\]
For \(t\ge L^2\) in this same height range the sharper version is
\[
 ty\le(2+o(1))N\log t.                                         \tag{5}
\]
All errors in these estimates are uniform.

Take the more frequent type, with \(m\ge t/2\) indices. At least \(\gg\delta m\) consecutive gaps have length at most \(G=(1+\delta)N/m\) for \(0<\delta\le1\) and \(\delta m\to\infty\), since their sum is at most \(N\). Among them take two with lengths \(g_1,g_2\) differing by \(O(N/(\delta m^2))\), by sorting their lengths. The corresponding blocks are disjoint.

Their products are unequal as rationals. For midpoint blocks dyadic valuations force equal lengths in any equality, and then strict monotonicity of the factors rules it out. For ordinary blocks, if the products are equal, their dyadic valuations imply \(|g_1-g_2|=O(L)\) by Legendre's formula. The earlier block must be the longer. Pair its first \(g=\min(g_1,g_2)\) factors with those of the later block. Each later factor exceeds its partner by at least \(g\); since all are at most \(N\), the log of the product ratio on these pairs is at least \(g^2/N\). The extra factors in the earlier block contribute only \(O(L^2)\) in log, impossible since \(g\ge N^{9/10}/\log(2N)\).

Let \(d=1\) in the ordinary case and \(d=2\) in the midpoint case, so \(P_i=d^{g_i} A(a_i,g_i)\) are integers. The nonzero difference
\[
                     P_1 d^{g_2} - P_2 d^{g_1}
\]
is divisible by \(p\). Both terms are divisible by \(g!\): for ordinary blocks this is binomial integrality, and for midpoint blocks each odd prime power has at least \(\lfloor g/\ell^r\rfloor\) hits in an odd progression of length at least \(g\), while the power of two outside supplies the dyadic part. Since \(p>4N\), divide by \(g!\) without losing \(p\). Consequently
\[
 y\le \max(g_1,g_2)\log(2N)+G\log2-\log(g!)
 \le G\log(N/G)+O\big(G+NL/(\delta m^2)\big).
\]
Here use \(\log(g!)\ge g\log g-g\) and monotonicity of \(u\log(N/u)\) for \(u\le G<N/e\). Setting \(\delta=1\) yields (4); setting \(\delta=L^{-1/2}\) when \(t\ge L^2\) yields (5) since \(m\ge t/2\).

## 3. Counting

Singleton selections contribute at most \(T(N!)\). Bound the repeated selections, with multiplicity, as follows.

**Large-chain primes.** Count all selections at primes in \(E_\rho\) as an upper bound for the repeated ones there. For \(y\le Y_0=N^{1/3}\), (2) and the definition of \(D_\rho\) give \(O(N/L^2)\) labels. Write \(Y_1=NL\), \(F(y)=E_\rho(e^y)\). On \(Y_0<y\le Y_1\), (2) and partial summation bound the label count by
\[
 2F(Y_1)+2N\log(2N)
 \left(\frac{F(Y_1)}{Y_1}+\int_{Y_0}^{Y_1}\frac{F(y)}{y^2}\,dy\right)
 \le (4D_\rho+o(1))N.                                           \tag{6}
\]
Indeed \(F(y)\le(D_\rho+o(1))y/(\log y)^2\) uniformly there and the corresponding integral without the coefficient is \(1/\log Y_0-1/\log Y_1=(2+o(1))/L\).

**Other primes.** Fix \(\eta>0\). By (1) every such prime has \(t\le \exp((\rho+\eta/2)\sqrt L)\) for large \(N\). Write \(Y=N\exp(-(\rho+\eta)\sqrt L)\). Those with \(y\le Y\) contribute at most
\[
 \exp((\rho+\eta/2)\sqrt L)\,T(e^Y)=o(N).
\]
For \(y>Y>N^{9/10}\), the range \(2\le t<L^{1/4}\) contributes \(O_\epsilon(N/L^{1/4})\) by (3) and finiteness of \(C_+\). For \(L^{1/4}\le t<L^2\) take dyadic bands \(u\le t<2u\) beginning at \(u=L^{1/4}\); by (4) the log-prime cutoff in each is \(O((N/u)(\log u+L/u))\), whose log is \(L+O(\log L)\) when taking a fixed constant multiple. Hence the contribution is
\[
 \ll N \sum_u\left(\frac{\log u}{L}+\frac1u\right)=o(N).
\]

Finally let \(t\ge L^2\). By (5), \(y<N\) and \(\log(N/y)\ge\log t-\log(3\log t)=(1-o(1))\log t\). Thus \(t\le(2+o(1))N\log(N/y)/y\). The weight \(\log(N/y)/y\) is decreasing to zero on \((Y,N]\). Partial summation now bounds the contribution by
\[
 (2+o(1))N\int_Y^N \frac{1+\log(N/y)}{y^2}T(e^y)\,dy
 \le \big(C_+(\rho+\eta)^2+o(1)\big)N,                           \tag{7}
\]
because \(\log y=(1+o(1))L\) uniformly and \(\log(N/Y)=(\rho+\eta)\sqrt L\).

Combining (1), (6), (7), we obtain
\[
 \frac{T(N!)}{N}\ge\frac{3(1-\epsilon)}4 -4D_\rho-C_+(\rho+\eta)^2-o(1).
\]
Choosing \(N\) maximal with \(N!\le x\) gives \(N\sim\log x/\log\log x\). Let \(\epsilon,\eta\downarrow0\) to prove the theorem.

## Scope and sources

The basic problem is [Erdős #1056](https://www.erdosproblems.com/1056). The odd-factorial construction appears in the [tetrads proof](https://github.com/octavioalberto/tetrads/blob/main/tetrads.tex). The earlier [symmetric alternatives](https://aixiv.online/abs/2612.00795) and [shifted-factorial preprint](https://github.com/convarianceco-create/erdos-1056-shifted-factorials) address related but different counts. No date screen was applied. The theorem above neither rules out plentiful three-interval primes nor proves any unconditional lower bound on the number of primes carrying growing chains. Its many-growing-chains conclusion requires the stated scarcity hypothesis.

## 4. Sharper constant, and an unconditional count for symmetric primes

**Refinement.** One can replace the coefficient \(4\) in the box by \(4-2\log3\). Moreover let \(S(x)\) count primes \(p\equiv3\pmod4\) up to \(x\) with four distinct positive cuts \(1,n,p-1-n,p-2\), all of factorial residue 1, with \(n\) odd. Then, unconditionally,
\[
 \boxed{\displaystyle
 \limsup_{x\to\infty}\frac{S(x)(\log\log x)^2}{\log x}
 \ge \frac{1}{2(2-\log3)}.}
\]
This is a count in a **restricted residue class of primes**, at a weaker logarithmic scale than the known lower bound without that restriction. The number of intervals in the second box is fixed, not growing.

**Expanded range for the close-gap estimate.** Let \(s=2\) when using both types of label, \(s=1\) when using only ordinary labels. The bounds (2) continue to hold with 2 replaced by \(s\) in the first inequality. Whenever \(t\ge L^3\), \(y\ge N^{1/3}\), one has
\[
                ty\le (s+o(1))N\log t.                           \tag{8}
\]
Indeed take \(m\ge t/s\) and \(\delta=L^{-1/2}\) as in the proof of (5). Among the \(\gg\delta m\) short gaps of length at most \(G\), choose \(r=\lceil 10L\rceil\) whose lengths lie in a range of width \(O(rN/(\delta m^2))\), by sorting the lengths and taking the narrowest full group of \(r\) in a disjoint grouping. If any two lengths coincide, those blocks have unequal products by strict monotonicity. Otherwise the extreme lengths differ by at least \(r-1\), so again the products are unequal: the dyadic valuations of ordinary blocks differ from their lengths by at most \(1+L/\log2\) by the digit-sum form of Legendre's formula, and those of midpoint blocks equal minus the length. Using these two blocks in the same common-factor argument gives
\[
 y\le G\log(N/G)+O(G+rNL/(\delta m^2)).
\]
Here \(rL/(\delta m)\ll L^{-1/2}\), which proves (8) without requiring \(y\ge N^{9/10}\).

**A uniform counting rule.** Let \(F(y)\) count the primes in any designated subfamily with \(\log p\le y\), and assume \(F(y)\le (D+o(1))y/(\log y)^2\) with \(D<\infty\). The total selections at these primes are at most
\[
                     (s(2-\log3)D+o(1))N.                         \tag{9}
\]
As before the range \(y\le N^{1/3}\) is negligible. So is \(N/L^4<y\le NL\): repeat (6) with lower limit \(N/L^4\), using \(1/(L-4\log L)-1/(L+\log L)=o(1/L)\). At \(y\le N/L^4\) all \(t<L^3\) cost at most \(L^3 F(N/L^4)=o(N)\). For the remaining primes (8) implies \(t\le(s+o(1))N\log(N/y)/y\), by the argument before (7). Partial summation, enlarging the integration range to \([N^{1/3},N]\), bounds their cost by
\[
 (sD+o(1))N\int_{N^{1/3}}^N \frac{1+\log(N/y)}{y(\log y)^2}\,dy
 =(sD+o(1))N\int_{L/3}^L \frac{1+L-v}{v^2}\,dv
 =(s(2-\log3)D+o(1))N.
\]
This proves (9). Apply it with \(s=2\) to \(E_\rho\) in place of (6) for the first assertion. For the second assertion, take ordinary labels alone and use the family counted by \(S\), with \(D\) its displayed limsup (if infinite there is nothing to show). Every one of the \(((1-\epsilon)/2+o(1))N\) ordinary selections must be counted. Apply (9) with \(s=1\) and let \(\epsilon\downarrow0\).
