# Analytic partial results on Erdős problem #677

**Status:** These are unconditional partial results, not a solution to the conjecture. Both are proof drafts checked against the cited analytic inputs, not externally refereed or formalized. No priority claim is made.

Write \(P_k(n)=\prod_{i=1}^k(n+i)\) and \(M_k(n)=\operatorname{lcm}(n+1,\ldots,n+k)\), with \(n\ge0\) and \(k\ge1\). We only compare disjoint ordered blocks, so \(m\ge n+k\).

## 1. Separation well beyond every polynomial scale

There is an absolute \(c>0\) such that for all sufficiently large \(k\), uniformly for
\[
n+k\le m\le \exp\!\left(c\,\frac{(\log k)^{3/2}}{\sqrt{\log\log k}}\right),
\]
at least \((1-o(1))k/\log k\) primes divide \(P_k(m)\) but not \(P_k(n)\). The leading lower-bound constant 1 is sharp in this range: take \(n=0,m=k\), when the separating primes are exactly the primes in \((k,2k]\). In particular, the LCMs differ throughout this range.

**Prime phase cancellation.** Fix \(1<a<b<\infty\) and \(C>0\), put \(e(u)=e^{2\pi i u}\), and consider any real frequency \(Q\) with \(|Q|/k\to\infty\) and \(|Q|\le Cm\) as \(k\to\infty\). Then
\[
\sum_{ak<p\le bk} e(Q/p)=o(k/\log k).
\]
For \(|Q|\le k(\log k)^{30}\), the prime number theorem with remainder \(O(k(\log k)^{-35})\), applied by partial summation, replaces the sum by its integral with error \(O(k(\log k)^{-5})\). After rescaling, integration by parts bounds the integral by \(O(k^2/(|Q|\log k))\). For \(|Q|\ge k(\log k)^{30}\), use [Suzuki, Lemma 7](https://arxiv.org/pdf/1811.02556#page=14) with \(A=10\), splitting into finitely many intervals \(P<p\le P'\le2P\) with \(P\asymp k\). Its bound is
\[
\ll (P(\log |Q|)^{-10}+P^{3/2}|Q|^{-1/2})(\log |Q|)^5.
\]
The size hypothesis \(P\ge \exp(B(\log |Q|)^{2/3}(\log\log |Q|)^{1/3})\) holds if \(c\) is sufficiently small, with slack to absorb the fixed factor \(C\). The bound is \(o(k/\log k)\); for negative \(Q\) take conjugates. In particular the empirical measure of \((p/k,\{Q/p\})\) on \([a,b]\times\mathbb T\), weighted by \(\log k/k\), converges to \(dt\,du\). Indeed the zero Fourier mode is the prime number theorem, and each fixed nonzero mode is the cancellation estimate with a fixed multiple of \(Q\); step functions in \(t\) and trigonometric polynomials in \(u\) suffice.

For \(p>k\), the exact test for a hit is \(I(t,u)=\mathbf 1_{[1-1/t,1)}(u)\), where \(t=p/k\) and \(u=\{n/p\}\) or \(\{m/p\}\). For any sequence of triples as above, pass to a subsequence along which \(n/k\) and \(d/k\), \(d=m-n\), have limits in the extended half-line.

* If \(m/k\) is bounded, the primes in \((m,m+k]\) distinguish, and their number is \((1+o(1))k/\log k\) by the prime number theorem.
* If \(m/k\to\infty\) and \(n/k\) stays bounded, choose \(a>\lim(n/k)+1\). The early block never hits a prime in \((ak,bk]\), and late equidistribution gives \((\log(b/a)+o(1))k/\log k\) hits. The same bound holds if \(m/k\to\infty\) and \(d/k\) stays bounded: choose \(a>\lim(d/k)+1\). A prime above \(ak\) cannot divide a term from each block, since their positive difference is below \(ak\). In either case \(b\) can be taken arbitrarily large but fixed.
* If both \(n/k,d/k\to\infty\), sum over \(2k<p\le bk\), and weight by \(e(n/p)\). The normalized early-hit sum tends to
\[
J_b=\int_2^b\int_{1-1/t}^1 e(u)\,du\,dt .
\]
The normalized late-hit sum tends to zero. To see this, approximate \(I(t,u)\) in \(L^1(dt\,du)\) by a finite Fourier polynomial in \(u\) with continuous coefficients in \(t\) (mollify away from its boundary, then approximate uniformly). The absolute approximation error is Riemann-integrable and its prime average tends to its integral by equidistribution for \(m\). Each approximating term has phase \((n+hm)/p\); for an integer \(h\), \(|n+hm|\ge\min(n,d)\), and \(|n+hm|\le (1+|h|)m\). So those terms tend to zero. Since \(|e(n/p)|=1\), the normalized size of the symmetric difference is at least \(\Re J_b+o(1)\). The two marginal hit counts are both \((\log(b/2)+o(1))k/\log k\), hence the late-only normalized count is at least \(\tfrac12\Re J_b+o(1)\). But \(\Re J_b=\int_2^b\sin(2\pi/t)/(2\pi)\,dt=\log b+O(1)\).

In the unbounded \(m/k\) cases the normalized late-only count therefore tends to infinity, by choosing larger fixed \(b\) after taking the subsequential limit. Applying these alternatives to any sequence violating the claimed lower bound proves uniformity.

## 2. No collision at almost every start, simultaneously in the length

The number of starts at most \(X\) that participate on either side of any disjoint equal-LCM pair is
\[
O\!\left(\frac{X}{(\log X)^{1/20000}}\right).
\]

Work in a dyadic interval \(Y\le m<2Y\), with \(Y\) large, and set \(H=\lfloor(\log Y)/100\rfloor\). First, if \(k\ge Y^{1/20}\), the previous theorem excludes a collision. For the middle range \(H\le k<Y^{1/20}\), use the first \(H\) terms of the late interval. The density among \(Y<t\le2Y\) of the terms with a prime factor \(p>Y^{0.55}\) tends to \(-\log(0.55)>0.59\). Indeed each such \(t\) has at most one such prime, and counting its multiples gives \(Y\sum_{Y^{0.55}<p\le2Y}1/p+O(\pi(2Y))\). Apply [Matomäki–Radziwiłł II, Theorem 1.7](https://arxiv.org/pdf/2007.04290#page=7) to the real-valued multiplicative indicator of \(Y^{0.55}\)-smooth numbers. With \(h=H\), \(\rho=0.1\), \(\delta=0.0009\) and \(t_{f,Y}=0\) in its real-valued case, outside
\[
O\bigl(Y H^{-0.00006}+Y^{1-c_1}\bigr)
\]
starting points for an absolute \(c_1>0\), at least \(0.58H\) of these terms have such a large prime. The stated theorem applies uniformly in the multiplicative function; its two other discrepancy terms tend to zero.

If the LCMs coincide, choose an earlier multiple \(x_i\) for the large prime \(p_i\) dividing each such late term \(y_i\). The primes \(p_i\) are distinct because the \(y_i\)'s differ by less than \(H\). For any two such terms, \(p_i p_j\mid x_i y_j-x_j y_i\), but the absolute value of this determinant is at most \(6Yk<Y^{1.10}<p_i p_j\), using \(|x_i-x_j|<k\), \(|y_i-y_j|<k\), and \(x_i,y_i<3Y\). Consequently all the ratios \(x_i/y_i\) coincide. Their common reduced denominator is at least 2 (the ratio is strictly between 0 and 1), and divides every \(y_i\). This is impossible in \(H\) consecutive integers with more than \(\lceil H/2\rceil\) such terms.

It remains to count \(2\le k<H\); \(k=1\) is trivial. Put \(D_k(t)=P_k(t)/M_k(t)\), \(L_k=\operatorname{lcm}(1,\ldots,k)\). At prime \(p\) the valuation of \(D_k(t)\) is
\[
\sum_{p^j\le k}\bigl(\#\{1\le i\le k:p^j\mid t+i\}-1\bigr).
\]
For \(p^j\le k\) a multiple always occurs, and for \(p^j>k\) there is at most one, contributing nothing to the discrepancy. As the counts differ across starts by at most one, both numerator and denominator of \(D_k(m)/D_k(n)\) in reduced form divide \(L_k\). The prime number theorem gives \(L_k\le C_0e^{2k}\) with an absolute constant. Thus there are \(O(e^{4k})\) possible ratios \(r\). For a collision, \(P_k(m)/P_k(n)=r>1\); in particular \(n\gg Y\) since \(r\le C_0e^{2k}\) and \((m+1)/(n+k)\le r^{1/k}\).

Take \(s=n+(k+1)/2,\ t=m+(k+1)/2\). The centered product at center \(z\) is \(z^kG_k(z)\), with
\[
G_k(z)=\prod_{a>0}(1-a^2/z^2),
\]
where the positive offsets \(a\) are the positive members of \(\{i-(k+1)/2:1\le i\le k\}\). For \(z\gg Y\) one has \(\log G_k(z)=O(k^3/Y^2)\) uniformly, so \(t/s=r^{1/k}+O(k^2/Y^2)\). This slope is rational with denominator \(O(Y)\), as \(2s,2t\) are integers of size \(O(Y)\). Distinct such slopes are separated by \(\gg Y^{-2}\), leaving \(O(k^2)\) possible slopes for each \(r\). For each slope \(\lambda=t/s>1\), the product ratio is strictly decreasing in \(s\): it equals \(\lambda^k\) times
\[
\prod_{a>0}\left(1+\frac{a^2(1-\lambda^{-2})}{s^2-a^2}\right).
\]
There is at least one positive offset since \(k\ge2\). So each \(r,\lambda\) gives at most one pair. Summing over \(k<H\) gives \(O(H^2e^{4H})=O(Y^{0.05})\) pairs. Combining the three ranges and summing over dyadic \(Y\) proves the exceptional-set bound.

The same exceptional-set bound holds for the **earlier** start. Here work with \(Y\le n<2Y\). The valuation identity just proved gives a useful uniform bound \(m+1\le (C_0e^{2k})^{1/k}(n+k)\) in any collision. This again excludes \(k\ge Y^{1/20}\) by the first theorem, since \(m=O(Y+k)=O(k^{20}+k)\). For \(2\le k<H\) one has \(m=O(Y)\), and the identical centered-ratio counting proof applies.

For \(H\le k<Y^{1/20}\), apply Theorem 1.7 as above to prefixes of the earlier block of lengths \(h_j=\lfloor H(1.05)^j\rfloor\) up to \(Y^{1/20}\). The total exceptional count, by summing a geometric series and observing that there are \(O(\log Y)\) lengths, is \(O(YH^{-0.00006}+Y^{1-c_1}\log Y)\). Outside this set take the largest \(h_j\le k\), which is at least \((k-1)/1.05\). Hence the first \(k\) earlier terms include more than \(0.53k\) terms \(x_i\) with distinct prime factors \(p_i>Y^{0.55}\). Match these to later multiples \(y_i\); these must be distinct, because \(p_ip_j>Y^{1.10}\) while \(m+k=O(Y)\). The same determinant argument gives a common reduced ratio \(x_i/y_i=a/b<1\). Its denominator \(b\ge2\) divides all these distinct later terms, which is impossible in a block of length \(k\). Dyadic summation and a union over the two endpoint roles give the assertion.

## 3. A stronger density statement for the later start

For all but \(O(X/(\log X)^{1/20000})\) later starts \(m\le X\), no earlier disjoint block of the same length \(k\ge2\) even has the same set of prime factors. This only asserts the stronger property for the later start; the two-sided assertion above is for LCMs.

Use the same argument on \(Y\le m<2Y\), now with \(H=\lfloor(\log Y)/(1000\log\log Y)\rfloor\). The large- and middle-\(k\) arguments are unchanged, because they used only the matching of prime factors. Their error bound apart from short lengths is still \(O(Y/(\log Y)^{1/20000})\), since \(H^{-0.00006}\ll(\log Y)^{-1/20000}\). For short lengths, write \(\operatorname{rad}(v)=\prod_{p\mid v}p\) and \(G_k^*(v)=P_k(v)/\operatorname{rad}(P_k(v))\). Except for \(O(Y/(\log Y)^{10})\) choices of \(m\), every \(y=m+i,\ 1\le i\le H\), satisfies \(y/\operatorname{rad}(y)\le(\log Y)^{30}\): otherwise \(q^2\mid y\) for \(q=\prod_{p^a\parallel y}p^{\lfloor a/2\rfloor}>(\log Y)^{15}\). Count such multiples by summing \(O(Y/q^2+1)\) for \(q\le\sqrt{3Y}\), then multiply by \(H\).

For the remaining \(m\), the bound
\[
G_k^*(m)\le (k-1)!\prod_{i=1}^k\frac{m+i}{\operatorname{rad}(m+i)}\le Y^{0.04}
\]
holds for \(k<H\) and large \(Y\). The factorial factor bounds the extra multiplicity of each prime counted in the radicals of the individual terms: if it divides \(c_p\) terms, \(c_p-1\le \lfloor(k-1)/p\rfloor\). If the supports coincide, \(P_k(m)/P_k(n)=G_k^*(m)/G_k^*(n)>1\); hence both integers on the right are at most \(Y^{0.04}\). There are at most \(Y^{0.08}\) such ratios \(r\), and \(n\gg Y^{0.96}\) since \((m+1)/(n+k)\le r^{1/k}\le Y^{0.04}\). Using the centered-product argument, the slope \(t/s\) is within \(O(k^2Y^{-1.88})\) of \(r^{1/k}\). Slopes still have denominators \(O(Y)\), so this leaves \(O(k^2Y^{0.12})\) slopes for each \(r\). Each fixes at most one pair, as above. There are \(O(H^3Y^{0.20})\) short-length pairs, besides the initial exceptional set. This proves the claim by dyadic summation.

## 4. Sharper exceptional-set bound for both density statements

In Sections 2 and 3 one can replace the exceptional-set estimate by
\[
O\!\left(\frac{X\log\log X}{\log X}\right).
\]
This still permits an infinite exceptional set. We give the extra argument because the prime threshold in the determinant test need not be a fixed power \(Y^{0.55}\) for short lengths.

Work dyadically with the start under consideration \(s\in[Y,2Y)\): either \(s=m\) for equal prime support, or \(s=n\) for equal LCM. Put
\[
H=\left\lfloor\frac{\log Y}{1000\log\log Y}\right\rfloor,\qquad
L=\left\lfloor(\log Y)^{100000}\right\rfloor,\qquad
T=\sqrt{100YL}.
\]
We may assume \(2\le H<L<Y^{1/20}\), as \(Y\) is sufficiently large. For the early-start LCM case, the bound \(m+1\le4(n+k)\) for all \(k\ge H\) follows from the valuation argument of Section 2 and \(L_k\le4^k\) for all sufficiently large \(k\), by the prime number theorem. Thus, when \(H\le k<Y^{1/20}\), every term of either block is at most \(13Y\) in both cases.

**Lengths outside \([H,L]\).** For \(2\le k<H\) use the short-length proofs from Sections 2 and 3 with this smaller \(H\). Their bounds are \(O(H^2e^{4H})\) in the LCM case and \(O(Y/(\log Y)^{10}+H^3Y^{0.20})\) in the late-start support case. For \(k\ge Y^{1/20}\) use Section 1 as before. For \(L<k<Y^{1/20}\) take prefix lengths \(\lfloor L(1.05)^j\rfloor\le Y^{1/20}\), \(j\ge0\). The [Matomäki–Radziwiłł estimate](https://arxiv.org/pdf/2007.04290#page=7) and the determinant argument of Section 2 give at most
\[
O(YL^{-0.00006}+Y^{1-c_1}\log Y)
= O(Y/(\log Y)^6)
\]
exceptional starts for either role. Indeed, the largest tested prefix length not exceeding \(k\) contains \(>0.53k\) terms with distinct prime factors \(>Y^{0.55}\). Their matched counterparts, also distinct, would force a common denominator at least two on more than half the later block. No equality of exponents is used in the late-start case.

**A simultaneous supply of large prime factors when \(H\le k\le L\).** Use the geometric grid
\[
h=\lfloor H(1.05)^j\rfloor\le L,\qquad j=0,1,2,\ldots.
\]
Call an integer *marked* if it has a prime factor \(>T\). We show that apart from \(O(Y\log\log Y/\log Y)\) choices of \(s\), all grid prefixes \(s+1,\ldots,s+h\) have the following properties:

1. More than \(0.4h\) terms are marked.
2. Some marked term is odd.
3. There is a marked term in each of the first and last \(\lfloor h/5\rfloor\) positions.

For \(Y<t\le3Y\), define
\[
F(t)=\sum_{\substack{3\le p\le\sqrt Y\\p\mid t}}\log p,\qquad
R(t)=\log 2+\log\!\frac{t}{\operatorname{rad}(t)}
+\sum_{\substack{\sqrt Y<p\le T\\p\mid t}}\log p.
\]
For an unmarked \(t\), \(\log Y\le\log t\le F(t)+R(t)\). For all \(t\) both functions are nonnegative. Moreover
\[
\sum_{Y<t\le3Y}R(t)\ll Y\log\log Y.
\]
Indeed the prime-power excess costs \(O(Y)\) by summing \(3Y\log p/p^a\) over \(p\) and \(a\ge2\). The last sum costs \(O(Y(1+\log(T/\sqrt Y)))\) by \(\sum_{p\le z}\log p/p=\log z+O(1)\).

Outside \(O(Y\log\log Y/\log Y)\) starts we therefore have, simultaneously for all integers \(1\le h\le L\),
\[
\sum_{i=1}^h R(s+i)\le0.005h\log Y.
\]
For completeness, assign each bad start a violating interval of consecutive integers. Select a longest interval, discard all intervals intersecting it and repeat. A selected interval of length \(h\) discards only starts within distance \(h\) of its own start. Thus the number of bad starts is at most three times the total selected length, which is bounded by the total mass of \(R\) divided by \(0.005\log Y\).

We estimate \(F\) on the whole prefix, its odd terms, and its two end segments of length \(\lfloor h/5\rfloor\). In each case the index set \(J\subset[1,h]\) is an arithmetic progression of step one or two, fixed after restricting the parity of \(s\). Put \(\mu=\sum_{3\le p\le\sqrt Y}(\log p)/p=\tfrac12\log Y+O(1)\). Then
\[
\sum_{\substack{Y\le s<2Y\\ s\ \mathrm{of\ fixed\ parity}}}
\left|\sum_{i\in J}(F(s+i)-\mu)\right|^2\ll Yh\log^2 Y.
\]
To see this, fix \(J\) and enlarge the outer sum to all starts. Expand by additive characters with frequencies \(r/p,\ 1\le r<p,\ 3\le p\le\sqrt Y\), whose circular spacing is at least \(1/Y\). The coefficients are
\[
\frac{\log p}{p}\sum_{i\in J}e(ri/p).
\]
Since the step is invertible modulo \(p\), complete periods contribute zero for \(r\ne0\), and Parseval on the remaining distinct residues gives \(\sum_{r=1}^{p-1}|\sum_{i\in J}e(ri/p)|^2\le p|J|\). The [Montgomery–Vaughan large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) in dual form proves the asserted bound, since \(\sum_{p\le\sqrt Y}(\log p)^2/p\ll\log^2Y\).

Consequently, apart from \(O(Y/h)\) starts for each grid length, all four tests have
\[
\sum_{i\in J}F(s+i)\le |J|\mu+0.01h\log Y.
\]
The sum of \(1/h\) over the grid is \(O(1/H)\), so this costs \(O(Y\log\log Y/\log Y)\) starts in total. By nonnegativity the whole-prefix bound on \(R\) applies to every subset. In each test the number of unmarked terms is at most
\[
(1/2+o(1))|J|+0.015h.
\]
This proves all three properties, uniformly because \(H\to\infty\).

**Contradiction from the geometry of the marked terms.** Given \(H\le k\le L\), choose the largest grid length \(h\le k\), so \(k<1.06h\) for large \(Y\). For each marked term in that prefix choose one prime \(p_i>T\), and match it to a term of the other block divisible by \(p_i\). Write the earlier and later terms of the pair as \(x_i,y_i\). The \(p_i\)'s are distinct because \(T>k\); the matched terms are distinct because \(p_i p_j>T^2>13Y\) for \(i\ne j\). As before,
\[
p_i p_j\mid x_i y_j-x_j y_i,\quad
|x_i y_j-x_j y_i|\le26Yk<T^2.
\]
Thus \(x_i/y_i=a/b\) for fixed coprime positive integers \(a<b\), so \(a\mid x_i\), \(b\mid y_i\).

If \(s=m\), then all marked terms are multiples of \(b\ge2\). There are too many for \(b\ge3\), since \(\lceil h/3\rceil<0.4h\), and the odd marked term rules out \(b=2\). If \(s=n\), the identical argument applied to \(a\) leaves only \(a=1\). We would then have \(y_i=b x_i\) with \(b\ge2\). Two marked earlier terms chosen in opposite end segments differ by at least \(0.6h\); their later partners would differ by at least \(1.2h>k\), impossible. The use of end **fifths**, rather than exact quarters, leaves room for rounding the grid.

This finishes the middle range. Summing the exceptional bounds over dyadic intervals proves the claimed sharper estimate. No argument here excludes every exceptional start.


## Scope and literature

* [The listed problem](https://www.erdosproblems.com/677) asks for **every** disjoint pair, with no upper bound on the starts and no exceptional set.
* [The catalog’s source history](https://www.erdosproblems.com/history/677) discusses the stronger equal-prime-support question. Compare [Balasubramanian–Shorey–Waldschmidt, Section 5](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/ActaMathHungar54-1989.pdf), which treats same-prime-support products with additional bounds. An exact earlier match for the two statements above was not located in the sources screened.
* [December 2026 manuscript for lengths five and six](https://aixiv.online/abs/2612.03214) claims full resolution for those fixed lengths and a bounded result for length seven. This is a different result from the uniform-in-length statements above.

