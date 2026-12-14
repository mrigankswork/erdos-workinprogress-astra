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

