# Erdős #404: logarithmic jumps by carry entropy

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

All logs are natural unless indicated. We first prove that the factorial recurrence forces a large total logarithmic cost in each dyadic band of indices. A counting argument turns this cost into a lower bound on support growth that increases exponentially with the remaining normalized log deficit. Two disjoint collections give full coverage.

## 1. Carry patterns with small logarithmic cost

Put \(L=\log Y\), \(g=\lceil\log q/L\rceil\le \lfloor cL\rfloor\), \(H=10g\). Take an absolute constant \(B\ge1\) to be chosen sufficiently large in Section 2; thereafter \(c>0\) is sufficiently small depending on \(B\). In each dyadic band \(N\le j<2N\), \(\sqrt Y\le N\), \(2N\le Y\), write \(z_j=z_j(t)\) for the centered representative of \(t b_j/q\bmod1\), for \(t\ne0\bmod q\). With \(q_0=q/\gcd(t,q)\), the integer \(X_j=q_0z_j\) is prime to \(p\), and \(q_0\le q\le N^{2g}\). The carries \(c_i=i z_i+z_{i-1}\) are integers by the factorial recurrence. We will show, uniformly for all such bands and characters, that
\[
 \sum_{N\le j<2N}\log(1+N|z_j|)\ \ge\ BN/20. \tag{1}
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
and each carry occurs at most \(H\) times, (1) follows.

## 2. A uniform log-growth lemma

Let \(A_0\) be any nonempty subset of \(\mathbb Z/q\). Adjoin all subset sums from one band \(J=[N,2N)\cap\mathbb Z\), writing \(A_S=A_0+\{\sum_{j\in U}b_j:U\subseteq S\}\) for \(S\subseteq J\). We claim
\[
 |A_J|\le q/2\quad\Longrightarrow\quad
 \Delta:=\log|A_J|-\log|A_0|
 \ \ge\ c_1\exp\left(\frac{\log(q/|A_J|)}{C_1g}\right). \tag{2}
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
 \Pr(|z_j(t)|\ge u\mid t\ne0)\le \min(1,C_0\delta_j/u).
\]
In particular \(\mathbb E\sqrt{|z_j|}\le C_2\sqrt{\delta_j}\), by integrating \(\min(1,C_0\delta_j/s^2)\) over \(s>0\). As \(\log(1+x)\le2\sqrt x\), Cauchy–Schwarz gives
\[
 \mathbb E\sum_{j\in J}\log(1+N|z_j|)\le C_3 N\sqrt{\Delta}.
\]
All constants here are absolute. Choosing \(B>20C_3\) makes (1) imply \(\Delta\ge1\).

To bring in the deficit, we also need the logarithmic form of the last estimate:
\[
 \mathbb E\log(1+N|z_j|)\le 1+\log(1+C_0 N\delta_j).
\]
Indeed integrate \(N\Pr(|z_j|\ge u)/(1+Nu)\) over \(u>0\), splitting at \(C_0\delta_j\); the upper tail is bounded by \(\int_{C_0\delta_j}^{\infty}C_0\delta_j/u^2\,du=1\) (the zero case follows directly). Summing and applying concavity gives
\[
 \mathbb E\sum_{j\in J}\log(1+N|z_j|)
 \le N[1+\log(1+2C_0\Delta)].
\]
Each carry lies in at most \(H\) patterns, and its logarithmic cost is bounded by the coordinate costs as in Section 1. Averaging over the \(N-H\) endpoints therefore gives a **fixed** endpoint \(j\) whose expected pattern cost is at most \(C_4 g\log(2+\Delta)\). By Markov, at least half the conditional distribution lies on characters whose pattern there costs at most \(2C_4 g\log(2+\Delta)\). The same count as in Section 1 bounds the number of such patterns by \(\exp(C_5g\log(2+\Delta))\).

For this fixed endpoint, a pattern determines the character uniquely. Indeed, as \(z_{j-H}\) ranges over a centered interval of length one, the recurrence restricts \(z_j\) to an interval of length at most \(N^{-H}<1/q\). Different \(t\bmod q\) give representatives spaced by at least \(1/q\), because \(b_j\) is a unit. Each atom of the conditional Fourier distribution is at most \(2|A|/q\) by Parseval and the triangle inequality. Hence
\[
 \tfrac12\le \frac{2|A_J|}{q}\exp(C_5g\log(2+\Delta)).
\]
This implies \(\log(q/|A_J|)\le C_1 g\log(2+\Delta)\) for some absolute \(C_1\). Since \(\Delta\ge1\), it proves (2) with \(c_1=1/3\).

## 3. Summing the growth and lifting factorials

Divide the complete dyadic bands into two disjoint groups, each containing at least \(L/4\) bands for sufficiently large \(Y\). Within either group start from \(\{0\}\) and adjoin the band subset sums one band at a time. Suppose the final size is at most \(q/2\). Write \(D_i\) for \(\log q\) minus the log size after \(i\) bands. Then \(D_0=\log q\le gL\), all \(D_i\ge\log2\), and by (2),
\[
 D_{i-1}-D_i\ge c_1\exp(D_i/(C_1g)).
\]
There are at most \(\log_2(D_0/\log2)=O(\log L)\) steps with \(D_i\le D_{i-1}/2\). At every other step,
\[
 \int_{D_i}^{D_{i-1}}\exp(-x/(2C_1g))\,dx
 \ge (D_{i-1}-D_i)\exp(-D_{i-1}/(2C_1g))\ge c_1.
\]
The intervals have disjoint interiors, and the integral over \([0,\infty)\) is \(2C_1g\). Thus the total number of bands is at most \(O(\log L)+2C_1g/c_1<L/4\) for \(c\) sufficiently small and \(Y\) sufficiently large, a contradiction. The two groups therefore give supports of size greater than \(q/2\); their sum covers every residue by the pigeonhole principle. The indices used are disjoint.

For the final application take \(Y=p\) and \(g=\lfloor c\log p\rfloor\), so the coverage is available through \(p^g\). If \(n\) is a positive multiple of \(p\) and \(h=v_p(n)\le g\), the \(p\) factorials indexed from \(n-p\) through \(n-1\) all have the same valuation \(v=v_p((n-1)!)\). After division by \(p^v\), the ratio of the term at \(n-1-j\) to the last term is
\[
 \prod_{i=1}^j(n-i)^{-1}\equiv(-1)^j/j!\pmod{p^h}.
\]
Projecting coverage modulo \(p^g\) to \(p^h\), we may therefore extend any incoming sum divisible by \(p^v\) to one divisible by \(p^{v+h}\). Begin with \(1!+(p-1)!\), divisible by \(p\) by Wilson's theorem. Apply this step successively at \(n=2p,3p,\ldots,p^{g+1}-p\). All these jumps have height at most \(g\), so \(f(1,p)\ge v_p((p^{g+1}-p)!)\ge p^g-1\). Taking the largest allowed \(g\) proves the claim.

For each **fixed** prime, the next jump of height \(g+1\) is not covered by this argument. Thus it does not settle [the infinite-sequence question](https://www.erdosproblems.com/404).
