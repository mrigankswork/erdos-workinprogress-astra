# Erdős #677: incidence moments and the sharp half-overlap bound

*Private proof addendum to the high-moment and analytic notes. Partial results only; no priority claim.* Write \(P_k(s)=\prod_{i=1}^k(s+i)\), \(M_k(s)=\operatorname{lcm}_{1\le i\le k}(s+i)\). All starts are nonnegative integers. The blocks in each pair are disjoint.

**Theorem 1 (multiplicities).** Let \(A(s)\) count all pairs \((t,k)\) with \(k\ge1\), \(|s-t|\ge k\) and \(M_k(s)=M_k(t)\). For every fixed real \(u>0\),
\[
\sum_{0\le s\le X} A(s)^u
\ll_u X\exp(-c_u\sqrt{\log X\log\log X}).
\]
In particular the bound counts collision **triples** \((n,m,k)\), \(n+k\le m\le X\), with their full multiplicity. In fact a single \(c>0\) is possible for all fixed \(u\) with implied constants and thresholds depending on \(u\).

**Theorem 2 (sharp common mass).** Put \(L=\log Y\). For each fixed \(\epsilon>0\), outside \(O_\epsilon(Y\exp(-c\sqrt{L\log L}))\) starts \(s\in[Y,2Y)\), simultaneously for all
\[
.01 L\le k\le\exp(L^{4/5}),\quad 0\le t\le13Y,\quad |s-t|\ge k,
\]
one has
\[
\log\gcd(M_k(s),M_k(t))\le(1/2+\epsilon)kL.
\]
The leading constant is sharp: take \(t=2s\). Each \(s+i\) with \(1\le i\le\lfloor k/2\rfloor\) divides \(2s+2i\), so their entire LCM divides both LCMs. Its log is at least \(\lfloor k/2\rfloor L-\log((\lfloor k/2\rfloor-1)!)=(1/2-o(1))kL\), using \(P_h(s)/M_h(s)\mid(h-1)!\). The identity follows by summing over prime powers \(q\) the excess of their multiple count over one, when positive; this excess is at most \(\lfloor(h-1)/q\rfloor\).

## Per-bin exceptional estimate

Consider dyadic \(K\le k\le 2K\), \(.005L\le K\le\exp(L^{4/5})\), and put
\[
B=\sqrt{L\log(2K)},\qquad D=\lfloor10^{-3}L/B\rfloor,\qquad z=Y^{7/D},\qquad H=\lceil2K\rceil.
\]
Uniformly, \(D\to\infty,\ D^2\log(2K)\le10^{-6}L,\ D^2=o(K),\ 7000 B\le\log z\le14000 B,\ B=o(L)\) and \(\log H=o(B)\). In particular \(z>H\). We claim a bound \(O_\epsilon(Y e^{-cB})\) per bin for exceptions to Theorem 2; one can take \(c=10^{-7}\) for sufficiently large \(Y\) depending on \(\epsilon\).

For the primes \(p>z\) dividing both LCMs, mark **all distinct cells** \((-i,-j)\) with \(p\mid s+i,\ p\mid t+j\). Each prime determines one cell, although a cell can carry several primes. As in §1 of the high-moment note there is a primitive irreducible integer polynomial \(C\) of degree \(d\le D\), height at most \(Y^{5/D}\), through \((s,t)\). It comes from subtracting two bounded-coefficient polynomials of degree at most \(D\) agreeing there and factoring. On the negative \(2K\)-grid, \(|C|<Y^{6/D}<z\) by the bound on \(D^2\log(2K)\); every marked cell is therefore on \(C\).

With more than \(D^2\) marked cells, a nonlinear \(C\) is uniquely specified up to scale by at most \((d+1)(d+2)/2-1\) of the cells: Bézout implies a one-dimensional kernel for evaluation at all those marked cells, by rational irreducibility. Hence there are at most \(\sum_{d=2}^D (2K)^{(d+1)(d+2)-2}\le Y^{.001}\) curves, over every \(t,k\) in question. By [Binyamini–Cluckers–Novikov, Theorem 2(27)](https://arxiv.org/abs/2302.04209) each gives \(O(D^2Y^{1/2}(\log Y)^\kappa)\) integer pairs in the box, or at most \(d^2\) rational points by conjugate components and Bézout if not absolutely irreducible. The cost \(O(Y^{.6})\) is absorbed since \(B=o(L)\). A surviving line through \((s,t)\) and the negative grid has positive slope, and slope one is excluded by \(|s-t|\ge k\). Its primitive integer step has max norm at least two, so there are at most \(\lceil k/2\rceil\) cells. The alternative of at most \(D^2\) cells is smaller still. Each cell carries common prime powers with product dividing \(s+i\le 3Y\). Thus the log contribution above \(z\) is at most \((1/2+o(1))kL\).

For the remaining primes we bound their whole logarithmic contribution to \(P_k(s)\). Exclude starts for which a prime power \(p^a>z,\ a\ge2\), divides some \(s+i,\ i\le H\). Counting all multiples up to \(3Y\) costs \(O(YH/\sqrt z)\), since summing the geometric tail for each \(p\le\sqrt z\) costs \(O(1/z)\) per prime and for \(p>\sqrt z\) costs \(O(p^{-2})\). This is \(O(Y e^{-3000B})\).

On all other starts the desired log contribution is bounded by
\[
\sum_{p\le z} (X_p+\mu_p),\quad
X_p=\sum_{i\le H}\sum_{p^a\le z}(\log p)\mathbf1_{p^a\mid s+i}-\mu_p,\qquad
\mu_p=H\sum_{p^a\le z}\frac{\log p}{p^a}.
\]
Here \(\sum\mu_p=O(H\log z)=o(HL)\). In the independent model with \(s\) uniform modulo each prime's largest included power, \(X_p\) is centered, \(|X_p|\le\log z\), and total variance is \(O(H(\log z)^2\log\log z)\): for \(p>H\) the uncentered variable is bounded by \(\log z\) and nonzero with probability \(H/p\); use the trivial variance bound below \(H\).

Take the even integer \(r=2\lfloor D/112\rfloor\), so \(D/112\le r\le D/56\) for large \(Y\). Integrating the independent Bernstein tail bounds the \(r\)-th moment by
\[
[C\log z\,(\sqrt{rH\log\log z}+r)]^r .
\]
Expanding over actual starts in \([Y,2Y)\), the model error in the normalized moment is \(O(z^{2r}(\log z)^r/Y)\): there are at most \(z^r\) products, each of period at most \(z^r\), with the same full-period average by CRT. Since \(z^{2r}\le Y^{1/4}\), Markov at threshold \(\epsilon HL/10\) has error \(O(Y^{-3/4})\). Its main bound is
\[
\left[C_\epsilon\left(\sqrt{\frac{\log\log z}{DH}}+\frac1H\right)\right]^r\le H^{-r/4},
\]
for large \(Y\) since \(H\gg L\). Now \(r\log H/4\ge 10^{-3}B/896\). This proves the per-bin estimate, since the uncentered contribution is then at most \(\epsilon kL/2\), absorbing the mean. Summation over \(O(L)\) bins proves Theorem 2.

## From exceptional starts to all multiplicities

For an LCM collision involving \(s\in[Y,2Y)\), write the starts in order as \(n<m\). The valuation identity for \(P_k/M_k\) in the companion notes implies that the reduced numerator and denominator of \(P_k(m)/P_k(n)\) divide \(\operatorname{lcm}(1,\ldots,k)\). Thus \(m+1\le4(n+k)\) for sufficiently large \(k\), by the prime number theorem. For \(k\ge\exp(L^{4/5})\) we have \(\log m=O(L+\log k)=o((\log k)^{3/2}/\sqrt{\log\log k})\) uniformly, so §1 of the analytic note, using [Suzuki, Lemma 7](https://arxiv.org/pdf/1811.02556#page=14), excludes all collisions. For smaller \(k\) sufficiently large, \(t\le 13Y\); bounded \(k\) also give \(t=O(Y)\) from the same ratio argument.

For fixed \(s,k\) put \(M=M_k(s)\), and cover possible \(t\) by \(O(k^2)\) intervals of length \(W=Y/k^2\). In one interval let \(N\) be the number of distinct starts \(t\) with \(M_k(t)=M\). For each maximal prime power \(Q=p^a\parallel M\), assign each \(t\) an offset \(1\le j\le k\) with \(Q\mid t+j\). Equal offsets force \(Q\mid t-t'\). Cauchy gives at least \(N^2/k-N\) ordered distinct pairs with equal offsets for that \(Q\); the different \(Q\)'s are coprime. Consequently
\[
N(N-1)\log W\ \ge\ \sum_{t\ne t'}\log|t-t'|\ \ge\ (N^2/k-N)\log M .
\]
Since \(k(L-\log k)\le\log M\le k\log(3Y)\), we have \((\log M)/k-\log W\ge\log k\), giving \(N=O(kL/\log k)\) for \(k\ge2\). Thus \(O(K^4 L)\) incidences at one start are possible over a bin \(K\le k\le 2K\).

Taking \(\epsilon=1/4\) in the per-bin result, all these incidences lie on \(O(Ye^{-cB})\) starts since \(\log M\ge (1-o(1))kL\). For any fixed \(u>0\), \((K^4 L)^u=\exp(o(B))\) uniformly. Powers of the \(O(L)\) number of bins are also negligible, by \((\sum_{i=1}^J a_i)^u\le J^{\max(u-1,0)}\sum_{i=1}^J a_i^u\) for nonnegative \(a_i\).

For \(2\le k<.01L\), the centered-slope argument in the determinant-method note counts \(O(Y^{.05})\) **pairs summed over lengths**, prior to any projection onto starts. Indeed each possible product ratio has \(O(k^2)\) slopes by spacing, each slope gives at most one pair for that ratio, and there are \(O(e^{4k})\) ratios. The fiber bound just proved gives only \(O(L^5)\) incidences per start in this short range, so all its fixed moments are absorbed. For \(k=1\) there is no collision. Each bounded start, including zero, allows finitely many incidences by the same large-length exclusion and ratio bound. Summing the dyadic ranges of \(s\) proves Theorem 1.

These bounds allow isolated collisions and do not settle the pointwise conjecture.

