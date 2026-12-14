# Erdős #404: eliminating the shift and counting initial lifts

Partial results only. Let \(p\ge3\) be fixed, \(n\ge1\), \(h=v_p(n)\ge2\), \(K=v_p(n!)\), and choose \(0\le M<p^h\). Write \(d_j=v_p(j!)\), \(D=d_M\). For \(0\le j\le M\), set
\[
 b_j=(n-1-j)!/(n-1-M)!,\quad Q=p^{D+h},
 \quad y_j=t b_j/Q\ \in \mathbb R/\mathbb Z,\quad \ell=v_p(t)<h .
\]
This accounts for every high character in the one-lane lemma. The notation follows from \(v_p(n-i)=v_p(i)\) when \(1\le i<p^h\), so \(v_p(b_j)=D-d_j\) and \(y_j\) has exact order \(p^{h+d_j-\ell}\). The factorials in use can be restricted to positive indices by taking \(M\le n-2\).

## 1. Exact shift elimination

Let \((Ly)_j=j y_j+y_{j-1}\) for \(j\ge1\). Since \(y_{j-1}=(n-j)y_j\), one has
\[
 (L^r y)_j=n^r y_j,\qquad r\le j\le M.
\]
In particular \(L^r y=0\) in the circle for \(rh\ge h+D-\ell\), with no separately specified offset. In the important range \(D\le h\), the carries
\[
 j^2 z_j+(2j-1)z_{j-1}+z_{j-2},\qquad 2\le j\le M,
\]
are integers, where \(z_j\) denotes the centered representative of \(y_j\). This uses the second iterate, not the first. The trade-off is the cost scale: a logarithmic carry estimate now uses a weight of order \(J^2\) on a band at \(j\asymp J\). Even a lower bound of size \(cJ\) on that band's total logarithmic phase cost gives only \(\Delta\gg1/J\) via the square-root estimate in the one-lane lemma, since the sum of weights is of order \(J^3\). This does not by itself imply strong lift growth.

## 2. Primitive phase anchor

For the character with \(\ell=0\), put \(x_j=n y_j\). Assume \(M\ge2p-1\). Then \(x_j\) has exact order \(p\) for \(p\le j<2p\). For \(1\le r<p\) one has \(x_{p+r-1}=-r x_{p+r}\) on the circle. Writing \(x_p=u/p\) with \(p\nmid u\) gives
\[
 \sum_{j=p-1}^{2p-1}\|y_j\|
 \ \ge\ \frac{1}{2p}\sum_{r=0}^{p-1}
 \left\|\frac{u\,(-1)^r(r!)^{-1}\bmod p}{p}\right\|
 \ \ge\ \frac1{2p}.
\]
Indeed \(\|x_j\|\le j\|y_j\|+\|y_{j-1}\|\); the norms are distances to the nearest integer, and the reciprocal inside the right sum is in the field. More generally, if \(a\le M\) is the first index with \(d_a>\ell\), then
\[
 \|y_{a-1}\|+\|y_a\|\ \ge\ \frac1{a\,p^{d_a-\ell}}.
\]
These elementary bounds do not depend on \(h\) for fixed \(p,\ell\), but the second deteriorates for growing \(\ell\). For primitive modes alone the first yields a positive lower bound depending on \(p\) for log-fiber growth in a one-digit extension when this whole block is spare. It does not force half coverage.

## 3. Distinct lifts before any high jump

Assume \(M\ge 2\) and \(3M!<p^h\). For any subset \(B\subseteq\{2,\ldots,M\}\), all \(2^{|B|}\) subset sums of the corresponding \(b_j\) are distinct *already modulo* \(p^h\), hence also modulo \(Q\). Indeed
\[
 b_j\equiv (-1)^{M-j}\frac{M!}{j!}\pmod{p^h}.
\]
The absolute values increase by factors at least three in reverse order. Each exceeds the sum of its smaller predecessors, so a nonempty signed difference cannot be zero over the integers. Its magnitude is at most \(M!\sum_{j\ge 2}1/j!< 3M!<p^h\).

By pigeonhole some residue modulo \(p^D\) therefore has at least \(2^{|B|}/p^D\) distinct lifts in these subset sums. **If** a disjoint set of terms supplies subset sums meeting every residue modulo \(p^D\), then *every* lower residue has at least this many lifts in the combined sums: translate that one rich fiber by any one anchor representative of the required difference. No independence between different representatives is required.

For maximal \(M\) with \(3M!<p^h\) and fixed \(p\) as \(h\to\infty\), Stirling's estimate gives \(M\sim h\log p/\log h\) and Legendre gives \(D=M/(p-1)+O_p(\log M)\). If \(|B|=(\theta+o(1))M\), this yields at least
\[
 \exp\!\left[\left(\theta\log2-\frac{\log p}{p-1}+o(1)\right)\frac{h\log p}{\log h}\right]
\]
lifts. The exponent is positive for \(\theta>\log p/((p-1)\log 2)\). With all indices in \(B\) the rich-fiber assertion is unconditional, not the every-fiber assertion.

The older coverage requirement for the disjoint anchor itself encounters jumps up to \(\lfloor\log_p M\rfloor\), which still grow. Even if a spare fraction can be reserved, this bound only produces \(\exp(\Omega_p(h/\log h))\) lifts, not all \(p^h\). Thus it cannot resolve the infinite fixed-prime question.
