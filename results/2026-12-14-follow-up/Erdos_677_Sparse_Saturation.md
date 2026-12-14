# Erdős #677: sparse packets and a sharper saturation threshold

**Addendum to Erdos_677_Saturated_Ratios.md.** The saturated independence conclusion of that note holds, for an effective absolute \(C\), under the weaker hypothesis
\[
 L=\log_2 n\ \ge C k^{7/3}(\log_2 k)^{1/3},
\]
for equal-LCM pairs \(m>n\). In particular, this does not replace the earlier explicit length-seven calculation. One new ingredient is the sparse packet inequality (3), in the range \(L\gg k^2\). This is still a restriction on a hypothetical pair, not a solution.

Use \(k\ge3,\ F(x)=\prod_{i=1}^k(x+i),\ M=\operatorname{lcm}(n+1,\ldots,n+k)=\operatorname{lcm}(m+1,\ldots,m+k)\) and \(F(m)/F(n)=r=b/a\) as in the companion, so \(a,b\) divide \(J=\operatorname{lcm}(1,\ldots,k)\le 8^k\). Assign each maximal primary factor \(q^{v_q(M)}\) of \(M\), \(q\) prime, to any one cell \((i,j)\) where it divides both \(n+i,m+j\). Put \(W_{ij}\) equal to the packet product there or 1.

## 1. A sparse grid inequality

Write \(L_*=\log_2(m+k)\). For \(L_*\ge C_0 k^2\) with a sufficiently large absolute constant \(C_0\), and any nonempty set of \(s\) cells \(\mathcal A\),
\[
 \sum_{\mathcal A}\log_2 W_{ij}
 \ll \frac{s L_*}{k}+k\sqrt{s L_*}.                                  \tag{3}
\]
All constants are absolute. It suffices to prove this for \(L_*\ge C_0 k^2\), \(s\le c_0 k^2\), with \(C_0\) large and \(c_0>0\) small. Indeed if \(s>c_0 k^2\) use the total bound \(kL_*\).

Here are details of the local normalization. At \((-i,-j)\) the curve \(P=aF(y)-bF(x)=0\) has a formal parametrization
\[
 x=-i+J^3 z,\quad y=-j+J V(z),\quad
 V U_j(JV)=J^2\lambda z U_i(J^3 z),\qquad
 U_i(t)=\prod_{h\ne i}(1+t/(h-i)),\quad
 \lambda=r F'(-i)/F'(-j).
\]
The derivative ratio is a signed ratio of binomial coefficients of row \(k-1\), each dividing \(J\) by Legendre's formula. Hence \(J^2\lambda\) is integral and \(\log_2(1+|\lambda|)=O(k)\). The coefficient recursion gives \(V\in z\mathbf Z[[z]]\), with order-\(h\) coefficient bounded by \(\exp(O(kh))\) for \(h\ge1\). For this last claim use Rouché on \(|w|=1/(8k)\) in \(wU_j(w)=\lambda t U_i(t)\) for \(|t|\le 1/(100k(1+|\lambda|))\), then rescale \(w=JV,t=J^3z\). If an assigned \(q^e\) has \(e>3v_q(J)\), the actual point lies on this branch over \(\mathbf Z_q\): \(z=(n+i)/J^3\in q\mathbf Z_q\), and \(V=(m+j)/J\in q\mathbf Z_q\) is the unique such solution since the difference of two left sides factors as the difference times a unit.

Put
\[
 D=\left\lfloor\min(k-1,\delta\sqrt{s L_*}/k)\right\rfloor,\qquad
 t=\lfloor D^2/(8s)\rfloor ,
\]
for a small absolute \(\delta>0\). Choose \(C_0,c_0\) so \(D^2\ge16s\), ignoring bounded \(k\) by adjusting the implied constant. In the basis \(\binom xu\binom yv,\ u+v\le D\), seek a nonzero integer linear combination \(Q\) vanishing to order \(\ge t\) in the local parametrization at every cell of \(\mathcal A\). The matrix entries are integers bounded by \(\exp(O(k(t+1)))\). Indeed for \(d\le k\),
\[
 \binom{-i+JZ}{d}=\sum_{h=0}^d\binom{-i}{d-h}\binom{JZ}{h},
 \qquad
 \binom{JZ}h=(-1)^{h-1}(J/h)Z\prod_{\ell=1}^{h-1}(1-JZ/\ell)
 \quad(h>0).
\]
Each coefficient of order \(a\) in \(Z\) is integral and \(\exp(O(k(a+1)))\) in size, using the coefficient count at most \(2^k\). Substitute \(J^2z\) or \(V(z)\) and count compositions of each order. There are \(st\le D^2/8\) constraints and \(\binom{D+2}2>D^2/2\) unknowns, so the box pigeonhole argument of §2 of the companion gives coefficients of size \(\exp(O(k t))\).

**Nonvanishing test.** At every one of the \(k^2\) grid cells, write the substituted series of \(Q\) as \(c_{ij}z^{h_{ij}}+\cdots\) with \(c_{ij}\ne0\). These orders are finite by absolute irreducibility of \(P\) (companion §1) and \(D<k\), and \(\sum h_{ij}\le kD\) by Bézout. The same coefficient bound gives \(\log_2|c_{ij}|\ll kt+kh_{ij}\). If \(Q(n,m)=0\), then \(W_{ij}\mid J^3 c_{ij}\) by dividing each local series by \(z^{h_{ij}}\) and evaluating at the assigned primes. Therefore
\[
 kL_*-O(k\log k)\le\log_2 M\ll k^3t+k^2 D .
\]
The lower bound follows from \(F(m)/M\mid(k-1)!\) by counting excess multiples of prime powers. For small \(\delta\) and \(L_*\ge C_0 k^2\) with large \(C_0\), the last bound is impossible. This proves nonvanishing throughout the main range.

The same local integrality shows that \(\prod_{\mathcal A}W_{ij}^t\mid J^{3t}Q(n,m)\), where the right side is a nonzero integer. Taking logs, and bounding the binomial basis at \((n,m)\) by \((m+k)^D\), gives
\[
 \sum_{\mathcal A}\log_2 W_{ij}\le D L_*/t+O(k)
 \ll s L_*/k+k\sqrt{s L_*},
\]
as claimed in the main range.

## 2. Large-prime graph

In what follows \(L_*=L+O(1)\) and \(L\gg k^{7/3}(\log k)^{1/3}\), so the main range of (3) suffices. Form the bipartite graph of the two blocks, joining entries divisible by a common prime \(q>k\). At such a prime exactly one term in each block is divisible by \(q\), and its exponents on the two sides agree. We claim the number of connected components satisfies
\[
 c\ll 1+\frac{k^{3/2}}{\sqrt{L\log k}}.                                \tag{4}
\]
Indeed the packets from primes \(q\le k\) occupy at most \(\pi(k)\ll k/\log k\) cells, so their total log mass is \(O(L/\log k+k^{3/2}\sqrt{L/\log k})\) by (3).

For a component of \(w\le\eta k\) vertices, the internal cells number at most \(w^2/4\), hence have total packet log mass
\[
 O(w^2 L/k+kw\sqrt L)\le wL/4
\]
for sufficiently small fixed \(\eta>0\) and large \(k\); empty rectangles give zero. Every incident large-prime packet is internal. Summing the logs of the block entries over all such small components counts each internal large-prime packet twice, leaving at least half the sum to be accounted for by small-prime packets (each counted at most twice) and the log excess over packets. The latter sums to \(O(k\log k)\) globally since each block's product divided by \(M\) divides \((k-1)!\). Thus the total number of vertices in small components is \(O(1/\log k+k^{3/2}/\sqrt{L\log k}+k\log k/L)\); at most \(2/\eta\) other components remain. This proves (4).

## 3. Smaller determinant from the components

The companion §1–3 already proves independence modulo any prime \(p\) for which \(L>10k^2(110\log p+220\log k+650)\), in particular here for \(p=2\) and \(p\le L+4\). Over \(\mathbf Q\) this implies that the full valuation system on the \(2k\) entries with the two additional equations requiring the two block sums of exponents to be zero has zero kernel. Indeed any nontrivial rational kernel vector gives a primitive integral one, nonzero modulo 2.

For \(p>L+4\) the equations at large primes impose that all left-hand exponent variables in each component coincide and all right-hand ones are their negatives; the common prime valuation on an edge is nonzero modulo \(p\). This gives one variable per component, also for isolated vertices. It is the same reduction over \(\mathbf Q\). The two block equations and the remaining small-prime equations in these \(c\) variables have full rank over \(\mathbf Q\), with entries bounded by \(2k(L+4)\). Hence any prime of dependence divides a nonzero \(c\)-rowed minor and satisfies
\[
 \log p\le c\log(2ck(L+4)).
\]
We can assume \(L\ll k^3\log k\) by (1) of the companion. By (4) this yields
\[
 k^2(\log p+\log k)\ll k^2\log k+k^{7/2}\sqrt{(\log k)/L}.
\]
For \(L\ge C k^{7/3}(\log k)^{1/3}\) with sufficiently large absolute \(C\), the companion's prime-specific test now excludes this dependence too. This proves the announced saturation result. Bounded \(k\) are absorbed by increasing \(C\) using the explicit bound (1) of the companion. The argument is uniform in the product ratio and needs no disjointness.
