# Erdős #404: full Hausdorff dimension at a fixed ordinary start

**Partial theorem, not a fixed-point proof.** For every sufficiently large fixed prime \(p\) and every ordinary positive integer \(a\), the set of \(p\)-adic sums of distinct factorials with first summand \(a!\) has Hausdorff dimension one. This does not show that zero is one of the sums.

## Row estimates

Use Haar probability on \(p\mathbb Z_p\). A row at \(x\) consists of factorial ratios \(P_i(x)=\prod_{j=1}^i(x+j)\), \(0\le i<p\), with ratio \(P_p(x)\) to the next row. Fix two disjoint row position sets, and on each a binary-word law uniform at \(x=-p\) modulo \(p^{2H}\) for \(H=\lfloor c\log p\rfloor\). The four-way carry-entropy split in the companion varying-start note supplies these laws for sufficiently large \(p\). Independently sample both laws in every row. For either lane let \(D_\ell(x)\) sum the squared Fourier magnitudes of the primitive characters modulo \(p^\ell\) of its infinite row sum normalized to the first row.

The [Davis tail estimate](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/tail-estimate/) gives, with valuation cutoff \(\lceil6\log_p(2\ell)\rceil\), a regular event with complement \(O_p(\ell^{-4})\) and
\[
 \int_{\rm regular}D_\ell(x)\,dx
 \le p^{-\ell+8\ell p^{-H}+O_p((\log(2\ell))^2)} .
\]
The same estimate applies to each fixed row law as in the companion varying-start note. Conditioning to \(p\mathbb Z_p\), if needed, costs at most a factor \(p\) in the integrals. On the irregular event use \(D_\ell\le p^\ell\). Thus for either lane
\[
 \sum_{\ell\ge1}\int \log_p(1+D_\ell(x))\,dx<\infty.
 \tag{1}
\]
Indeed on the regular event use \(\log(1+t)\le t\), and on its complement bound the logarithm by \(O_p(\ell)\). Summability of \(\int D_\ell\) without the cutoff is not assumed.

## Tiling a fixed ordinary orbit

Fix an ordinary positive multiple \(x_0>a\) of \(p\). For integer \(T\ge1\) prime to \(p\), divide all factorials from \(x_0!\) onwards into blocks of \(T\) rows. The starting parameters are \(x_b=x_0+b pT\). Put \(K_T(x)=\sum_{j=1}^T v_p(x+pj)\); at \(x_b\) this is the valuation increase between consecutive blocks. Fix a finite cap \(B\), write \(d_b=\min(K_T(x_b),B)\), and put
\[
 C_B(x)=\tfrac12\sum_{\ell=1}^B\sum_{r=1}^2
 \mathbf1_{K_T(x)\ge\ell}\log_p(1+D_\ell^{(r)}(x)).
\]
Up to precision \(K_T(x_b)\) all rows after the block vanish, so the block Fourier coefficients there equal the infinite-process coefficients. At precision \(d_b\), Fourier inversion and Cauchy--Schwarz for the two independent lanes show that the maximum probability of any normalized block residue is at most
\[
 p^{-d_b}\prod_{r=1}^2
 \Big(1+\sum_{\ell=1}^{d_b}D_\ell^{(r)}(x_b)\Big)^{1/2}
 \le p^{-d_b+C_B(x_b)},\tag{2}
\]
using \(1+\sum a_\ell\le\prod(1+a_\ell)\) for nonnegative \(a_\ell\). This upper bound also holds for precision \(K_T(x_b)\) by containment in a residue at depth \(d_b\).

Both capped quantities depend only on \(x\bmod p^B\). Since \(T\) is a unit, \(x_b\) is equidistributed in those classes inside \(p\mathbb Z_p\). By (1), the mean of \(C_B\) is bounded by a constant \(C_p\) independent of \(T,B\). Also \(\int K_T=Tp/(p-1)\). After fixing \(T\) choose \(B\) so that \(\int\min(K_T,B)\ge Tp/(p-1)-1\).

To bound a prescribed residue at the \(n\)-th block boundary, condition successively on the entire previously sampled blocks. At each stage their sum leaves at most one required residue of the new normalized block at depth \(K_T(x_b)\), and later blocks are invisible. Independence and (2) give mass at most \(p^{-\sum_{b<n}(d_b-C_B(x_b))}\), uniformly in the residue. The exponent is at least \((Tp/(p-1)-1-C_p)n-o(n)\) by periodic averaging. By Legendre the boundary precision is \(Tp n/(p-1)+O_{p,T,x_0}(\log(2n))\), and each individual block has valuation increase \(O_{p,T,x_0}(\log(2n))\). Comparing intermediate depths to the previous boundary gives Hausdorff dimension at least \(1-(1+C_p)/(Tp/(p-1))\) by the mass distribution lemma. The law is supported on actual binary factorial sums at the fixed ordinary start: the forward product map is continuous since valuations tend to infinity. Let \(T\to\infty\) through integers prime to \(p\); the laws may differ, but their supports lie in the same set. Multiplication by \(x_0!\) and addition of \(a!\) preserve dimension.

**Remaining gap:** full dimension is compatible with missing any specific point. This proves no exact zero at a fixed start.

