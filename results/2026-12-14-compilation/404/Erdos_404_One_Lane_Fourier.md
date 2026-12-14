# A one-lane Fourier growth criterion for a fixed-prime lifting step

This is a conditional route, not a solution. It avoids separate complete lower-lane copies for filtering out low characters.

Let \(G=\mathbb Z/p^{D+h}\), \(H=\mathbb Z/p^D\), \(\rho:G\to H\) reduction, and let \(A_0\subset G\) project onto \(H\). Given additional shifts \(b_j\in G\) indexed by a finite set \(J\), write \(A_S=A_0+\{\sum_{j\in U}b_j:U\subseteq S\}\) for \(S\subseteq J\), and define
\[
 \Phi(A)=|H|^{-1}\sum_{a\in H}\log |A_a|,\qquad A_a=A\cap\rho^{-1}(a).
\]
Let \(\Delta=\Phi(A_J)-\Phi(A_0)\le h\log p\). If \(|A_J|\le |G|/2\), there is a character \(t\bmod p^{D+h}\) with \(p^h\nmid t\) such that, for any prescribed weights \(W_j\ge0\),
\[
 \sum_{j\in J}\log(1+W_j\|tb_j/p^{D+h}\|_{\mathbb R/\mathbb Z})
 \ \le\ C\sqrt{\Delta\sum_j W_j}.
\]
Consequently, a lower bound \(M\) on the left for all those characters forces growth \(\Delta\ge M^2/(C^2\sum_j W_j)\) whenever the support stays below half. These gains add over disjoint groups of shifts, and the budget \(h\log p\) is independent of \(D\).

**Proof.** As in the carry-entropy argument, differentiate the expectation of \(\Phi(A_S)\) when each index occurs independently with probability \(\theta\), and integrate over \([0,1]\). Some \(S\) then satisfies
\[
 \sum_j[\Phi(A_{S\cup\{j\}})-\Phi(A_{S\setminus\{j\}})]\le\Delta.
\]
Set \(A=A_S\), and let \(\mu\) give each fiber mass \(1/|H|\), uniformly distributed within that fiber. If \(\delta_j\) is total variation between \(\mu\) and its translate by \(b_j\), then \(\sum_j\delta_j\le4\Delta\). Indeed, writing \(b=b_j\), \(a'=a-\rho(b)\), the contribution to variation in fiber \(a\), before averaging, is
\[
 1-\frac{|A_a\cap(A_{a'}+b)|}{\max(|A_a|,|A_{a'}|)}.
\]
For an insertion \(j\notin S\) put \(u=|A_a\cup(A_{a'}+b)|\) and \(m=\min(|A_a|,|A_{a'}|)\). The contribution is \((u-m)/\max(|A_a|,|A_{a'}|)\le2\log(u/m)\), at most twice the sum of \(\log(u/|A_a|)\) and \(\log(u/|A_{a'}|)\). Averaging gives at most four times the insertion marginal. For a removal \(j\in S\), put \(X=A_{S\setminus\{j\}}\), so the intersection contains \(X_{a'}+b\). Bound the variation by \(\log(|A_a|/|X_{a'}|)+\log(|A_{a'}|/|X_{a'}|)\); averaging gives twice the removal marginal.

Let \(w=\sqrt\mu\), so \(\sum_x w(x)^2=1\). Use the Fourier probability \(\Pr(t)=|\sum_x w(x)e(tx/|G|)|^2/|G|\), \(e(s)=\exp(2\pi i s)\). Its total mass on low characters \(p^h\mid t\) is, by Parseval on \(H\),
\[
 \frac{|H|}{|G|}\sum_{a\in H}\left(\sum_{x\in A_a}w(x)\right)^2
 =\frac{|A|}{|G|}\le 1/2.
\]
The mean of \(e(ntb_j/|G|)\) is \(\sum_x w(x)w(x-nb_j)\), at least \(1-n\delta_j\): the geometric mean exceeds the minimum and total variation is subadditive under translation. Conditioning on \(p^h\nmid t\), the expected real part is still at least \(1-2n\delta_j\). Averaging over \(0\le n<\lceil1/u\rceil\) and summing the geometric series gives
\[
 \Pr(\|tb_j/|G|\|_{\mathbb R/\mathbb Z}\ge u\mid p^h\nmid t)\ll\min(1,\delta_j/u),\qquad 0<u\le1/2.
\]
Integration gives \(\mathbb E\sqrt{\|tb_j/|G|\|}\ll\sqrt{\delta_j}\). Now use \(\log(1+x)\le2\sqrt x\), sum and apply Cauchy–Schwarz to obtain the claim.

The unresolved inputs are lower bounds on the weighted phase cost for actual spare factorials, enough lower-level coverage to retain the spare indices at arbitrarily high jumps, and a step from half to full coverage if only one such group is available.
