# Erdős #677: an effective cutoff in the perfect-power case

This elementary Runge-type bound covers the reduced product ratios for which a rational root of degree dividing the block length exists. It does **not** handle the remaining full-degree ratios, including all length-seven candidates.

Let \(P_k(n)=\prod_{i=1}^k(n+i)\), and suppose two positive blocks starting at \(n+1,m+1\), with \(0\le n<m\), have equal least common multiples. Assume
\[
 P_k(m)/P_k(n)=(u/v)^d,\qquad (u,v)=1,\quad u>v>0,\qquad d\mid k,\quad d\ge2.
\]
Set \(h=k/d,\ J=\lfloor h/2\rfloor,\ K=k-1,\ X=2n+k+1,\ Y=2m+k+1\), and
\[
 D=d^J\prod_{p\mid d}p^{v_p(J!)},\qquad C=D u(2K)^h.
\]
Then
\[
 \boxed{X-K < 2KC/\pi},\qquad
 \boxed{X^2-K^2 < K^2 C/\pi\quad\text{if }h\text{ is even}.}
\]
In particular \(\log X=O(h\log k)\) with an effective absolute constant. The explicit cutoffs apply even to the product equation alone, without the LCM hypothesis; the latter bounds \(u\).

## Proof

Let \(P(T)=\prod_{i=1}^k(T+2i-k-1)\) and \(F(T)=P(T)^{1/d}\), positive at \(T>K\). Expand at infinity, and let \(Q(T)\) be the polynomial part of
\[
 F(T)=T^h\Big(\prod_{a\in\{K,K-2,\ldots\},\,a>0}(1-a^2/T^2)\Big)^{1/d}.
\]
Only binomial coefficients \(\binom{1/d}{j}\) with \(0\le j\le J\) contribute. Each has denominator dividing \(D\). Indeed, for \(p\nmid d\) the \(j\) consecutive indices \(i=0,\ldots,j-1\) contain at least \(\lfloor j/p^e\rfloor\) solutions of \(1-di\equiv0\bmod p^e\) for each \(e\), canceling \(v_p(j!)\); for \(p\mid d\) use the displayed denominator directly. Thus \(DQ\in\mathbb Z[T]\) and \(D\le d^{2J}\), since \(v_p(J!)\le J\).

The key fact is that \(E(T)=Q(T)-F(T)\) is **positive and strictly decreasing on \(T>K\)**. To see it, use the branch of \(F\) on \(\mathbb C\setminus[-K,K]\) specified by its Laurent expansion at infinity: it is single-valued since \(d\mid k\). For \(t\) in the interval \((K-2j,K-2j+2)\), \(1\le j\le k-1\), its upper boundary value has imaginary part
\[
 f(t)=|P(t)|^{1/d}\sin(\pi j/d).
\]
Indeed exactly \(j\) factors have negative real argument there. Cauchy's formula for \(F-Q=O(1/T)\), deforming to the two sides of the cut (endpoint contributions vanish), gives
\[
 E(T)=\frac1\pi\int_{-K}^K \frac{f(t)}{T-t}\,dt
     =\frac1\pi\int_0^K f(t)W_T(t)\,dt,\quad
 W_T(t)=\frac1{T-t}+\frac{(-1)^{h+1}}{T+t}.
\]
Here \(f(-t)=(-1)^{h+1}f(t)\). Both \(W_T(t)\) and \(-\partial_T W_T(t)\) are positive and strictly increasing for \(0<t<K\).

For either of these weights \(W\), parameterize the integral by \(t_j=K-2j+s\) for \(0<s<2\), retaining only indices with \(t_j>0\). The positive weights \(|P(t_j)|^{1/d}W(t_j)\) strictly decrease in \(j\), since whenever \(t-2>0\)
\[
 |P(t)/P(t-2)|=(t+K)/(K+2-t)>1.
\]
The partial sums
\[
 \sum_{j=1}^\ell\sin(\pi j/d)=
 \frac{\sin(\ell\pi/(2d))\,\sin((\ell+1)\pi/(2d))}{\sin(\pi/(2d))}
\]
are nonnegative (consecutive integers cannot straddle a multiple of \(2d\) strictly), with strictly positive first sum. Summation by parts now shows that the weighted sum is positive whenever nonempty. Integrate in \(s\) to obtain \(E(T)>0\) and \(-E'(T)>0\).

Since \(F(Y)=(u/v)F(X)\), this strict monotonicity proves
\[
 1\le D(uQ(X)-vQ(Y))=D(uE(X)-vE(Y))<D u E(X),
\]
using integrality for the first inequality. The integral over \([-K,K]\) bounds \(E(X)\le 2K(2K)^h/(\pi(X-K))\). For even \(h\), the paired weight is \(2t/(X^2-t^2)\); integrating this upper-bounded by \(2t/(X^2-K^2)\) gives \(E(X)\le K^2(2K)^h/(\pi(X^2-K^2))\). These prove the stated cutoffs.

Finally in an LCM collision the valuation of \(P_k(n)/\operatorname{lcm}(n+1,\ldots,n+k)\) at \(p\) is the sum over \(p^e\le k\) of the positive part of the number of multiples of \(p^e\) in the block minus one. These counts change by at most one per power. Thus \(u^d\mid\operatorname{lcm}(1,\ldots,k)\), hence \(\log u=O(k/d)=O(h)\) by the Chebyshev estimate. In fact \(u\mid\operatorname{lcm}(1,\ldots,\lfloor k^{1/d}\rfloor)\). This completes the proof.
