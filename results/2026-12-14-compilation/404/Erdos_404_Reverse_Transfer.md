# Erdős #404: exact reverse transfer and small primitive phases

**Research checkpoint, not a fixed-pair solution.** The Fourier model and uniform
row law come from the [Davis collection's tail estimate](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/tail-estimate/).
The calculation below uses the last term of a row to change coordinates.
It treats one fixed valuation itinerary, not an unrestricted integral over
all possible itineraries.

## 1. Exact transfer without a Taylor remainder cost

Let p be an odd prime. Use \(P_i(x)=\prod_{a=1}^i(x+a)\) and \(P_0=1\).
Take a random binary word \(e=(e_0,\ldots,e_{p-1})\), put
\(R(x)=\sum_i e_iP_i(x)\), and suppose \(R(-p)\) is uniform modulo
\(p^K\). The law is fixed, independent of x and of the character.
Write \(e_q^*(v)=\exp(2\pi i(v\bmod p^q)/p^q)\) for p-integral v.

Fix a transition of valuation \(s\ge1\) with remaining precision \(m\ge1\).
For a given tail state \(y_0\bmod p^m,\ u\bmod p^m\) with u a unit, consider
all pairs of lifted row parameters and unit characters \(x,t\bmod p^{m+s}\)
satisfying
\[
 y=x+p\equiv y_0\pmod {p^m},\qquad v_p(y)=s,\qquad
 tP_p(x)\equiv p^su\pmod {p^{m+s}}.
\]
Then
\[
 \sum_{x,t}\left|\mathbb E_e\,e_{m+s}^*(t R(x))\right|^2
 \ \le\ p^{(\min(2s,m+s)-K)_+}. \tag{1}
\]
In particular if \(2s\le K\), the reverse transition is nonexpanding
without a factor for the starting-parameter precision or the derivative.

**Proof.** Set \(\lambda=tP_{p-1}(x)\), a unit. Now
\(\lambda y=p^su\bmod p^{m+s}\). Each possible \(\lambda\) determines
y, then x, then t uniquely. If \(m>s\), admissible \(\lambda\)'s form a
single unit class modulo \(p^{m-s}\), unless the lift set is empty.
If \(m\le s\), they are all units provided \(y_0=0\bmod p^m\), and
otherwise there are none.

For \(0\le j<p\) define
\[
 C_j(Y)=\prod_{a=1}^j(Y-a)^{-1}=\sum_{r\ge0}c_{jr}Y^r
 \quad\text{in }\mathbb Z_p[[Y]] .
\]
Thus \(tP_{p-1-j}(x)=\lambda C_j(y)\). Substitution gives
\[
 \lambda C_j(y)=\lambda C_j(0)+c_{j1}p^su+
       \sum_{r\ge2}c_{jr}(p^su)^r\lambda^{1-r}
       \pmod{p^{m+s}}.
\]
The terms with \(r\ge2\) do not vary among the admissible lifts:
the difference of two unit powers is divisible by \(p^{(m-s)_+}\),
and \(2s+(m-s)_+\ge m+s\). The linear Taylor term is constant as well.

Put \(a=(m-s)_+\) and \(b=m+s-a=\min(2s,m+s)\).
Write \(\lambda=\lambda_*+p^a d\). The resulting row phase is
\[
 e_{m+s}^*(tR(x))=\xi_e\,e_b^*(d B_e),
 \qquad B_e=R(-p)/P_{p-1}(-p),
\]
with \(|\xi_e|=1\) independent of d. If \(a=0\), we need only a subset
of the d's modulo \(p^b\); extend the right-hand formula to all d for
the upper bound. Orthogonality bounds the sum of squared moduli by
\[
 p^b \sum_{v\bmod p^b}
       |\mathbb E[\xi_e\,1_{B_e=v\bmod p^b}]|^2
 \ \le\ p^b\sum_v\Pr(B_e=v\bmod p^b)^2
 \ \le\ p^{b-\min(b,K)} .
\]
The last step uses uniformity at precision \(\min(b,K)\). This proves (1).
The word-dependent phase \(\xi_e\) prevents claiming exact zero in general.

If y is prescribed modulo \(p^{m+s}\), one may instead parameterize just
the \(p^s\) lifts of t in a class modulo \(p^m\). Since \(R(x)=R(-p)\bmod
p^s\), the same orthogonality argument gives the pointwise bound
\[
 \sum_{t}\left|\mathbb E_e\,e_{m+s}^*(t R(x))\right|^2
 \le p^{(s-K)_+}. \tag{2}
\]
In both inequalities one may multiply each summand by a nonnegative
tail weight depending on \(u,y_0\). For independent rows that tail weight
is exactly the remaining squared Fourier coefficient, because
\(P_{p+i}(x)=P_p(x)P_i(x+p)\).

At a terminal row with \(g\ge1\) digits to fill and \(p^g\mid y\), the sum
over primitive characters modulo \(p^g\) is zero if \(g\le K\), since the
row law is uniform. It is at most \(p^{g-K}\) if \(g>K\), by the same
collision bound. For one fixed starting x and fixed row laws let
\(D_k(x)\) be the sum of the squared magnitudes over primitive characters
at level k, and \(s_1,\ldots,s_{\ell-1}\) the completed row valuations
before the terminal row. Repeated use of (2) gives
\[
 D_k(x)=0\ \text{if }g\le K;\qquad
 D_k(x)\le p^{g-K+\sum_{i<\ell}(s_i-K)_+}\ \text{if }g>K .
\]
For the sum over all \(x\bmod p^k\) with that same valuation itinerary,
use (1) in place of (2) and replace each \((s_i-K)_+\) by
\((\min(2s_i,m_i+s_i)-K)_+\), where \(m_i=k-\sum_{j\le i}s_j\).
The terminal parameter is prescribed modulo \(p^g\), so there is no
extra factor there. These are upper bounds only. In particular, they
do not yield strict contraction sufficient to pay for an unbounded g.

## 2. A family of small primitive phases in an actual integer window

Fix \(p\ge7\) and a positive multiple n of \(p^h\), possibly of higher valuation.
Let \(p\le M\le n-2\), \(M<p^h\), \(D=v_p(M!)\le h\), and
\(M!\le p^h/100\). For \(0\le j\le M\), put
\[
 b_j=(n-1-j)!/(n-1-M)!,\qquad y_j=t b_j/p^{D+h}\pmod1 .
\]
**For every unit residue of t modulo \(p^D\)**, there is a lift t
modulo \(p^{D+h}\) such that
\[
 \|y_j\|\le |w_j|+\frac{M!}{2p^h j!},\qquad
 w_j=0\ (j<p),\quad |w_j|\le\frac1{2j}\ (j\ge p).
 \tag{3}
\]
Here norms are distances to the nearest integer. Indeed,
\(v_p(b_j)=D-v_p(j!)\), so \(x_j=n y_j\) on the circle depends only
on t modulo \(p^D\); it is zero for \(j<p\). Set \(w_0=0\) and recursively
take \(w_j=\operatorname{center}(x_j-w_{j-1})/j\), where centering
is applied to the **difference** modulo one. The bounds are immediate.
Since \(b_M=1\), admissible \(y_M\)'s form a grid of mesh \(p^{-h}\).
Choose the lift closest to \(w_M\). Now \(y_{j-1}=x_j-jy_j\) on the
circle propagates the error backwards with factors j, giving (3).

Partition offsets into rows \(I_r=[rp,(r+1)p)\cap[0,M]\). Let
\(L_r=\sum_{j\in I_r}\|y_j\|\). The total error in (3) is at most
\(e/200<0.014\). The ideal row sums have bounds 0 for \(r=0\),
\[
 \tfrac12\sum_{\nu=p}^{2p-1}1/\nu
 \le \tfrac12\big(1/p+\log 2\big)<0.419
 \quad (r=1)
\]
and \(1/(2r)\) for \(r\ge2\).
Thus \(\max_r L_r<0.45\) and \(\sum_r L_r^2=O(1)\) absolutely.
For **any** binary word law within each row, its character values lie
on a circular arc of length at most \(L_r\) turns; their average has
magnitude at least \(\cos(\pi L_r)\). If the rows are independent, the
full coefficient has magnitude at least
\[
 \prod_r\cos(\pi L_r)\ge\exp(-C\sum_r L_r^2)\ge c_0>0
\]
for absolute constants, since \(-\log\cos(\pi t)=O(t^2)\) on
\([0,0.45]\). The selected lift does not depend on the row law.
This supplies at least \(\varphi(p^D)\) such primitive modes and works
up to \(M\sim h\log p/\log h\) for fixed p and growing h.

This is an obstruction to **uniform primitive Fourier decay from this
terminal window alone**, not an obstruction to the conjecture.
The width is below even the entropy threshold for full coverage;
earlier rows, larger windows, or correlations may still work.
