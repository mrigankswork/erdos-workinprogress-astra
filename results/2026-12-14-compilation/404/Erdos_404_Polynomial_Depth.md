# Erdős #404: polynomial depth at the full limiting density

**Partial theorem.** Write \(g_p(a)=f(a,p)-v_p(a!)\) for the excess
valuation of a finite sum of distinct factorials with prescribed least
index \(a\). Let \(b_p\) be the Haar probability of \(x\in\mathbb Z_p\)
for which
\[
 1+\sum_{i\ge1}e_i P_i(x)=0,\qquad
 P_i(x)=\prod_{s=1}^i(x+s),\qquad e_i\in\{0,1\}.
\]
For every sufficiently large fixed prime \(p\), put
\[
 c_p=\frac{1-2/p}{3+2/p}.
\]
For each fixed \(0<\beta<c_p\),
\[
 \lim_{X\to\infty}\frac1X\#\{1\le a\le X:g_p(a)\ge\lfloor X^\beta\rfloor\}
 =
 \lim_{X\to\infty}\frac1X\#\{1\le a\le X:g_p(a)\ge\lfloor a^\beta\rfloor\}
 = b_p .
\]
In particular, any fixed exponent below \(1/3\) works for all sufficiently
large primes. The sums have binary coefficients throughout. No positive
integer start is shown to work to *all* precisions.

The [Davis collection](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/)
already achieves the full density at a large fixed multiple of
\(\log_p X\), using two disjoint row laws and a translation argument.
The point here is to pass from logarithmic to **polynomial** precision
by summing relative Fourier losses on overlapping windows of the actual
integer orbit. The local estimates used below are proved in the companion
note *Full dimension at every fixed start and every odd prime*, Sections
1–3. Only that part of the note is needed; in particular the dimension
assertion by itself would not suffice.

## 1. Row estimates

Use two disjoint groups of positions in \(0,\ldots,p-1\), each with one
binary word for every possible value of \(R(-p)\bmod p^2\), where
\(R(y)=\sum_{i=0}^{p-1}e_iP_i(y)\) and \(P_0=1\). For all sufficiently
large primes the two groups exist: two disjoint consecutive segments of
length \(\lfloor p/3\rfloor\) suffice by the [short-product theorem](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/hankel/)
with modulus \(p^2\), since all the weights are units and their successive
ratios are consecutive integers. Alternatively use four groups of
dyadic bands in the carry-entropy proof. Choose one of the \(p^2\)
representatives uniformly in every row independently, for each group
separately.

For a parameter \(z\in p\mathbb Z_p\) and either group, let
\(Z(z)=\sum_{i\ge0}e_iP_i(z)\) under these independent row choices. Put
\[
 D_k(z)=\sum_{t\bmod p^k,\ p\nmid t}
 \left|\mathbb E\,\exp(2\pi i(tZ(z)\bmod p^k)/p^k)\right|^2,\qquad
 T_k(z)=1+\sum_{i=1}^k D_i(z).
\]
Then \(T_k=p^k\sum_b\Pr(Z(z)=b\bmod p^k)^2\). In particular \(T_k<2\)
implies support size greater than \(p^k/2\); if this holds for both
groups, their independent sum covers **every** residue modulo \(p^k\)
by pigeonhole. The supports are disjoint in the factorial indices.
Write \(F_k=D_k^{(1)}+D_k^{(2)}\) for the two groups and
\(W_n=\sum_{k\le n}F_k\), with \(W_\infty=\lim_n W_n\).

We record the two estimates to specify exactly how the companion proof
is being used. For positive integer \(z\) and \(V_j(z)=v_p(P_{jp}(z))\),
\(V_0=0\), either group satisfies
\[
 \frac{T_k(z)}{T_{k-1}(z)}
 \le 1+D_{k-V_j(z)}(z+jp) \quad(V_j(z)<k).                 \tag{1}
\]
This follows by grouping the primitive frequencies by their reduction
modulo \(p^{k-V_j}\) and bounding the sum of the squared prefix factors
over each class by \(T_{V_j}\) via orthogonality. In particular it uses
one fixed law simultaneously at all precisions.

For \(1\le B<\ell\), let \(\mathcal G(\ell,B)\) be the residue classes
of \(x\bmod p^\ell\) with \(p\mid x\) and all
\(v_p(x+ip)\le B\) for \(1\le i\le\ell\). Set \(\delta=2/p\).
The reverse bound of the companion proof, with \(\sigma=2\), gives
\[
 \sum_{x\in\mathcal G(\ell,B)}F_\ell(x)
 \le 2\ell^2 B^{\log_2\ell}\,p^{\delta\ell+2B+2}.           \tag{2}
\]
The explicit prefactor follows from at most \(\ell^2\) choices of the
terminal depth and number of preceding rows and at most \(\log_2\ell\)
ambiguous reverse steps, each with at most \(B\) choices. This is a
**sum**, not a Haar average.

The set \(G_\infty=\{z\in p\mathbb Z_p:W_\infty(z)\le1/2\}\) has positive
measure for all sufficiently large \(p\). Here are details without
assuming a separate sampling result. Under normalized Haar probability
on \(p\mathbb Z_p\), the first 15 levels all vanish unless one of the
first 15 row jumps exceeds 2, an event of probability at most \(15/p^2\).
Indeed for level \(k\), the row crossing that level has parameter
\(-p\bmod p^g\) at the remaining precision \(g\le2\); its uniform word
residue kills every primitive character. For \(\ell\ge16\) take
\(B=\lfloor\ell/4\rfloor\). The probability of violating this cutoff
is at most \(\ell p^{-B}\). The expectation of \(F_\ell\) on the good
set, counting zero off that set, is bounded by (2) times \(p^{1-\ell}\).
The sums of both bounds tend to zero as \(p\to\infty\): for \(p\ge16\)
the latter terms are at most
\(2\ell^{2+\log_2\ell}p^{3-3\ell/8}\), summable uniformly and tending
individually to zero. A union bound and Markov prove the assertion.

## 2. Summing overlapping losses

Let \(m=\lfloor X^\beta\rfloor\), \(L=\lceil\log_p(3X)\rceil\),
\(c=(1-\delta)/(3+\delta)\), \(B=\lfloor cL\rfloor\).
All estimates hereafter are as \(X\to\infty\) with \(p,\beta\) fixed.
Among multiples \(x\) of \(p\) in \([1,3X]\), call \(x\) exceptional
if one of \(v_p(x+ip)\), \(1\le i\le L+B\), exceeds \(B\).
There are \(O_p(L(Xp^{-B}+1))=X^{1-c+o(1)}\) or fewer such \(x\),
by counting a single residue class modulo \(p^{B+1}\) at each offset.
For the other multiples put
\[
 A(x)=\sum_{\ell=L}^{L+B}F_\ell(x).
\]
For every such \(\ell\), the sampled \(x\)'s are distinct modulo
\(p^\ell\) and belong to \(\mathcal G(\ell,B)\). Hence (2) gives
\[
 \sum_{x\ {\rm nonexceptional}} A(x)
 \le p^{\delta(L+B)+2B+O_p(\log^2(2L))}
 = X^{1-c+o(1)},                                           \tag{3}
\]
using \(\delta+(2+\delta)c=1-c\).

For each positive multiple \(z\le2X\) of \(p\), consider the \(m+1\)
starts \(z+jp\), \(0\le j\le m\). They are in \([1,3X]\) for large \(X\).
Each \(x\) lies in at most \(m+1\) such windows. It follows that all
but \(O(X^{1-c+\beta+o(1)})=o(X)\) starting multiples \(z\le2X\) obey
both conditions
\[
 \text{no member is exceptional},\qquad
 \sum_{j=0}^{m} A(z+jp)\le 1/10 .                           \tag{4}
\]
For the second condition this uses (3) and Markov, with exceptional
windows already discarded.

Fix such a \(z\). For \(L<k\le m\), choose \(j\) maximal with
\(V_j(z)\le k-L\). Then \(0\le j\le m\) as \(V_j\ge j\), and
\[
 L\le \ell=k-V_j(z)<L+v_p(z+(j+1)p)\le L+B.
\]
Each pair \(j,\ell\) occurs at most once as \(k\) varies. For each
group, (1) and (4) imply
\[
 T_m(z)\le T_L(z)\,
       \exp\left(\sum_{j=0}^m A(z+jp)\right)
       \le T_L(z)e^{1/10}.
\]
Consequently **if \(W_L(z)\le1/2\)**, both groups have
\(T_m(z)\le(3/2)e^{1/10}<2\) and the tail covers all residues modulo
\(p^m\). This is the step that extends a logarithmic starting window to
polynomial depth without assuming independence of the overlapping tests.

## 3. Recovering the complete limiting density

Use normalized Haar measure on \(\mathbb Z_p\). Let \(K\) be the set
of parameters in the statement, of measure \(b_p\). For fixed positive
integers \(j,R\), let \(C_{j,R}\) require \(p\mid x+j\),
\(v_p(P_j(x))\le R\), and some initial binary word with
\[
 v_p\left(1+\sum_{i=1}^{j-1}e_iP_i(x)\right)\ge v_p(P_j(x)).
\]
These are finite congruence conditions modulo \(p^{R+1}\).
For fixed \(J,R\), write
\[
 U_n=\bigcup_{j=1}^{J}
 \{x\in C_{j,R}: W_n(x+j)\le1/2\},\qquad n\in\mathbb N\cup\{\infty\}.
\]
As \(n\to\infty\) these decrease to \(U_\infty\), since the union
is finite. Each \(U_\infty\subseteq K\): the tail covers every residue
at every precision and hence every p-adic target by compactness.
Conversely, almost every \(x\in K\) has some \(j\ge1\) with
\(x+j\in G_\infty\), by ergodicity of translation by 1 on
\(\mathbb Z_p\). Indeed the union of the backward translates has
positive measure, is invariant up to a null set by nesting and measure
preservation, and hence has full measure (an invariant indicator has
all nonconstant Fourier coefficients zero). Excluding the countably
many negative integers, its zero word supplies the prefix condition
with some finite \(R\). Thus \(\mu(U_\infty)\uparrow b_p\) as
\(J,R\to\infty\).

For fixed \(J,R\), the proportion of \(1\le a\le X\) in \(U_L\)
tends to \(\mu(U_\infty)\). To see the lower bound, for any fixed
\(d\ge R+1\), \(L\ge d\), the set \(U_d\setminus U_L\) is a union
of classes modulo \(p^L\), with \(p^L\le3pX\). Its sampled proportion
is at most \(3p\,\mu(U_d\setminus U_\infty)\) because each class occurs
at most once. The proportion in \(U_d\) tends to its measure by
periodicity. Send \(d\to\infty\); the upper bound follows from
\(U_L\subseteq U_d\).

All but \(o(X)\) of these sampled \(a\)'s satisfy (4) at each eligible
\(z=a+j\), since \(J\) is fixed and \(a+j\le2X\). Using the successful
prefix and the full tail at precision \(m\) to cancel the quotient by
\(P_j(a)\) proves \(g_p(a)\ge m\). Truncation is finite since the
remaining products vanish at that precision. Sending \(J,R\to\infty\)
gives the required lower bound \(b_p\) for the first limit and
therefore the second. For either threshold and any fixed precision
\(d\), apart from finitely many initial integers, successful starts
must already admit zero modulo \(p^d\). The density at that fixed level
is its Haar measure by periodicity. These closed congruence sets decrease
to \(K\) by compactness, proving the matching upper bound.

**Boundary.** A density of starting integers at growing depth, even a
polynomial depth, is not membership of one fixed positive integer in
the intersection over all depths.
