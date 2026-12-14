# Erdős #404: recursive carries with logarithmic coefficient caps

**A relaxation, not a solution.** The prime and starting integer stay fixed. The argument gives a positive, target-independent correction for arbitrarily high jumps with **linear** rather than quadratic single-jump coefficient caps. Combining with the marked rows and rolling normalization of *One fixed integer start with power-sparse repetitions*, at the explicit prime \(p=1009\) one can simultaneously take
\[
 c_1=1,\quad c_i\in\mathbb Z_{\ge0},\quad
 \sum_{i\ge1} c_i i!=0\text{ in }\mathbb Z_p,\qquad
 \sum_{i\le N}(c_i-1)_+\ll N^{0.669},\qquad
 c_i\ll\log(2i).
\]
The previous per-site bound in the elementary construction was \(O(\log^3(2i))\). This note uses **all** the positions in a short window for the correction, rather than the grouped-digit construction for uniformly sparse sites. It does not assert that all caps are one, or even bounded independently of the index.

## 1. Local theorem

Fix \(p\ge5\) prime, write \(W(u)=v_p(u!)\), and let \(p\mid n,\ n\ge2p,\ h=v_p(n)\). There are integers \(M=M(h)\) satisfying
\[
 M!\ge p^h,\qquad M\le(p-1)h,\qquad
 M\sim h\log p/\log h
\]
and a constant \(C_p\) such that the nonnegative sums on indices \(n-1-M,\ldots,n-1\) with each coefficient at most \(C_p h\) represent **all** multiples of \(p^{W(n-1-M)}\) modulo \(p^{W(n)}\). Thus the price of allowing every such choice is \(O_p(h^2/\log(2+h))\) total copies per trigger. All indices are at least \(p\): for \(h=1\) use \(n\ge2p\); for \(h\ge2\) use \(p^h-1-(p-1)h\ge p\).

Write \(m_0(h)\) for the least integer with \(m_0!\ge p^h\). It is at most \((p-1)h\) by \((p-1)!\ge p\). For all large \(h\), take \(Q\) to be the least power of \(p\) at least \(2p\log_p((p-1)h)\), and \(M\) the least integer at least \(m_0(h)\) congruent to \(-1\bmod Q\). Then \(M=m_0(h)+O_p(\log h)\); the stated bounds and asymptotic follow from Stirling. For all bounded exceptional \(h\), set \(M=m_0(h)\).

For large \(h\), every multiple of \(p\) of the form \(n-i\), \(1\le i\le M\), is an earlier gate of height \(r=v_p(i)<h\), since \(M\le(p-1)h<p^h\). Its own correction window is contained in the big window:
\[
                       M-i\ge M(r).                                      \tag{1}
\]
Indeed if \(p^r\le Q\), then \(M-i\equiv-1\bmod p^r\), so \(M-i\ge p^r-1\ge(p-1)r\). Otherwise \(M-i\ge Q-1\ge(p-1)\log_p M\). These lower bounds both suffice. In particular, even when a large earlier gate is very near the left endpoint, the rounding has left enough room.

## 2. Construction

Put \(a=n-1-M\), \(D=W(M)\) and \(b_j=(n-1-j)!/a!\), \(0\le j\le M\). Then \(W(n-1)-W(a)=D\le h\) by \(v_p(n-j)=v_p(j)\) for \(1\le j\le M\) and Legendre's bound. We need coverage modulo \(p^{h+D}\) after division by \(a!\).

First use the elementary signed mixed radix:
\[
 b_j\equiv (-1)^{M-j}M!/j!\pmod{p^h},\qquad
 \sum_{j=1}^M c_j b_j,\quad 0\le c_j<j.
\]
These sums fill every class modulo \(p^h\). In fact before reduction the signed model spans a translated interval of length \(M!\): reverse each negatively signed digit, then use the usual mixed radix. The remaining error is divisible by \(p^h\). As \(v_p(n)=h\), it suffices to cover every class modulo \(p^D\) by \(\sum_{j=1}^M d_j b_j\), then to add
\[
               n\sum_{j=1}^M d_j b_j
                  =\sum_{j=1}^M d_j(b_{j-1}+j b_j).                       \tag{2}
\]
This step is an exact identity, not a formal derivative. For bounded initial heights use another mixed radix for \(d_j\); this proves the local claim with bounded cost there.

For large \(h\) obtain the \(d_j\) recursively. In the original units we must cover multiples of \(p^{W(a)}\) modulo \(p^{W(n-1)}\). Process every multiple \(m\) of \(p\) in \([a+1,n-1]\) in increasing order. Its height is smaller, and (1) places its correction window inside \([a,n-2]\). The residual already vanishes modulo \(p^{W(m-1)}\), hence in particular modulo the valuation power at the left end of the correction window. Apply the local theorem at \(m\) to make the residual zero modulo \(p^{W(m)}\). At the end the target is met. Divide out \(a!\) (a unit times \(p^{W(a)}\)) to obtain the required digits. Overlapping windows add coefficients; the next calculation pays for all overlaps.

## 3. Bounding the worst coefficient

Let \(F(h)\) denote the largest coefficient used by this construction at any gate of height \(h\), over all targets. This is finite by the recursion. Let
\[
 L=\lfloor\log_p M\rfloor,\qquad L'=\lfloor\log_p((p-1)L)\rfloor.
\]
At one position the overlapping windows contributing to a \(d_j\) have at most one endpoint of each height \(r\), since their length \(M(r)+1\le p^r\) and such endpoints are spaced by at least \(p^r\). Moreover at most one has height above \(L'\): two such endpoints would differ by more than \((p-1)L\), whereas both lie within a common interval of length at most \((p-1)L\). All heights are at most \(L\). By (2),
\[
 F(h)\le M+(M+1)\left(\max_{1\le r\le L}F(r)+\sum_{1\le r\le L'}F(r)\right). \tag{3}
\]
The leading factor here must not be rounded up to a fixed multiple of \(M\) at each recursion.

To solve (3), define \(E(u)=u(1-1/\sqrt{\log(e^4+u)})\), positive and increasing for \(u>0\). Stirling and the rounding rule give
\[
  (M+1)L/h=1+O_p(1/L),\quad M/h=O_p(1/L),\quad L'=O_p(\log L).
\]
For the first estimate, \(\log_p(m_0!)=h+O_p(\log m_0)\), and rounding changes this by \(O_p((\log h)^2)\); thus \(M\log_p M=h+O_p(M)\). Suppose inductively that \(F(r)\le C E(r)\) for \(r<h\), \(C\ge1\). Dividing (3) by \(Ch\) gives at most
\[
  1-1/\sqrt{\log(e^4+L)}+O_p((1+\log^2 L)/L)
  \le 1-1/\sqrt{\log(e^4+h)}
\]
for all sufficiently large \(h\), since \(L\asymp_p\log h\). Choose \(C\) to handle the remaining finitely many cases. This proves the claimed \(O_p(h)\) cap.

## 4. Global use and limits

Use just these new correction laws at the marked rows of *One fixed integer start with power-sparse repetitions*, with no change to which rows are marked or to the 49 binary positions. Each correction is sampled independently by choosing a representative uniformly over the classes in the local theorem and is attached at its first possible position. Its uniformity up through the gate is exactly what the rolling normalization there requires.

For a fixed positive index \(i\), all endpoints contributing to it satisfy \(1\le n-i\le 1+(p-1)h\) and \(h\le\log_p n\), hence \(h\le H=O_p(\log(2i))\). As in Section 3 at most one such endpoint has height above \(\log_p((p-1)H)\), and each height contributes at most one endpoint. Summing the local caps gives \(O_p(H+(1+\log H)^2)=O_p(\log(2i))\) copies. The total budget through \(N\) is bounded by the trigger count through \(N+O_p(\log(2N))\) times \(O_p(\log^2(2N))\). At \(1009\) the exponent \(2/3+2/1008\) before logarithms is below \(0.669\). Wilson's pair supplies the start \(1!\) just as in the companion proof.

The [Davis collection](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/) distinguishes typical starts and growing primes from the open fixed-pair problem. All gates here are at ordinary positive indices. The recurrence uses non-binary digits already in its first mixed radix, so the fixed-pair distinct-factorial question is not settled.
