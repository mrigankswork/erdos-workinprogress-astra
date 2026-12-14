# #404: a global Hamming-distance condition at a true integer gate

**Partial result, not a proof or disproof.** Everything here is for ordinary
positive integer indices with strictly binary coefficients. The earlier
short-window argument in *Phase filtration* uses reflected factorial
ratios. Here the key extra step is to reflect *every partial difference*
after bounding its total span. This reaches modifications supported at
arbitrarily separated indices, not just inside a prescribed terminal window.

## 1. Distinct upper lifts require many bit flips

Fix an odd prime \(p\). Let \(n\) be any positive multiple of \(p^h\)
with \(h=v_p(n)\ge2\), and put \(V=v_p((n-1)!)\).
Consider two words on any subset of \(1,\ldots,n-1\), zero elsewhere.
Suppose their ordinary factorial sums \(A,B\) satisfy
\[
 v_p(A-B)=V+g-1,\qquad 2\le g\le h.
\]
Write \(m\) for their Hamming distance and \(J\) for the distance from
the earliest difference to \(n-1\). Then, putting \(L=\log_p n\),
\[
 \boxed{\quad J+1\le(4pL)^m,\qquad
 g\le [4p(1+\log_p J)]^m
 \le [4p(1+m\log_p(4pL))]^m.\quad}                 \tag{1}
\]
In particular, at the endpoints **\(n=p^h\)**, any two lifts with the
same lower \(V+h-1\) digits and different next digit must differ in at least
\[
 \left(\tfrac12-o(1)\right)\frac{\log h}{\log\log h}                     \tag{2}
\]
bits **anywhere in the whole prefix**. This holds uniformly for all
\(g\ge c h\), for any fixed \(0<c\le1\), and also when \(L=O(h^C)\)
for any fixed \(C\). If all the differences lie in a polynomial-length
terminal window \(J\le h^C\), the coefficient \(1/2\) improves to \(1\).
The constants in these asymptotic statements may depend on the fixed
parameters, not on the two words. There is no restriction on how the
words were chosen or on any dependence between blocks of bits.

### Proof

Write the difference as \(\sum_{i=1}^m c_i a_i!\) with increasing
positive \(a_i\) and \(c_i\in\{-1,1\}\). Put
\(J=n-1-a_1\), \(d_i=a_i-a_1\), and \(d_{m+1}=J\). If \(J\le1\)
there is no such pair: after factoring out \((n-2)!\), the signed
combination of the last two terms is \(u+(n-1)v\), with
\(u,v\in\{-1,0,1\}\). It is either a unit or divisible by \(p^h\),
since \(p\) is odd and \(|u-v|\le2\). Thus \(J\ge2\).

Define
\[
 S_r=\sum_{i\le r}c_i\,a_i!/a_1!,\qquad
 e_r=
 \begin{cases}
 v_p(a_{r+1}!/a_1!),&r<m,\\
 V+g-1-v_p(a_1!),&r=m.
 \end{cases}
\]
Every \(S_r\) is a nonzero ordinary integer because positive factorials
are strictly superincreasing: the sum of all smaller positive factorials
is less than the next one. Also \(p^{e_r}\mid S_r\), by subtracting
the later terms for \(r<m\). Consequently
\[
 \lfloor d_{r+1}/p\rfloor\le e_r\le\log_p|S_r|
       \le 1+L d_r .
\]
The last bound uses \(|S_r|\le2a_r!/a_1!\le2n^{d_r}\).
We obtain \(1+d_{r+1}\le4pL(1+d_r)\). Iteration from \(d_1=0\)
proves the first inequality of (1).

Now replace \(n\) by zero in the integer products for each \(S_r\):
\[
 S_r\equiv T_r:=\sum_{i\le r} c_i(-1)^{d_i}\frac{J!}{(J-d_i)!}
                  \pmod {p^h}.
\]
All \(T_r\) are nonzero. Indeed after division by \(J!\), the reciprocal
factorials at indices \(0,1\) give an integer; the absolute sum over
\(j\ge2\) is \(e-2<1\). Among those latter indices a first nonzero term
strictly dominates all its successors, and the term at \(j=J\ge2\)
is present. Also \(|T_r|\le 3 J^{d_r}\), by comparing each factorial
ratio with \(J^{d_i}\) and summing the geometric series. Hence
\[
 \min(e_r,h)\le 1+d_r\log_p J.                                         \tag{3}
\]
Let \(t\) be the first \(r\) with \(e_r\ge g-1\); it exists since
\(e_m\ge g-1\). For \(r<t\) the left side in (3) is \(e_r\), so
\(1+d_{r+1}\le4p(1+\log_p J)(1+d_r)\).
At \(r=t\), (3) implies \(g\le2+d_t\log_p J\).
This proves the second bound in (1); the last follows from the first.

For \(L=O(h^C)\), if \(m>\log h\) there is nothing to prove in (2).
Otherwise the logarithm of the last bracket in (1) is at most
\(2\log\log h+O_{p,C}(1)\). Use \(\log g=\log h+O_c(1)\).
For \(J\le h^C\) use the middle bound instead. This proves all assertions.

## 2. Consequence for overlapping correction schemes

At \(n=p^h\), fix the factorial sum below precision
\(V+\lfloor h/2\rfloor\). To realize *all* lifts through precision
\(V+h\), retaining only one word per lift, requires a binary code with
\(p^{h-\lfloor h/2\rfloor}\) codewords and minimum Hamming distance
at least (2). In particular, if all changes are confined to an arbitrary
pool of \(r\) positions, with all other bits frozen, then
\[
 r\ \ge\ (h-\lfloor h/2\rfloor)\log_2p+
   \left(\frac{1}{4\log2}-o(1)\right)
       \frac{(\log h)^2}{\log\log h}.                                 \tag{4}
\]
Indeed the balls of radius \(b=\lfloor(d-1)/2\rfloor\) for a lower
bound \(d=(1/2-o(1))\log h/\log\log h\) on that distance are disjoint.
Thus \(2^r\ge p^{h-\lfloor h/2\rfloor}\binom rb\).
Now \(r\gg h\) and \(\binom rb\ge(r/b)^b\), proving (4). In a
polynomial-length terminal window the second coefficient doubles.

This is a limitation of bounded local moves or of covering every upper
lift from one fixed lower target. It does not forbid *one* desired lift.
It cannot by itself exclude a solution of the original problem.

## Scope and prior comparison

The [Davis collection](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/)
presents growing-prime lower bounds and typical-parameter results,
not a fixed pair. The [formal statement](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB404%C2%BB/)
asks for a strictly increasing sequence of positive indices. The earlier
local note *Phase filtration* obtains short-window injectivity independently
of the global estimate above. No priority or full-solution claim is made.
