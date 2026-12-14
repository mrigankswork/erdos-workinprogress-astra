# Uniformity and compatible integer starts for the polynomial-depth theorem

**Partial results for Erdős #404.** The companion polynomial-depth
theorem works on any sufficiently large fixed prime and, explicitly,
at \(p=1009\). It holds **uniformly in every arithmetic progression
of length \(N\) with step prime to \(p\)**, for the threshold
\(\lfloor N^\beta\rfloor\). The progression may be arbitrarily far
from zero. There is also an almost-everywhere statement for all lifts
of an entire p-adic digit prefix.

Use the companion notation \(0<\beta<c_p=(1-2/p)/(3+2/p)\),
\(K\subset\mathbb Z_p\) for the exact zero parameters and
\(b_p=\mu(K)\) for their Haar probability. Let \(E_m\) be the clopen
set of parameters at which a binary word starting with 1 gives zero
modulo \(p^m\), so \(E_m\downarrow K\).

## 1. Explicit prime

At \(p=1009\), the two disjoint row alphabets used in Section 1 of
the polynomial-depth proof exist. The same exact test appears in
*One fixed integer start with power-sparse repetitions*. In reverse
offsets the row weights are \((-1)^j/j!\), up to one common unit.
The following bitset code takes unions with cyclic translates by the
successive weights.

~~~python
import math
p=1009
assert all(p % d for d in range(2,math.isqrt(p)+1))
q=p*p
mask=(1<<q)-1
for first,last in [(0,23),(64,88)]:
    S=1
    for j in range(first,last+1):
        u=(-1)**j * pow(math.factorial(j),-1,q) % q
        S |= ((S<<u) & mask) | (S>>(q-u))
    assert S == mask
~~~

For the positive measure claim in that section take \(B=\lfloor\ell/4\rfloor\)
at \(\ell\ge16\). Since \(B^{\log_2\ell}\le\ell^{\log_2\ell-2}\),
the truncated expectations there sum to at most
\[
 \sum_{\ell\ge16} 2\ell^{\log_2\ell}p^{3-3\ell/8}
 \le \frac54\,\frac{131072}{p^3}.
\]
Indeed the first term is \(131072/p^3\) and each ratio is at most
\(\exp(8/16)p^{-3/8}<1/5\), by differentiating
\((\log t)^2/\log 2\) for \(t\ge16\).
The cutoff failure probabilities at those levels sum to at most
\(\sum_{j\ge4}(16j+6)p^{-j}<100p^{-4}\), by grouping four levels
per \(j\). Adding the initial \(15/p^2\) and twice the expectation
bound still gives less than one. Thus \(G_\infty\) has positive
measure explicitly and \(c_{1009}=1007/3029>0.332\).
Also \(b_p>0\): for \(x\equiv-2\bmod p\) choose the first two terms
with normalized sum \(x+2\). Dividing by \(P_2(x)=(x+1)(x+2)\)
gives \(1/(x+1)\) when \(x\ne-2\). For \(x+2\in G_\infty\) the tail
covers its negative, and the exceptional point \(x=-2\) is immaterial.

## 2. Almost every successful parameter has entire balls of long precision

For \(\mu\)-almost every \(x\in K\), for **every sufficiently large**
\(d\) one has
\[
 \boxed{\displaystyle x+p^d\mathbb Z_p\ \subseteq\
                 E_{\lfloor p^{\beta d}\rfloor}.}                       \tag{A}
\]
In particular a single such \(x\) yields compatible ordinary residue
truncations, and every positive integer lift of each sufficiently long
prefix has the same guaranteed depth. The parameter \(x\) need not
itself be an ordinary integer.

Here are the details. In Section 2 of the polynomial-depth proof put
\(X=p^d\), \(L=d\), \(B=\lfloor c_p d\rfloor\) and
\(m=\lfloor p^{\beta d}\rfloor\). Allow any list of starting parameters
\(z\in p\mathbb Z_p\) distinct modulo \(p^d\), one choice per class
or fewer. For **each fixed** \(0\le j\le m\), their translates
\(y=z+jp\) remain distinct modulo \(p^\ell\) for every \(\ell\ge d\).
The number exceptional at this offset, meaning that
\(v_p(y+ip)>B\) for some \(1\le i\le d+B\), is at most
\((d+B)p^{d-B-1}\) by counting classes modulo \(p^{B+1}\).
The sum of \(A(y)\) over the other parameters in the list is at most
\(p^{(1-c_p)d+o(d)}\), by the same (2) and (3) as in the companion
proof. The bounds are independent of the choice of representatives.

Summing over offsets and applying Markov, the number violating (4)
of that proof is at most \(p^{(1-c_p+\beta)d+o(d)}\). This remains an
upper bound for the number of **entire classes modulo \(p^d\) having
even one bad lift**: choose one offending representative in each such
class and apply the just-proved uniform bound to that list. The
corresponding union of classes has Haar measure at most
\(p^{-(c_p-\beta)d+o(d)}\), summable in \(d\). The argument also applies
to p-adic parameters where a valuation might be infinite: any such
jump inside the tested window is exceptional, and otherwise all the
finite formulas used there remain valid.

By Borel–Cantelli, for almost every \(z\in p\mathbb Z_p\), every lift
of \(z\bmod p^d\) passes (4) for all sufficiently large \(d\). Apply
this outside a null set simultaneously to every eligible positive
integer translate \(z=x+j_0\) of \(x\). By the translation argument
of Section 3 there, almost every \(x\in K\) admits a fixed \(j_0,R\)
with \(x\in C_{j_0,R}\) and \(W_\infty(x+j_0)\le1/2\).
For \(d\ge R+1\), the prefix condition and \(W_d(x+j_0)\le1/2\)
are unchanged by passage to any lift of \(x\bmod p^d\).
The whole cylinder therefore passes the proof at precision \(m\),
as asserted. The projected bad-lift classes for the window test even
have a limsup of Hausdorff dimension at most \(1-c_p+\beta\), by
summing the corresponding powers of ball diameters. This dimension
claim concerns the window test only, not the null set in the translation
argument.

## 3. Uniform arithmetic progressions

For \(N\to\infty\) and any positive integers \(u,v\) with \(p\nmid v\),
\[
 \frac1N\#\{0\le i<N:g_p(u+vi)\ge\lfloor N^\beta\rfloor\}
     = b_p+o(1),
\]
where the error is **uniform in \(u,v\)**.
Take \(d=\lceil\log_p N\rceil\), \(m_d=\lfloor p^{\beta d}\rfloor\)
and \(H_d\) the union of the classes modulo \(p^d\) wholly contained
in \(E_{m_d}\). By (A), \(\mu(H_d)\to b_p\): the lower bound follows
by integration on \(K\), and the upper bound follows from
\(H_d\subseteq E_{m_d}\). For any fixed \(s\), eventually
\(H_d\subseteq E_s\). The progression is distinct modulo \(p^d\)
and equidistributed modulo \(p^s\) up to a counting error at most
\(p^s\). Its proportion in \(E_s\setminus H_d\) is at most
\((p^d/N)\mu(E_s\setminus H_d)\le p\mu(E_s\setminus H_d)\).
Thus the lower limit is at least \(\mu(E_s)-p(\mu(E_s)-b_p)\),
uniformly. The upper limit is at most \(\mu(E_s)\) by the fixed-level
test. Send \(s\to\infty\) to finish.

**Scope.** The simultaneous assertion (A) is still an almost-everywhere
statement. All positive integers together have Haar measure zero. The
proof does not identify even one positive integer in \(K\).
