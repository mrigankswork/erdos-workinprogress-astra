# A fair-bit envelope for Erdős #404: approaching three eighths

**Partial result only.** The varying-start, unit-step-modulo-\(p\)
progression theorem (1) of *A high-moment transfer past the one-third
exponent* holds with
\[
 \beta=0.3749\quad(p=1009),\qquad
 \text{or any fixed }0<\beta<3/8\quad
 \text{for all sufficiently large fixed primes }p=p(\beta)\text{ or larger}.
\]
The two conclusions of *Fixed integer starts: consequences of the
high-moment transfer* then hold with \(\gamma=1-\beta\). In particular
at \(p=1009\), fixed binary sums occupy at least
\(p^{k-O_{p,a}(k^{0.6251})}\) targets modulo \(p^k\) for every prescribed
least index \(a\), after division by \(a!\). No fixed pair with
unbounded binary gain is found.

This proof modifies Sections 1–4 and the fixed-start addendum of the
companion result. The physical choices are now **independent fair bits
at every position** of the free tail. No positions are spent on reserved
two-digit alphabets. All auxiliary signed coefficients below occur only
in upper bounds for Fourier sums.

## 1. Three analytic factors in place of physical lanes

For a phase \(z\) in turns use
\[
 U(z)=1-\tfrac16\sin^2(\pi z)
 =\tfrac{11}{12}+\tfrac1{12}\cos(2\pi z),
 \qquad |\cos(\pi z)|\le U(z)^3.
\]
The inequality follows from the tangent-line bound on
\((1-x)^{1/6}\). Thus \(U\) is the characteristic function of a
variable taking the values \(0,1,-1\) with probabilities
\(11/12,1/24,1/24\). For precision \(k\), start \(x\in p\mathbb Z_p\)
and character \(t\), write \(W_k(x,t)\) for the product of \(U\)
over all phases \(tP_i(x)/p^k\) (interpreted by residues). It is the
transform of the sum with these auxiliary coefficients independent.
Use all three transforms in the companion proof equal to \(W_k\):
thus the artificial collision sums are \(D_k=\sum_* W_k^2\),
\(T_k=1+\sum_{i\le k}D_i\), and \(d_k=\sum_* W_k^3\) bounds the
actual one-digit discrepancy by Fourier inversion. Stars denote unit
characters. The actual fair-bit law factors at every row cut. Neither
independence between three actual lanes nor a way to realize signed
coefficients by binary choices is required.

At the normalized row parameter \(-p\), up to a common unit, put
\(b_j=(-1)^j/j!\bmod p^2\) and
\[
 \eta=\sum_{0<t<p^2}\prod_{0\le j<p}U(tb_j/p^2)^2 .
\]
We use \(\eta\le p^{-6}\). For \(p=1009\) the exact check below computes
the minimum of the sum of squared least absolute residues. Symmetry
allows half the nonzero frequencies. The entries of the products and
the sums are bounded by \(p^4\) and \(p^5\), respectively, both inside
signed 64-bit range.

~~~python
import numpy as np
p=1009
Q=p*p
b=[1]
for i in range(1,p):
    b.append((-b[-1]*pow(i,-1,Q))%Q)
b=np.asarray(b,dtype=np.int64)
m=Q**3
for t in range(1,Q//2+1,512):
    T=np.arange(t,min(Q//2+1,t+512),dtype=np.int64)
    R=(T[:,None]*b[None,:])%Q
    m=min(m,(np.minimum(R,Q-R)**2).sum(axis=1).min())
assert m==76510422292745 and m>73*Q**2
~~~

Since \(U(z)^2\le \exp(-4\|z\|^2/3)\), the bound follows from
\(p^2e^{-4\cdot73/3}<p^{-6}\). For large \(p\), use the [Davis
collection's short-product estimate, Sections 1–2](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/hankel/)
with modulus \(p^2\): the weights in order of decreasing \(j\)
have successive ratios \(-j\), increasing by one. At each nonzero
frequency every run of \(p^{o(1)}\) terms of the stipulated length
contains a phase of distance at least \(p^{-o(1)}\) from an integer.
Consequently the sum of squared distances is at least \(p^{1-o(1)}\),
giving the stated estimate for all sufficiently large \(p\).

The sum of squared artificial row transforms at precision 2 is
\(1+\eta\). At precision 1 it is no larger, by projection.
The collision probability at any higher precision is at most the
one at precision 2. Accordingly the one-row reverse estimate of
Section 1 changes from \(p^{2s-2}\) to
\((1+\eta)p^{2s-2}\), and the terminal bound from \(p^{(j-2)_+}\)
to \((1+\eta)p^{(j-2)_+}\); when \(j\le2\) the primitive terminal
bound is at most \(\eta\). This follows by the identical orthogonality
calculation: the row weights depend linearly on the coefficients,
which can be signed. All prefix collision ratio bounds are unchanged.

For the positive-measure seed take \(W_L^{\rm seed}=2\sum_{k\le L}D_k\).
On the complement of the first-31-rows exception in Section 4, at
most one of these heights is two since \(p>31\). Thus the first 31
levels together contribute at most \(62 p^2(1+\eta)^{31}\eta<10^{-3}\),
using the reverse bound for a single sampled parameter. For \(k\ge32\)
the expectation bound there is multiplied by at most \((1+\eta)^k\);
the same geometric series bounds still hold. The seed is therefore
of positive Haar measure. Its tail covers all residues because
\(d_k\le D_k\), giving positive normalized mass by the telescoping
bound. In particular the earlier argument for \(b_p>0\) is unchanged.

## 2. Arbitrarily small ordinary reverse cost at high moment

Write \(q=\lfloor L^\lambda\rfloor\) and use
\(J=p\lfloor \xi H/(p\log_p L)\rfloor\), where \(0<\lambda<1/2\)
and \(0<\xi<1\). For the large jump use (3) with
\(\rho=\xi\lambda/2\). Indeed at every offset \(j>2q\) the sum of
\(q\) independent signed variables lies in \([-q,q]\) with maximum
atom \(O(q^{-1/2})\): use Fourier inversion on the integers and
integrate \(U(z)^q\le\exp(-2q\|z\|^2/3)\). Now any difference of these
sums has magnitude at most \(2q\); the first differing offset dominates
because \(2q/j<1\), and the total integer difference has magnitude
below \(6q(J-1)!<p^{H-2b}\). All \(J-2q-1\) such positions are
available. This proves the claimed rate, with the same lifts,
Taylor calculation and orthogonality as in Section 2.

For the ordinary completed rows in this high-moment computation fix
any integer \(K\ge2\). For the synthetic row sum of \(q\) copies at
\(-p\), its total squared transform modulo \(p^K\) tends to one as
\(q\to\infty\), since every nonzero frequency has a factor strictly
below one in modulus and there are only finitely many. Projection
and the one-row reverse calculation now cost at most
\[
 (1+o_{p,K}(1))p^{(2s-K)_+}
\]
per completed row. Excluding the designated jump, all heights are at
most \(1+\log_p(2L+1)\); counting multiples in \(2L+1\) consecutive
rows bounds the total exponent \(\sum(2s-K)_+\) by
\(O_p(Lp^{-\lfloor K/2\rfloor}+\log L)\). The terminal digit is
logarithmic. Since \(K\) is arbitrary and independent of \(L\), first
letting \(L\to\infty\) and then \(K\to\infty\) shows the full ordinary
cost is \(p^{o(L)}\). This assertion is used only with the high moment.

## 3. Exponents and the two transfers

Choose constants \(h,\tau,\nu,\lambda,\xi,c\) satisfying
\[
 \max(1-h,2h+2/(p-1)+\log_p(1+\eta))<\tau<\nu<1-\lambda,
 \qquad
 \beta<c<1/2,\qquad (2-\xi\lambda)c<1-\beta ,
\]
with \(0<\lambda<1/2,\ 0<\xi<1,\ 0<h<1/2\). At \(p=1009\) use
\[
 (h,\tau,\nu,\lambda,\xi,c)
 =(0.33267,0.66734,0.66735,0.33264,0.999999,0.374901).
\]
Here the maximum is at most \(0.667331\) and
\((2-\xi\lambda)c=0.625095056067\ldots<0.6251\).
For the large-prime claim one can approach \(h=1/3,\tau=\nu=2/3\),
\(\lambda=1/3,\xi=1\) with strict inequalities, taking \(p\)
sufficiently large, because \(\beta<1/(3-1/3)\). For smaller
\(\beta\) one may use any already obtained larger exponent below
\(3/8\) and squeeze by the fixed-level upper bound.

In Section 3 use cutoff \(B=cL\). With no large completed jump the
bound gains at most \((1+\eta)^{L+1}\); with a large jump the
exceptional count for controlling its own digits gains at most
\((1+\eta)^{2L+1}\). Both are still \(p^{(1-\beta)L-\Omega(L)}\)
since \(c+4/(p-1)+2\log_p(1+\eta)<1-\beta\) in these choices.
For the ordinary blocks use the local cutoff \(1+h l\) in place of
\(1+l/3\), where \(l=\lceil\log_p(2L+1)\rceil\). The ignored digits
cost \(L^{1-h+o(1)}\) and the remaining sum of local collisions costs
\(L^{2h+2/(p-1)+\log_p(1+\eta)+o(1)}\). Thus outside the same
exceptional sets \(T_k\le\exp(L^\tau)\). A failure of
\(d_k\le e^{-L^\nu}\) forces \(\max_* W_k\ge e^{-2L^\nu}\) since
\(d_k\le T_k\max_*W_k\). Its \(2q\)-th power is \(p^{-o(L)}\).
Section 2 above bounds the number of these failures by
\[
 p^{(2-\xi\lambda)cL+o(L)}.
\]
This gives (5) with the improved \(\beta\). In Section 4 the
early-digit exceptional count gains only a factor
\((1+\eta)^{2L+1}\). Use \(2D_k\) for the sum of the two artificial
squares there; their half again dominates \(d_k\). In (8) use the
actual fair law and the discrepancy majorant \(d_k\) as above.
The induction works with \(e^{-L^\nu}\) in place of \(e^{-L^{0.670}}\).
No other change is needed for the all-lifts or progression statement.

For the fixed-start addendum also replace its coarse cutoff by
\(1+h L\), its coarse exponent by \(\tau\), and its discrepancy
power by \(\nu\). Choose \(a_0>0\) small enough that
\[
 2h+2/(p-1)+\log_p(1+\eta)+2a_0/\log p<\tau ,
\]
which holds at the explicit prime with \(a_0=10^{-5}\). The
charge bound and the count of marks follow unchanged. All actual
binary positions are still used at most once in the binary theorem.

