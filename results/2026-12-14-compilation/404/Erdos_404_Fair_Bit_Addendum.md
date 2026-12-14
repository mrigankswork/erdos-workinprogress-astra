# Fair-bit refinement of the fixed-start dimension theorem

**Partial theorem.** In the companion fixed-start theorem, the
*unrestricted product law* with independent fair choices of the
factorials after \(a!\) also has correlation dimension one. If
\(\mu\) is this law after division by \(a!\), then
\[
 p^k\sum_{b\bmod p^k}\mu(b+p^k\mathbb Z_p)^2
 \le p^{\,k^{\theta_p+o(1)}},\qquad \theta_p<1
\]
for every fixed positive integer \(a\) and odd prime \(p\).
In particular \(\mu\)-almost every point has local dimension one.
This is a statement about a natural distribution of the **targets** at
each ordinary start. It is not a bound for the atom or the ball at zero
from below, or a proof of absolute continuity.

## Row collision test

Use independent fair bits within every row as well as across rows.
Write \(C=\Pr(R(-p)\equiv R'(-p)\bmod p^2)\), where \(R'\) is independent.
The companion proof only needs the upper bound \(p^{-\sigma}\) on this
collision probability, which also holds at every precision \(b\ge2\)
by projection. We may therefore put \(\sigma=-\log_p C\) there.
It suffices to show \(C<p^{-p/(p-1)}\), so that its \(\delta<1\).

Put \(r=(p-1)/2\), \(q=p^2\), \(b_j=(-1)^j/j!\bmod q\).
By Parseval, dropping the factor of offset zero, and applying the
arithmetic-geometric mean inequality to the \(r\) pairs \((2i-1,2i)\),
\[
 C=\frac1q\sum_{t\bmod q}\prod_{j=0}^{p-1}\cos^2(\pi t b_j/q)
 \le\frac1r\sum_{i=1}^r\frac1q\sum_{u\bmod q}
       \cos^{2r}(\pi u/q)\cos^{2r}(2i\pi u/q).
\]
Here \(u=tb_{2i}\) is a change of variables and \(b_{2i-1}=-2i b_{2i}\).
For independent \(U,V\) each distributed as
\(\operatorname{Binomial}(2r,1/2)-r\), the inner average is
\(\Pr(U+2iV=0)\): orthogonality gives the congruence, which is an
equality since \(r(2r+1)<q\).
With \(d_r=\binom{2r}{r}4^{-r}\), the contribution \(V=0\) is \(d_r^2\).
The rest is at most
\(d_r\sum_{v\ne0}\Pr(U=2iv)\le d_r/(2i)\):
on each side of zero the masses decrease, so each sampled mass can be
charged against the \(2i\) consecutive masses ending there and closer
to zero on that side. Consequently
\[
 C\le d_r^2+\frac{d_r(1+\log r)}{2r}.
\]
Induction using \(d_{r+1}/d_r=(2r+1)/(2r+2)\) gives
\(d_r\le1/\sqrt{3r+1}\). For \(r\ge128\), therefore,
\[
 pC\le \frac{2r+1}{3r+1}
 +\left(1+\frac1{2r}\right)\frac{1+\log r}{\sqrt{3r+1}}
 <0.969 <257^{-1/256}\le p^{-1/(p-1)}.
\]
Both summands decrease there; the numerical inequality follows already
from \(\log 128<4.853\), \(\sqrt{385}>19.62\).
For the 53 smaller odd primes, the following exact integer computation
verifies the same required strict test. It is included separately
as **verify_404_fair.py**.

~~~python
from math import isqrt
for p in range(3, 257, 2):
    if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        continue
    q = p*p
    hist = [1] + [0]*(q-1)
    x = 1
    for i in range(p):
        hist = [u+v for u,v in zip(hist, hist[-x:]+hist[:-x])]
        x = x*(1-p+i) % q
    assert sum(hist) == 2**p
    numerator = sum(u*u for u in hist)
    assert numerator**(p-1) * p**p < 4**(p*(p-1))
~~~

This proves the claim with the companion exponent
\(\theta_p=(2+2\delta)/(3+\delta)\). For the optional sharper large-prime
asymptotic, the [Davis short-product estimate, Section 2](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/hankel/)
bounds each nontrivial fair-bit Fourier magnitude of the \(p\) unit
row weights modulo \(p^2\) by \(\exp(-p^{1-o(1)})\). Indeed its block
length and reciprocal threshold are both \(p^{o(1)}\) at \(q=p^2\).
Parseval gives \(C=p^{-2}(1+O(p^2\exp(-p^{1-o(1)})))\), hence
\(\theta_p=2/3+O(1/p)\).

## Passing to the original law

Choose the first multiple \(z>a\) of \(p\). The law from \(z!\)
onward has the companion collision bound (3), and multiplying by
\(z!/a!\) shifts the precision by a fixed amount. Adding back the
independent finite fair prefix and the constant \(1\) cannot increase
the collision probability, by the triangle inequality for the
\(\ell^2\) norm of an average of translates. This proves the stated
bound. Markov and Borel-Cantelli, as in Section 5 of the companion
proof, give the almost sure lower local dimension at least one. The
upper local dimension is at most one almost surely: for each
\(\eta>0\) the total mass of depth-\(k\) balls with mass below
\(p^{-(1+\eta)k}\) is at most \(p^{-\eta k}\); use Borel-Cantelli and
then a countable sequence \(\eta\downarrow0\).

[Branch's almost-every-parameter result](https://github.com/oakplank/mathematics/blob/bfdb022fb08561b16a5567d5ee5c27f017890dfb/erdos/404/odd-prime-positive-measure.md)
gives stronger square-integrability for Haar-almost every parameter,
which by itself does not single out the ordinary integers.
