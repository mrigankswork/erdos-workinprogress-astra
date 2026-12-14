# Erdős #404: one-lane absolute Fourier transfer at seven

**Partial theorem.** At the single prime 7 the ordinary fair-bit factorial
law with any prescribed first term, normalized by that factorial, has
\[
 \sup_{b\bmod 7^k}\Pr(Z\equiv b\bmod 7^k)
 \le 7^{-k+O_a(k^{0.988})}.
\]
This needs no restriction of the probability space to a good subset. At
the same prime the relaxed zero with sparse repetitions from the companion
note *One fixed integer start with power-sparse repetitions* holds with
total extra copies through \(N\) bounded by \(O(N^{0.988})\), with
\(c_1=1\) and \(c_m\ll(\log(2m))^3\). This is not binary zero.

Use the fixed-start dimension proof with \(p=7\) and independent fair
bits. Replace every squared Fourier magnitude by its ordinary absolute
value, writing \(E_k=\sum_{p\nmid t}|\phi_k(t)|\) at a primitive level.
We need the following replacement of the one-step bound in Section 3
of that proof. With the same notation, for a completed jump \(s\) and
remaining precision \(m\ge1\), the sum of the absolute row factors over
all predecessors is at most
\[
 p^{2s}C,\quad C=\frac{1465489}{15925248}<7^{-7/6}.
\]

Indeed the change to \(\lambda\) in that proof shows that at reverse
offset \(j=0,\ldots,6\) the phase in turns is
\(\theta_j+w b_j/p^b\) for fixed \(\theta_j\), with \(b=\min(2s,m+s)\ge2\),
\(b_j=(-1)^j/j!\bmod p^b\). The row magnitude is the product of
\(|\cos(\pi(\theta_j+w b_j/p^b))|\). Extend to all \(w\bmod p^b\).
For the first two reverse offsets use \(|uv|\le(u^2+v^2)/2\).
For every other offset use
\[
 |\cos(\pi x)|\le \frac{(3/4)^2+\cos^2(\pi x)}{2(3/4)}
 =\frac{17+4e(x)+4e(-x)}{24},
 \qquad e(x)=\exp(2\pi i x).
\]
The right sides are nonnegative and have nonnegative Fourier
coefficients before the shifts by \(\theta_j\). After multiplying and
averaging over \(w\), drop the shifts by the triangle inequality, then
enlarge the set of surviving relations from modulus \(p^b\) to \(p^2\).
The two squared cosines from the first bound give identical averages
since \(b_0=-b_1=1\). Thus the remaining constant is the coefficient at
zero modulo \(49\) in the product with one factor
\((2+X+X^{-1})/4\) and five factors
\((17+4X^{b_j}+4X^{-b_j})/24\), \(2\le j\le6\).
Here is exact arithmetic for the value quoted above:

~~~python
from math import factorial
from fractions import Fraction
c = [1]+[0]*48
for j in range(2,7):
    t = (-1)**j * pow(factorial(j), -1, 49) % 49
    c = [17*x+4*c[(i-t)%49]+4*c[(i+t)%49] for i,x in enumerate(c)]
C = Fraction(2*c[0]+c[1]+c[-1],4*24**5)
assert C == Fraction(1465489,15925248)
assert C**6 * 7**7 < 1
~~~

Put \(\sigma=-\log_7 C\), \(\delta=2-6\sigma/7\) and
\(\theta=(2+2\delta)/(3+\delta)<0.9872\). Section 3 of the
fixed-start dimension proof now gives (2) there with \(E_\ell\) in
place of \(D_\ell\): the terminal bound \(p^g\) and the substochastic
tree argument are unchanged.

Take \(z\) a fixed positive multiple of 7. Let
\(M_k(z)=p^k\max_b\Pr(Z(z)\equiv b\bmod p^k)\), so
\(1\le M_k/M_{k-1}\le p\). For any prefix ending at depth \(V_j<k\),
the tail starting at \(x=z+jp\), after removing the factor of valuation
\(V_j\), has discrepancy at level \(\ell=k-V_j\) at most \(E_\ell(x)\)
by Fourier inversion. For a specified full residue, its prefix must
match modulo \(p^{V_j}\), an event of probability at most
\(p^{-V_j}M_{V_j}(z)\). Consequently
\[
 M_k(z)\le M_{k-1}(z)+M_{V_j}(z)E_\ell(x).
\]
This proves the analogue of (1) for the maximal mass. The sampling
argument in Section 4 thus bounds \(\log_p M_k(z)\) by
\(k^{\theta+o(1)}\), and adding the independent finite prefix and a
fixed rescaling gives the displayed fair-bit result.

For the relaxed zeros, use \(z=p\) and this fair law as the raw binary
law. Apply the Section 4 sampling argument on each dyadic range
\(X\le k<2X\) with its upper endpoint \(2X\). Mark the row of any
exceptional digit there, and any row where a nonexceptional digit has
\(E_\ell(x)>(1+\log_p X)^{-3}\). The exceptional count and total
nonexceptional \(E_\ell(x)\) are both \(O(X^{\theta+o(1)})\); hence
so is the number of marked rows, even after the extra logarithmic
factor. Mark all finitely many initial rows as needed.

Use the independent mixed-radix corrections from Section 4 of the
sparse-repetition proof on the marked rows only. Its Section 5 rolling
normalization then works with the present single fair-bit suffix in
place of the two separate laws. In detail, use the per-digit tolerance
\(a_k=(1+\log_p(2+k))^{-2}\). At an unmarked digit the chosen suffix
starts at \(w=V_j\), and its discrepancy at \(k-w\) is at most
\((1+\log_p X)^{-3}<a_k/2\) for large \(k\); adding independent
corrections cannot increase this. After normalization through \(w\)
the prefix is uniform at that precision and independent of the suffix,
so its matching probability exactly offsets the factor \(p^w\).
Subsequent normalizations before \(k\) cost at most
\(\prod_{i=w+1}^{k-1}(1-a_i)^{-1}<2\), since \(k-w=O(\log k)\).
Each marked digit is uniform conditionally by the independent
correction and remains so after lower-digit reweightings. Thus all
targets are attained as in the cited proof. The cost per marked row
is \(O((\log(2k))^3)\), absorbed in the claimed exponent, and the
single-index bound and Wilson start are unchanged.
