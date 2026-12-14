# Erdős #677: high-moment addendum to the determinant method

**Private proof draft.** This strengthens the earlier written exceptional-set estimate, still not a solution. The number of starts up to \(X\) participating on either side of a disjoint equal-length equal-LCM collision is
\[
O\bigl(X\exp(-c\sqrt{\log X\log\log X})\bigr)
\]
for an absolute \(c>0\). The same rate holds for later starts when equality of LCMs is weakened to equality of prime supports and \(k\ge2\). Previous low-length arguments, high-length arguments, matched-prime and slope facts are in the companion determinant-method note.

## 1. A bounded family of possible curves

Count one endpoint \(s\) in \([Y,2Y)\), let \(L=\log Y\), and treat a dyadic block of lengths \(K\le k\le 2K\). Use \(.005L\le K\le \exp(\sqrt{L\log L})\) in the LCM problem; the proof also permits \(K\ge .0004L/\log L\) for the prime-support variant. Only lengths \(k\ge .01 L\) or \(k\ge .001 L/\log L\), respectively, are needed, so the dyadic bins may be chosen to cover these ranges. Put
\[
D=\left\lfloor 10^{-3}\sqrt{L/\log(2K)}\right\rfloor,\qquad z=Y^{7/D}.
\]
We have \(D\to\infty\) uniformly, \(D^2<.9k\), \(z>2K\), and \(D^2\log(2K)\le10^{-6}L\). Both starts are at most \(13Y\) whenever a collision in this range involves \(s\); for earlier \(s\) in the LCM setting this follows from the product-ratio argument, and for later \(s\) in either setting it is immediate.

For any such \(n,m\) there is a nonzero integer polynomial of degree at most \(D\), vanishing at \((n,m)\), with coefficient height at most \(\lceil Y^{4/D}\rceil\). Indeed, choose coefficient lists from \([0,\lceil Y^{4/D}\rceil]\) on the \((D+1)(D+2)/2\) monomials of degree at most \(D\). There are more than \(Y^{2D}\) lists and fewer than \(Y^{1.5D}\) values of the polynomial at \((n,m)\) for large \(Y\), by the bound \(13Y\) on both coordinates and \(D\to\infty\). Subtract two distinct lists giving the same value. The Mahler-measure factor bound as in the companion note gives a primitive irreducible integer factor \(C\) through \((n,m)\) with height at most \(Y^{5/D}\). At a grid point \((-i,-j)\) with \(1\le i,j\le 2K\), its absolute value is \(<Y^{6/D}\), by the bound on \(D^2\log(2K)\).

Suppose that \(>.9k\) terms of the interval at \(s\) have a prime factor above \(z\). For a collision they match to distinct cells by choosing such a prime for each term; the primes are distinct since \(z>k\). Each of these primes divides \(C(-i,-j)\), which is smaller in absolute value than \(z\), hence all these cells lie on \(C=0\). Degree one is impossible by the grid-line argument in the companion note. But in degree \(d\ge2\) the cell set determines \(C\) uniquely up to scaling as a polynomial of degree at most \(d\). Indeed it has more than \(d^2\) points; by Bézout no other such polynomial vanishes on all of them unless it shares a component with \(C\), which by rational irreducibility forces divisibility by \(C\). Equivalently, the evaluation equations have one-dimensional kernel; at most \((d+1)(d+2)/2-1\) selected cells already give that kernel. Thus the number of possible curves over all starts and all \(k\in[K,2K]\) is at most
\[
\sum_{2\le d\le D}(2K)^{(d+1)(d+2)-2}\le Y^{.001}.
\]
Each individual curve admits \(O(D^2Y^{1/2}(\log Y)^\kappa)\) integer pairs \((n,m)\) in the big box, by [Binyamini–Cluckers–Novikov](https://arxiv.org/abs/2302.04209), Theorem 2(27); if \(C\) splits over the algebraic closure the crude \(d^2\) rational-point bound by conjugate components and Bézout also suffices. There are therefore \(O(Y^{.6})\) counted starts in this rich-prime case.

## 2. High moments for the smooth-term alternative

It remains to count starts with \(\ge .1k\) \(z\)-smooth terms for some \(k\in[K,2K]\). Here a positive integer is \(z\)-smooth if every prime factor is at most \(z\). Let \(H=\lceil 2K\rceil\); those smooth terms lie in the first \(H\) positions. Exclude starts at which any of those \(H\) terms is divisible by a prime power \(p^a>z\) with \(a\ge2\). Their number is
\[
O\!\left(YH\sum_{p^a>z,\ a\ge2}p^{-a}\right)=O(YH z^{-1/2}).
\]
For the sum, use a geometric tail starting below \(1/z\) for each \(p\le\sqrt z\), and sum \(O(p^{-2})\) for \(p>\sqrt z\). The multiples count needs no added unit error when bounding from above by all positive multiples up to \(3Y\). Since \(\log z=7L/D\gg\sqrt{L\log(2K)}\gg \log H\) throughout this range, the excluded count has the asserted saving.

Define \(\mu_p=H\sum_{p^a\le z}(\log p)/p^a\), and
\[
X_p(s)=\sum_{i=1}^{H}\sum_{p^a\le z}
(\log p)\mathbf1_{p^a\mid s+i}\;-\mu_p.
\]
The period of \(X_p\) is at most \(z\), its uniform mean over one period is zero, and \(|X_p|\le\log z\): each multiple count differs from its expected value by at most one. The total \(\sum_p\mu_p=O(H\log z)=o(HL)\) by Mertens' estimate for \(\sum(\log p)/p\) and absolute summability of the higher-power mean. An unexcluded smooth term contributes its entire logarithm, at least \(L\), to the uncentered sum. Thus the smooth-term event implies \(\sum_{p\le z}X_p(s)>c_0 HL\) for an absolute \(c_0>0\) (as \(k\ge K\)).

Use an independent model with a uniform start modulo each separate prime-power period. For \(p\le H\), bound the variance by \((\log z)^2\). For \(p>H\), at most one of the \(H\) positions can be a multiple of \(p\), and the nonnegative uncentered weight is \(\le\log z\), with probability \(H/p\) of being nonzero. Summing gives variance \(O(H(\log z)^2\log\log z)\). The standard independent Bernstein moment bound, by integrating the two-regime Bernstein tail, is
\[
\mathbb E\left|\sum X_p\right|^r
\le \bigl(C\log z\,(\sqrt{rH\log\log z}+r)\bigr)^r.
\]
Take the even integer \(r=2\lfloor L/(16\log z)\rfloor\asymp D\). Expanding this even moment over actual starts \(s\in[Y,2Y)\), each product of \(r\) factors has period at most \(z^r\) and sup norm at most \((\log z)^r\). The Chinese remainder theorem gives the independent-model expectation over a full period. There are at most \(z^r\) terms in the expansion, so the difference of the actual normalized and model moments is \(O(z^{2r}(\log z)^r/Y)\). Here \(z^{2r}\le Y^{1/4}\). On division by \((c_0 HL)^r\) this contributes \(O(Y^{-3/4})\). The same division makes the Bernstein bound at most \(H^{-r/4}\) for large \(Y\), since \(r\asymp D,\ \log z=7L/D,\ H\gg L/\log L\) and \(D\) grows faster than any fixed power of \(\log L\). This proves a saving \(\exp(-c_1r\log H)\), with \(r\log H\gg\sqrt{L\log L}\). Summing the dyadic bins, along with the exceptional high powers and rich-prime starts, preserves the form of the bound.

## 3. The other lengths

For shorter lengths use the companion proof's ratio counts (and its short-length separate rad/CRT argument for the later-start prime-support version). For \(\exp(\sqrt{L\log L})< k<Y^{1/20}\), take the geometric prefix grid starting at \(\lfloor\exp(\sqrt{L\log L})\rfloor\) and apply the same Matomäki–Radziwiłł estimate and large-prime determinant argument as before. The error is \(O(Y e^{-c_2\sqrt{L\log L}})\). For \(k\ge Y^{1/20}\), the previous superpolynomial-range theorem on prime supports applies. Summing over dyadic intervals of starts proves the result.

The exceptional-set bound is still compatible with infinitely many examples. No exact earlier match was found in the sources screened for the companion note, but no absolute priority is claimed.

