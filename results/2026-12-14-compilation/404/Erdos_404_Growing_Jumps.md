# Growing valuation jumps for factorial subsums

**Research draft, 13 December 2026.** This is a partial result for [Erdős problem 404](https://www.erdosproblems.com/404). It does not assert survival at every precision for a single prime, nor priority over every possible prior result.

## Claim

For all sufficiently large primes $p$, let $g$ be an integer with
$$1\le g\le 10^{-3}(\log p)^{1/4}.$$
The subset sums of
$$b_j=(-1)^j(j!)^{-1}\pmod q,\qquad \lceil \sqrt p\rceil\le j\le p-1,\quad q=p^g,$$
cover $\mathbb Z/q\mathbb Z$. Here and below logarithms are natural unless marked otherwise.

As a consequence, for some absolute $c>0$,
$$ f(1,p)\ \ge\ \exp\!\big(c(\log p)^{5/4}\big) $$
for every sufficiently large prime $p$. The convention is that $f(1,p)=\infty$ if the attainable valuations have no finite ceiling. In particular this gives a lower bound exceeding every fixed power of $p$ as $p\to\infty$.

## 1. A robust supply of phase on each scale

Write $z_j(t)$ for the centered real representative of $t b_j/q$ modulo one. For $0\ne t\bmod q$, all $|z_j(t)|\ge 1/q$. Take the disjoint bands $[N,2N)$ for powers of two $N\ge\sqrt p$ with $2N\le p$. Each consecutive group of $3g+1$ indices in a band contains a consecutive pair $j-1,j$ for which
$$ jz_j(t)+z_{j-1}(t) $$
is a nonzero integer. Indeed, integrality follows from the reciprocal factorial identity, and if all these integers vanished the last absolute value would be at most $(1/2)N^{-3g}<1/q$. Thus at least one of the two absolute values is $\ge 1/(2N+1)$. Partitioning into disjoint such groups gives
$$\sum_{j=N}^{2N-1}\min(|z_j(t)|,1/N)\ \ge\ 1/(24g). \tag{1}$$

Use a random independent fair partition of all these indices into $A$ and $B$. Simultaneously for all bands and all nonzero $t$, one can ensure the following:

* the sum in (1) on $A$ alone is at least $1/(100g)$;
* if $E(t)=\sum_j |z_j(t)|^2\ge 100\log q$ over all the bands together, then the energy on $B$ is at least $E(t)/4$.

Indeed, for independent Bernoulli retention of fixed weights in $[0,1]$ of total $W$, the probability of retaining less than $W/4$ is at most $\exp(-W/16)$ by the multiplicative Chernoff bound. Use weights multiplied by $N$ in the first application and $4$ in the second. The sum of the failure probabilities is at most
$$q(\log_2 p)\exp(-\sqrt p/(384g))+q\,\exp(-25\log q)=o(1).$$
Fix such a partition. The distribution of a fair random subset sum on $B$ has Fourier magnitude
$$\prod_{j\in B}|\cos(\pi z_j(t))|\le \exp\!\left(-2\sum_{j\in B} |z_j(t)|^2\right)\le q^{-50}$$
for every character in the second bullet. Let $T$ consist of the remaining nonzero characters, those with $E(t)<100\log q$.

Split the bands evenly among $L=100g$ disjoint collections. For each collection take only indices in $A$ and call this a lane. Each lane gets at least $(\log p)/(400g)$ bands for large $p$. Removing as many as $p^{2/5}$ indices from any lane loses at most $p^{-1/10}$ from the clipped sum on that lane. Thus on whatever remains of each lane $I$,
$$\sum_{j\in I}|z_j(t)|\ \ge\ M:=\frac{\log p}{80000g^2}\qquad(0\ne t\bmod q). \tag{2}$$

## 2. Low-dimensional large spectrum

Work in one lane; we can assume $T\ne\varnothing$. Put $\eta=p^{-1/20}$. While there is a $t\in T$ with some surviving $|z_j(t)|>\eta$, record this $t$ and index $j$, then delete all coordinates in the lane where $|z_i(t)|>\eta^2$. Each step discards at most $100(\log q)\eta^{-4}$ coordinates.

There are at most $\lfloor\log_2 q\rfloor$ steps. If there were $\lfloor\log_2 q\rfloor+1$ steps, the recorded characters would have two distinct subsets with the same sum modulo $q$. Subtract and look at the last nonzero coefficient in this signed relation. At its recorded index the last term has magnitude $>\eta$ but $\le1/2$; all preceding terms together have magnitude $\le(\log_2 q)\eta^2<\eta/2$. The resulting sum is nonzero and strictly smaller than one in absolute value, impossible for an integer. Hence the deletion count is $O(p^{1/5}\log^2 q)=o(p^{2/5})$.

On the surviving indices let $x_t=(z_j(t))_j$ for $t\in T$. Their real span $V$ has dimension $r\le 50g$. Otherwise choose $50g$ independent vectors. All linear combinations with integer coefficients from $0$ to $\lfloor p^{1/40}\rfloor$ are distinct, more than $q$ in number, and the difference of any two has sup norm at most $50g p^{1/40}\eta<1$. Two combinations represent the same character modulo $q$, so their difference is integral in every coordinate, a contradiction.

The integer span $\Lambda$ of the $x_t$ is a lattice in $V$ as its coordinates belong to $q^{-1}\mathbb Z$. Any nonintegral vector of $\Lambda$ is coordinatewise congruent modulo one to $(t b_j/q)_j$ for a nonzero $t$, and hence has $\ell^1$ norm at least $M$ by (2). Whenever a nonzero integral vector of $\Lambda$ has $\ell^1$ norm $<M$, discard its support and project all the vectors to the remaining coordinates. This lowers dimension strictly and costs fewer than $M$ coordinates per step. The total deletion count is still $<p^{2/5}$, so (2) continues to hold. In the final space, still denoted $V$ of dimension $r\le50g$, every nonzero lattice vector has $\ell^1$ norm at least $M$. Every $x_t$ is still nonzero because the remaining coordinates are units modulo $q$ and (2) holds.

## 3. Covering a torus and rounding

We give the needed elementary transference estimate. In an $r$-dimensional subspace $V$ with the inherited $\ell^1$ norm, suppose a full lattice $\Lambda$ has minimum nonzero norm at least $M\ge 8r^2$. Then the functionals
$$y\mapsto \sum_j u_j y_j,\qquad 0\le u_j\le1,$$
map onto the whole dual torus $V^*/\Lambda^*$, where $\Lambda^*$ consists of the linear forms integer-valued on $\Lambda$.

To see this, choose a basis of maximal determinant in the $\ell^1$ unit ball. For coefficient vector $a$ in this basis, replacing a basis vector and comparing determinants shows
$$|a|_2/\sqrt r\le\|y\|_1\le\sqrt r |a|_2.$$
The Euclidean minimum of the coordinate lattice is therefore $\lambda\ge M/\sqrt r$. Its dual has Euclidean covering radius $\le4r/\lambda$. For completeness, put $s=2\sqrt r/\lambda$. Packing disjoint balls of radius $\lambda/2$ bounds the number of lattice points of length $<(m+1)\lambda$ by $(2m+3)^r$. Consequently the Gaussian sum over nonzero lattice points with weights $\exp(-\pi s^2 |y|_2^2)$ is at most $\sum_{m\ge1}(2m+3)^r e^{-4\pi r m^2}<1/4$, and the same holds for $\sqrt2 s$. By Poisson summation the periodized Gaussian $\sum_{v\in\Lambda^*}\exp(-\pi|x-v|_2^2/s^2)$ lies between $3s^r/(4\det\Lambda^*)$ and $5s^r/(4\det\Lambda^*)$, also at the enlarged scale. If the distance to the dual exceeded $2s\sqrt r$, the first sum would be at most $e^{-2\pi r}$ times the enlarged sum, a contradiction.

Thus each torus point admits a representative of Euclidean norm at most $4r^{3/2}/M\le1/(2\sqrt r)$. The norm inequalities make this a functional bounded in absolute value by $\|y\|_1/2$. By Hahn–Banach it extends to the ambient space with coefficients in $[-1/2,1/2]$. Translating the entire cube by the all-halves vector preserves surjectivity. This proves the estimate.

Here $M\ge8(50g)^2$ by the assumed range of $g$. For a uniform point of the torus choose $u$ in the unit cube representing it. At most $r$ coordinates need be fractional: in the fiber of the linear equations fixing the actual representative in $V^*$ take a vertex, or perturb on the fractional coordinates along a kernel vector until another coordinate hits a boundary. Selections can be made measurably by enumerating the finitely many lattice translates meeting a bounded fundamental domain and the finitely many vertex bases, taking the first feasible choice. Round the fractional entries to zero or one. For each $t\in T$ this changes the phase pairing with $x_t$ by at most $r\eta$. Before rounding the exponential of $2\pi i$ times that pairing averages to zero, because $x_t\in\Lambda\setminus\{0\}$ defines a nontrivial character of the torus. After rounding we therefore have a distribution on genuine subset sums in this lane with Fourier magnitude at most $2\pi r\eta\le p^{-1/40}$ for all $t\in T$.

Choose these distributions independently for all lanes and convolve with the fair random sum on $B$. For $t\in T$ the Fourier magnitude is at most $p^{-100g/40}=q^{-5/2}$. For every other nonzero $t$ it is at most $q^{-50}$. The sum of the nontrivial Fourier magnitudes is less than one, so Fourier inversion gives positive mass at every residue. This proves the coverage claim.

## 4. Return to factorials and the limitation

For $p^h\mid n$ with $1\le h\le g$, the block $n-p,\ldots,n-1$ has constant factorial valuation $v_p((n-1)!)$. After dividing throughout by its common power of $p$, the term at $n-1-j$ is the normalized last term times
$$\prod_{i=1}^j(n-i)^{-1}\equiv(-1)^j/j!\pmod{p^h}.$$
Coverage modulo $p^g$ projects onto coverage modulo $p^h$. When $h=v_p(n)$ this lets us extend **any** incoming sum divisible by $p^{v_p((n-p)!)}$ to one divisible by $p^{v_p(n!)}$.

Start with $1!+(p-1)!$, divisible by $p$ by Wilson's theorem. Apply the block extension for $n=2p,3p,\ldots,p^{g+1}-p$. Every encountered jump has height at most $g$. The last valuation is at least
$$v_p((p^{g+1}-p)!)\ge p^g-1.$$
Taking $g=\lfloor 10^{-3}(\log p)^{1/4}\rfloor$ gives the stated growth. The next jump has height $g+1$; the theorem gives no uniform control of all jumps for any **fixed** prime. It does not settle the infinite-sequence question.

### Context

* [Problem statement and recorded prior results](https://erdosproblems.ai/wiki/problems/factorials_binomials/E0404)
* [Bado, automatic lifting and exact values](https://doi.org/10.14419/n7vecj22)
* [Earlier block-coverage formulation and finite small-prime checks](https://thsis.org/board/2786)
