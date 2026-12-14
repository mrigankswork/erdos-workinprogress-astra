# Erdős #404: faster fixed-prime depth for varying starts

**Partial result.** This improves the depth and failure-proportion estimates in the
[Davis collection’s varying-start theorem](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/integer-levels/).
It uses that work's conditional Fourier-tail estimate, not a new proof of its recursion.
It does not show that a single positive integer start has infinite excess.

Write g_p(a)=f(a,p)−v_p(a!), and let b_p be the Haar probability of the closed set
of p-adic parameters x for which 1+Σ_{i≥1} ε_i∏_{j=1}^i(x+j)=0 with binary ε_i.
There is an absolute c>0 such that, for all sufficiently large primes p, with
H=⌊c log p⌋ and A_p=p^H/20,
the two limits
\[
 \lim_{Y\to\infty}\frac{1}{Y}\#\{1\le a\le Y:g_p(a)\ge \lfloor A_p\log_p Y\rfloor\},
 \qquad
 \lim_{Y\to\infty}\frac{1}{Y}\#\{1\le a\le Y:g_p(a)\ge \lfloor A_p\log_p a\rfloor\}
\]
are both b_p. Thus A_p≥exp(c' (log p)^2) for some absolute c'>0.
Moreover, with absolute positive constants,
\[
 \frac{\log p}{p\log\log p}\ll 1-b_p\ll \frac{\exp(C\sqrt{\log p})}{p},
 \qquad
 1-b_p\asymp \frac{\log p}{p}
 \quad\text{on a relative-density-one set of primes}.
\]
Here and below p is fixed in each limit in Y.

## 1. Four-way split supplies two complete disjoint row alphabets

Use *Erdős #404: a carry-entropy proof of the linear-log jump range* with Y=p.
Its proof bounds the number of complete dyadic bands that can be added while
the running support remains at most q/2 by C_1 g+O(log log p), with
g=⌈log q/log p⌉. Split the complete bands inside [√p,p) into four groups
instead of two. Each has at least (log p)/8 bands for large p, and each
still yields a support larger than q/2 if 2H≤c_2 log p by choosing c small.
Pair the four groups into two pairs; each pair fills Z/q by pigeonhole, and
the two pairs have disjoint positions.

Take q=p^{2H}. In the row weights P_i(−p)=∏_{j=1}^i(j−p), 0≤i<p,
reverse i=p−1−j and divide by the row's last term P_{p−1}(−p), a unit.
The resulting weights are exactly (−1)^j/j! in Z/q. Consequently there are
two disjoint sets of row positions, each supporting one binary word per
residue modulo p^{2H}. This is the only place the
[tail recursion](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/tail-estimate/)
uses its explicit consecutive segments; its derivative, conditional word,
and translation arguments need only that the selected word law is uniform
modulo p^{2H}, independent of the row and parameter, and supported on
disjoint positions for the two laws.

## 2. Sampling at depth (p^H/20) log_p Y

Use the notation D_k, G(k,B), I(k,B), W_k in the cited tail estimate.
Its recursive bound is unchanged:
\[
 I(k,B)\le p^{-k+8kp^{-H}+O((B+\log(2k))\log(2k))}.
\]
For each fixed p choose B_k=⌈6 log_p k⌉. For k sufficiently large depending
on p, the error divided by k tends to zero, giving I(k,B_k)≤p^{-(1−9p^{-H})k}.
Only such large k are needed in the tail sampling limit D→∞, not in
the initial bound for W_∞ below. With h(Y)=⌊A_p log_p Y⌋, the contribution
of these levels after sampling z=a+j in 1≤a≤Y is, up to harmless fixed
constants, at most
\[
 \sum_{k>D}p^{-(1-9p^{-H})k}
  +\frac{h(Y)}{Y}p^{9p^{-H}h(Y)}
 \le \sum_{k>D}p^{-(1-9p^{-H})k}+h(Y)Y^{-11/20}.
\]
Indeed the cutoff-weighted test is periodic modulo p^k and each class
occurs at most Y/p^k+1 times. The valuation cutoff exceptions, by counting
progressions, contribute O(D^{-4}+h(Y)^2/Y), just as in the original
sampling argument. These bounds prove the needed analogue of its (5).

For the initial tail probability, put K=p^H. The same recursion gives
I(k,B_k)≤p^{-(1−p^{-H/2})k} uniformly for k>K and p sufficiently large:
(log(2k))²/k decreases in this range and is o(p^{-H/2}) already at K.
The first K levels vanish outside an event of Haar probability at most
K p^{-2H}, since all of their row gaps are then within 2H digits.
The later valuation exceptions sum to O(K^{-4}) and the integrated
Fourier terms sum to much less. Thus Haar probability that W_∞≥1/2 is
O(p^{-H}). The original argument passing to integers now applies:
almost every x in the root set translates by some fixed positive j
into the good tail event; a fixed finite list of translations and prefix
conditions captures all but an arbitrarily small Haar mass. The new
sampling bound transfers these prefix and tail tests to the positive
integers. The upper limits are still bounded by the Haar measure of each
fixed precision solution set, and then by b_p. This proves both limits.

## 3. Failure mass: improve the first-gate input

Use the first-gate calculation of the cited integer-level proof:
with r=b−1 for the distance b to the first multiple of p,
\[
 0\le 1-b_p-\frac1p\sum_{b=1}^p p^{-\gamma_b}\ll p^{-H},
 \quad
 \gamma_b=\max_{S\subseteq\{1,\ldots,r\}}v_p\left(1+\sum_{i\in S}(-1)^i r!/(r-i)!\right).
\]
The formula is unchanged because the tail failure term O(p^{-H}) is
available above. For a uniform upper bound put Y=exp(C√log p), C large.
The scaled carry-entropy theorem is applicable modulo p because
p≤Y^{⌊c log Y⌋} and Y≤p. If r≥Y, the available weights include the
block of reversed signed reciprocals for √Y≤j<Y, times the common unit
P_r(−b), and hence can cancel 1 modulo p. Thus γ_b≥1 except for
O(Y) values of b. The normalized sum above is O(Y/p); the tail error is
negligible. For all r≥2 with e r!<p the integer in the valuation is
nonzero (it is 1 modulo r) and has absolute value <p, giving γ_b=0;
there are ≫ log p/log log p such residues.

Finally the short-coverage result in *Erdős #404: initial gates and
almost-all-prime coverage* supplies γ_b≥1 for r≥(2+ε) log₂ p+O(1)
outside a relative-density-zero set of primes. Its companion lower-bound
count excludes any ignition for 2≤r≤c_3 log p on a relative-density-one
set of primes: the relevant nonzero integer representatives each have
O(log log p) prime factors in a dyadic interval for p, and taking
r≤(log₂ p)/2+O(1) leaves only O(√p log log p) exceptional primes per
interval. Consequently the normalized sum is both ≫ log p/p and
≪ log p/p on a relative-density-one set. This finishes the corollary.

The fixed-prime and fixed-positive-start conjecture still asks for
membership of one specified ordinary integer in the limiting closed set,
rather than density of successful increasingly large starts.

