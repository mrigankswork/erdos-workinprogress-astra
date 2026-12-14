# The largest least common multiple of three entries in one Pascal row

**Unconditional, computer-assisted proof draft.** This determines an auxiliary extremal constant and gives a corollary for [Erdős #1093](https://www.erdosproblems.com/1093). It does not settle either original infinitude or finiteness question. The analytic argument is not formally verified. Two separate exact-arithmetic programs check the finite inequality.

## Statement

For $k\ge1$, take three indices $0\le i_1,i_2,i_3<k$. Write $M_k$ for the largest possible LCM of their three binomial coefficients $\binom{k-1}{i_j}$. Define a periodic sequence $W_m$ of period 30 by

| $m\bmod30$ | 1 | 7 | 11 | 13 | 17 | 19 | 23 | 29 | other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $6W_m$ | 6 | 2 | 3 | 3 | 2 | 4 | 3 | 3 | 0 |

Then
$$
\log M_k=(C_3+o(1))k,\qquad
C_3=1-\sum_{m=2}^{\infty}\left(\frac1{m-W_m}-\frac1m\right)
     =0.9756581855099334\ldots.
$$
A sequence of triples attains this logarithmic asymptotic **if and only if** the reflected ratios $\min(i_j,k-1-i_j)/k$, in increasing order, converge to
$$
z_*=(1/3,2/5,1/2).
$$
Requiring distinct entries gives the same asymptotic. The series is absolutely convergent; equivalently, for $\psi$ the digamma function,
$$
C_3=1-\frac1{30}\sum_{r=2}^{31}\left[\psi(r/30)-\psi((r-W_r)/30)\right],
$$
by the elementary partial fractions series for the difference of two digammas.

**Corollary.** Suppose $n\ge2k$, no prime at most $k$ divides $\binom nk$, and at least three among $n,n-1,\ldots,n-k+1$ have all prime factors at most $k$. Along any such sequence with $k\to\infty$,
$$
\log n\le(C_3/3+o(1))k,\qquad C_3/3=0.3252193951699778\ldots.
$$
This improves on the coefficient $1/3$ from the full-period LCM inequality for three smooth terms. Sharpness is proved for $M_k$, **not** for the corollary.

## 1. The variational reduction

Put $B_i=k\binom{k-1}i$. Legendre's formula yields
$$
v_p(B_i)=\sum_{a\ge1}{\bf1}_{i\bmod p^a\,\ge\,k\bmod p^a}.
$$
Indeed at $q=p^a$ we subtract $\lfloor i/q\rfloor+\lfloor(k-1-i)/q\rfloor$ from $\lfloor k/q\rfloor$. The result is one exactly under the displayed residue condition, even when $q\mid k$.

For $0\le z\le1/2$ and $m\ge2$, define
$$
d_m(z)=\min_{1\le a<m}\max\left(\frac z a,\frac{1-z}{m-a}\right)-\frac1m,\qquad
D(z_1,z_2,z_3)=\sum_{m\ge2}\min_{1\le i\le3}d_m(z_i).
$$
These widths lie in $[0,1/(m(m-1))]$: their defining maximum is at least $1/m$, and at $t=1/(m-1)$ the intervals $[1-(m-a)t,at]$ cover $[0,1]$. In particular $D$ is continuous by uniform convergence.

After reflection we may use $z=i/k$ with $0\le i\le(k-1)/2$. In the prime band $1/m<t=p/k<1/(m-1)$, the first-power indicator is one precisely when
$$
1-(m-a)t\le z<at\quad\text{for some integer }1\le a<m.
$$
In fact $a=1+\lfloor z/t\rfloor$; the lower endpoint exceeds $(a-1)t$, and $z/t<m/2$ ensures $a<m$. Thus, up to endpoints, the prime is missing for an initial interval of length $d_m(z)$. Absence for all three has length $\min_i d_m(z_i)$. For any fixed truncation at $m\le R$, these bands involve $p>\sqrt k$ eventually. By the prime number theorem $\vartheta(x)=x+o(k)$ uniformly for $0\le x\le k$; finitely many omitted endpoints cost $O_R(\log k)$. The smaller primes contribute at most $k/R+o(k)$ at exponent one, and all higher-power terms together cost $O(\sqrt k\log k)$. These bounds are uniform in the indices. Let $k\to\infty$ and then $R\to\infty$ to obtain
$$
\frac1k\log\operatorname{lcm}_{1\le j\le3}\binom{k-1}{i_j}
       =1-D(z_1,z_2,z_3)+o(1). \tag{1}
$$
The common scale $k$ in the $B_i$ costs only $\log k$. The possible reflected ratios are asymptotically dense in $[0,1/2]$. It remains to prove the unique minimum of $D$ on the sorted simplex $z_1\le z_2\le z_3$.

## 2. The exact finite certificate

Let $D_H$ denote truncation at $H=1999$, and $e=\|z-z_*\|_\infty$. The two included programs certify independently that
$$
D_H(z)-D_H(z_*)\ge e/40. \tag{2}
$$
Here is a complete description of the smaller, pure Python proof check, `verify3_independent.py`. It uses four initial boxes in $[0,1/2]^3$, cutting the first coordinate at $1/3$ and the second at $2/5$. For a box with endpoints $l_i,r_i$:

1. Discard it if some $l_i>r_j$ for $i<j$, so there is no sorted point. Otherwise certify the whole box or bisect a longest edge. Integer numerators over $L=30\cdot 2^{32}$ encode all endpoints; any unsuccessful attempt to split a unit-wide edge raises an error.
2. For each $m$ omit its summand throughout this box if any $(m l_i,m r_i)$ contains an integer. The remaining partial function is a lower bound because omitted terms are nonnegative. On this box each retained $d_m$ is concave: between successive multiples of $1/m$ it is the minimum of affine functions. A pointwise minimum of concave functions is concave. Thus the retained sum minus $e/40$ is concave, and it suffices to check its eight corners.
3. At a corner with coordinate $z=t/L$, write $mt=aL+r$ with $0\le r<L$. The coordinate cost is zero if $a>0,r=0$; otherwise it is the smaller of $r/(maL)$ (omitted for $a=0$) and $(L-r)/(m(m-a-1)L)$. These are the two bracketing integer choices in the definition of $d_m$; the zero case removes the only possible zero denominator on the right. Floor each scaled contribution at scale $10^{14}$ before summing. The target is the sum of the two upward-rounded scaled quantities $D_H(z_*)$ and $e/40$. Stops upon reaching the target are valid because all remaining summands are nonnegative.
4. A corner equal to $z_*$ needs special care: the full sum there is exactly the baseline, but the retained sum need not be. Certify that corner as equality **only** if every omitted summand vanishes there; otherwise subdivide the box. This rule also prevents rounding errors at equality.

The run visited 740 boxes: 25 were excluded by ordering, 347 were certified by concavity, and the rest split. The maximum depth was 35. The rounded-up baseline was $2426964778645$.

The second program, `grid3_exact.cpp` with `run3.py`, instead uses the Farey grid through denominator 1999. It checks boxes at scale $10^{12}$ and disallows early pruning for boxes having $z_*$ as a corner. At leaves, no summand is omitted; clipping a cell to the sorted simplex introduces only vertices that are already grid corners, since intervals are identical or have disjoint interiors in each pair of coordinates. The run visited 5,537 boxes on a grid of 607,895 points. It used rounded-up baseline $24269647787$ and passed with undefined-behavior checks enabled. Neither program relies on a floating-point pass/fail decision.

## 3. The infinite tail

For $0<r<1$ use the periodic tent $T_r(t)=\min(\{t\}/r,(1-\{t\})/(1-r))$, and set $T_0(t)=1-\{t\}$. Define
$$
F_m(v)=\frac{v}{m(m-v)},\qquad
\mu_m=\min_i T_{z_i}(m z_i).
$$
Then $d_m(z)=F_m(T_z(mz))$ by the same bracketing calculation as in §2, including $z=0$. Thus the actual summand is $F_m(\mu_m)$, and at $z_*$ we have $\mu_m=W_m$ as in the table. Since $F_m$ is increasing, this also verifies the exact series for the proposed constant.

For a reference peak $r\in\{1/3,2/5,1/2\}$,
$$
|T_s(u)-T_r(v)|\le 3(|s-r|+|u-v|),\qquad 0\le s\le1/2.
$$
At one phase the maximum error from moving the peak occurs at either peak or an endpoint of the two piecewise-linear graphs, giving $|s-r|/\min(r,1-r)$; $s=0$ follows directly. For phase variation use the slope bound on the reference tent. Consequently $|\mu_m-W_m|\le3(m+1)e$.

Group $m>H$ into blocks $m=h+j$, $h=H+1+30r$, $0\le j\le29$. Freeze each tent in a block at
$$
T_{z_{*,i}}\big((h+14.5)z_i+(j-14.5)z_{*,i}\big).
$$
The pointwise minimum changes by at most $3(1+|j-14.5|)e$. The sum of the 30 frozen minima is at least the sum of the 30 reference minima. To see this, denote the denominators of $z_{*,i}$ by $q_i=3,5,2$. As $j$ runs over a block, the phase vectors of the frozen tents run through the full Cartesian product of the three translated grids modulo 1, by coprimality and the Chinese remainder theorem. Reduce the translations to $[0,1/q_i]$. On this box each sampled reference tent is affine in its translation, as its breakpoints lie at multiples of $1/q_i$. Hence the sum of minima is concave. At every vertex it is the reference sum, since translations by full grid steps merely permute the samples. This proves
$$
\sum_{j=0}^{29}(\mu_{h+j}-W_{h+j})\ge-765e. \tag{3}
$$

Now $F'_m(v)=(m-v)^{-2}$ lies between $(h+29)^{-2}$ and $(m-1)^{-2}$ on the block. Using the common lower derivative in (3) costs extra only when $\mu_m<W_m$, which requires $W_m>0$. Because $h\equiv20\pmod{30}$, the only such $j$ are $3,9,11,17,21,23,27,29$, with $\sum(30-j)=100$. For each of these positions, the mean-value theorem bounds the additional loss by
$$
3(m+1)e\big((m-1)^{-2}-(h+29)^{-2}\big)
\le \frac{6(30-j)(1+2/H)}{(h-1)^2}e.
$$
Summing (3) with the derivative costs and using a decreasing integral comparison shows that the entire tail can lower the difference by at most
$$
(1365+1200/H)\left(H^{-2}+(30H)^{-1}\right)e
=\frac{369255681}{15976011998}e<\frac e{40}.
$$
Together with (2) this proves the explicit global estimate
$$
D(z)-D(z_*)\ge \frac{602892379}{319520239960}\,e .
$$
The unique minimum and the assertion about the maximizing sequences now follow from (1) and continuity. Choosing indices rounded near the reference ratios, and taking the last at $\lfloor(k-1)/2\rfloor$, gives three distinct entries for large $k$.

## 4. The corollary

By Legendre's formula, for any prime $p\le k$ the condition $p\nmid\binom nk$ implies $n\bmod p^a\ge k\bmod p^a$ for every $a\ge1$: each violation contributes one to the valuation. If $m_i=n-i$ is $k$-smooth, $p^a\mid m_i$ forces $i\bmod p^a=n\bmod p^a$. The formula for $v_p(B_i)$ gives $m_i\mid B_i$. For three such **distinct** indices, the product of the three terms divides their LCM times their three pairwise gcds (compare valuations prime by prime). Each gcd divides a nonzero index difference of magnitude less than $k$. Thus
$$
(n-k)^3<\prod_{j=1}^3 m_{i_j}\le k^3\operatorname{lcm}_{1\le j\le3} B_{i_j}\le k^4 M_k.
$$
Since $n\le2(n-k)$, the corollary follows.

## 5. Numeric interval and reproduction

`constant3.py` computes the series to $10^6$ by outward integer rounding and bounds each residue-class tail by monotone integrals. Independently, `constant3_midpoint.py` obtains
$$
0.97565818550993346513313096\le C_3\le0.97565818550993347597020355.
$$
For the latter check let $f(t)=1/(t-W)-1/t$ in a nonzero residue class and let $b$ be the first omitted index. The sum from $b$ in steps of 30 is at most $-\log(1-W/(b-15))/30$ by convexity, using intervals centered on the omitted indices. Its difference from this bound is at most
$$
225W\left((b-16)^{-4}+(b-16)^{-3}/90\right)
$$
by the midpoint rule, $0\le f''(t)\le 6W/(t-1)^4$, and decreasing integral comparison. The logarithm is bracketed by its first three positive terms and a geometric bound on the remainder.

Run in the directory containing the files:
```
python3 -B verify3_independent.py
python3 -B constant3_midpoint.py
g++ -std=c++17 -O2 -fsanitize=undefined -fno-sanitize-recover=all grid3_exact.cpp -o grid3_exact
python3 -B run3.py 1999
python3 -B constant3.py
```
The first two commands alone check the finite inequality, elementary tail arithmetic, and numeric interval. The last three are independent cross-checks.

## Related work and limits

[0kwas and Jan Jarosz, iis:2611.00189v4](https://isitsolved.com/journal/2611.00189/erdos-1093-nine-new-deficiency-1-pairs-for-126-k-200-two), dated 29 November 2026, concern smooth factors, the general LCM constraint, and enumeration. Their full-LCM estimate for three terms yields coefficient $1/3$. Nothing here claims a new general divisibility principle or enumeration. [Felix Huber, arXiv:2609.23024v2](https://arxiv.org/abs/2609.23024), revised 1 October 2026, optimizes the **minimum** LCM for a growing number of coefficients with the row also free. The target here is the **maximum** across three entries at a fixed row. A literature search did not locate the displayed three-entry maximum or its unique maximizer, but cannot establish priority or exclude unpublished work.
