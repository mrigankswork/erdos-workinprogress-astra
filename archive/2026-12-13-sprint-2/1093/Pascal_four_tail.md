# Four entries in one Pascal row: the exact constant

**Unconditional, computer-assisted proof draft.** Read with `Pascal_three.md`, which supplies the reduction to a missing-length sum and explains the two finite-certificate algorithms. This note proves the four-dimensional tail estimate by a different method. Neither note settles [Erdős #1093](https://www.erdosproblems.com/1093).

Let $M_{4,k}$ be the largest LCM of four entries in row $k-1$, and put
$$
r=(1/7,1/3,2/5,1/2),\quad q=(7,3,5,2),\quad P=210,\quad
W_m=\min_i T_{r_i}(mr_i).
$$
As before, $T_z(u)=\min(\{u\}/z,(1-\{u\})/(1-z))$ with $T_0(u)=1-\{u\}$, and $F_m(t)=t/[m(m-t)]$. Then
$$
\log M_{4,k}=(C_4+o(1))k,\qquad C_4=1-\sum_{m=2}^\infty F_m(W_m).
$$
An asymptotically maximizing sequence is characterized exactly by convergence of the sorted reflected ratios $\min(i,k-1-i)/k$ to $r$. This is unchanged on requiring four distinct entries. The numeric enclosure is
$$
0.98761855435134357926739694\le C_4\le0.98761855435134393241578018.
$$
In particular, when $n\ge2k$, $\binom nk$ has no prime divisor $\le k$, and at least four distinct factors among $n,n-1,\ldots,n-k+1$ are $k$-smooth,
$$
\log n\le (C_4/4+o(1))k=(0.246904638587835\ldots+o(1))k.
$$
Only the auxiliary row maximum is proved sharp. For this last implication, apply §4 of `Pascal_three.md` to four terms: their product divides their LCM times the six pairwise gcds, by comparing valuations. Consequently $(n-k)^4<k^7 M_{4,k}$.

## Finite part

For a sorted $z\in[0,1/2]^4$ put $e=\|z-r\|_\infty$, $\mu_m=\min_i T_{z_i}(mz_i)$, and $D(z)=\sum_{m\ge2}F_m(\mu_m)$. The proof of (1) in `Pascal_three.md` applies without change to four coordinates. We must locate the unique minimum of $D$.

Take $H=6379$, and write $D_H$ for truncation through $m=H$. The independent Python certificate proves, on each final sorted box, one of the following two alternatives **uniformly over that box**:
$$
D_H(z)\ge D_H(r)+e/100\qquad\text{or}\qquad D_H(z)\ge 0.012382+e/1000. \tag{1}
$$
It uses the second test when the minimum sup-norm distance of the whole box from $r$ is at least $1/50$, and the first otherwise. A single test must govern every vertex of any certified box, since interpolation after mixing the tests at different corners would not be valid. The second alternative already gives $D(z)>D(r)+e/1000$, because
$$
D(r)\le D_H(r)+\frac{121}{6}\left(H^{-2}+(210H)^{-1}\right)<0.012382.
$$
Here the total of the 210 reference heights is $121/6$, and $F_m(W_m)\le W_m/(m-1)^2$; grouping in blocks and bounding the decreasing tail by an integral proves the estimate. The first alternative needs the relative tail estimate below.
For the full two-test certificate, run `python3 -B verify4_independent.py`; the code follows §2 of `Pascal_three.md` with four coordinates, 16 corners, eight initial boxes cut at the first three reference coordinates, denominator $210\cdot 2^{32}$, and outward scale $10^{15}$. The upward-rounded baseline is $12366409928057$. Every branch either excludes all sorted points or checks a concave lower bound on the entire box, skipping no term nonzero at a reference corner. It visits 6,348 boxes, of which 185 are excluded by ordering and 2,993 certified by concavity; its maximum splitting depth is 55. The optional second check is `g++ -std=c++17 -O3 grid4_exact.cpp -o grid4_exact` followed by `python3 -B run4.py 6379`. It independently checks uniqueness with the weaker absolute test $D_H(z)\ge0.012382$, using Farey-grid boxes, upward-rounded baseline $12366409929$ at scale $10^{12}$, and forces boxes having a reference corner to leaf level. Sorting at the leaves is valid for the same reason as in three dimensions: clipping adjacent intervals in a shared grid by coordinate inequalities does not create nongrid vertices. Inspect the logs for both terminal PASS lines.

## A periodic primitive controls the infinite tail

The following arithmetic is reproduced exactly in `verify4_independent.py`. The sequence $W_m$ has period $P=210$, 48 nonzero residues and mean $\nu=121/1260$. Define the periodic primitive $A_0=0$, $A_{m+1}-A_m=W_m-\nu$. Its maximum occurs at residue 80. The shifts
$$
c=(120,70,168,105)
$$
satisfy $c_i r_j\equiv {\bf1}_{i=j}/q_j\pmod1$. With $L_i=\max_m|A_{m+c_i}-A_m|$, one period gives
$$
L=(6/7,17/18,7/10,13/12),\quad
C=\sum q_i L_i=29/2.
$$
These are all finite rational comparisons, with no nontrivial search.

Define $I_m(v)=A_{m+c\cdot v}$ on $v\in\mathbb Z^4$ and extend it by multilinear interpolation on the unit cubes. Put $B_m(v)=I_m(v)-A_m$. Each coordinate Lipschitz constant is at most $L_i$, since the slope is a convex combination of parallel-edge slopes. Set $u_{m,i}=m q_i(z_i-r_i)$. It follows that
$$
|B_m(u_n)|\le Cne,\qquad
|B_m(u_n)-B_m(u_{n-1})|\le Ce.
$$
We have the comparison
$$
\mu_m-W_m\ge B_{m+1}(u_m)-B_m(u_m)-7e. \tag{2}
$$
Indeed, at any integer vertex $v$ of a unit cube containing $u_m$, the phase vector $mr_i+v_i/q_i$ is congruent modulo one to $(m+c\cdot v)r_i$ in each coordinate. Its minimum of reference tents is $W_{m+c\cdot v}$. As functions of $v_i$ the sampled tents are affine on a unit cube: their breakpoints are at integers. Their minimum is concave, so at $u_m$ it is bounded below by the weighted average of the corner values using multilinear interpolation weights. Subtracting $W_m$ yields $B_{m+1}(u_m)-B_m(u_m)$. At $u_m$ the phases are exactly $mz_i$. Replacing the peak $r_i$ by $z_i$ costs at most $|r_i-z_i|/\min(r_i,1-r_i)\le7e$ by comparison at the two peaks and endpoints, with $z_i=0$ checked directly. This proves (2).

Let $h=H+1$ and $w_m=1/m^2$. Summation by parts gives
$$
\begin{aligned}
\sum_{m\ge h}w_m[B_{m+1}(u_m)-B_m(u_m)]
={}&-w_h B_h(u_h)\\
 &+\sum_{m>h}(w_{m-1}-w_m)B_m(u_{m-1})\\
 &+\sum_{m>h} w_m[B_m(u_{m-1})-B_m(u_m)].
\end{aligned}
$$
The first term is nonnegative because $h\equiv80\pmod{210}$ and $A_h$ is maximal. The other losses sum to at most
$$
Ce\left(\sum_{n\ge h} n(w_n-w_{n+1})+\sum_{m>h}w_m\right)
=Ce\left(1/h+2\sum_{m>h}w_m\right)\le 3Ce/H.
$$
All the series converge absolutely by boundedness of the primitive. Consequently $\sum_{m>H} (\mu_m-W_m)/m^2\ge -(3C+7)e/H$ by (2).

Now $F'_m(v)=(m-v)^{-2}\in[m^{-2},(m-1)^{-2}]$. In replacing the derivative by the lower value $m^{-2}$, an additional loss is possible only when $\mu_m<W_m$, so in at most 48 residues per period. Since the reference tents have slopes bounded by 7, the peak and phase bounds give $|\mu_m-W_m|\le 7(m+1)e$. Thus the loss per such term is at most
$$
7(m+1)e\left((m-1)^{-2}-m^{-2}\right)\le 14(1+2/H)e/(m-1)^2.
$$
Sum this using $\sum_{j\ge0}(H+Pj)^{-2}\le H^{-2}+1/(PH)$. Combining,
$$
\begin{aligned}
(D-D_H)(z)-(D-D_H)(r)
&\ge -\left[\frac{3C+7}{H}+14\cdot48(1+2/H)
\left(\frac1{H^2}+\frac1{210H}\right)\right] e\\
&= -\frac{21894699793}{2595719779390}\,e .
\end{aligned}
$$
The coefficient is smaller than $1/100$. Thus in the first case of (1) we obtain
$$
D(z)-D(r)\ge \frac{40624980009}{25957197793900}e.
$$
This gain exceeds $e/1000$ whenever $e>0$. Both alternatives therefore imply the global estimate $D(z)-D(r)\ge e/1000$. This proves uniqueness and hence the claimed extremal formula, by continuity, uniform prime-band asymptotics, and approximation of the four distinct target ratios by actual entries.

## Numeric check

Run `python3 -B constant4_midpoint.py`. The proof of the interval is identical to the numeric argument in `Pascal_three.md` with step $P=210$. Explicitly, for each nonzero residue height $W$, if $b$ is the first index above $10^6$ in that residue class, its tail is at most $-\log(1-W/(b-105))/210$, and differs from this upper bound by at most
$$
11025W\big((b-106)^{-4}+(b-106)^{-3}/630\big).
$$
The factor is $210^2\cdot6/24$. The program brackets the logarithm by three terms of its convergent positive series and a geometric tail. All interval endpoints are rounded outwards.
