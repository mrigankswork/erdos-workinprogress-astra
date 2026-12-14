# Erdős #404: full dimension at every fixed start and every odd prime

**Partial theorem.** For any odd prime \(p\) and positive integer \(a\), define
\[
 \mathcal S_{a,p}
 =\left\{1+\sum_{i\ge1} e_i\,(a+1)\cdots(a+i):e_i\in\{0,1\}\right\}
 \subseteq\mathbb Z_p .
\]
Its Hausdorff dimension is **one** in the metric \(|x-y|_p\). In fact there
is a probability measure supported on this set and a constant
\(\theta_p<1\) such that, uniformly in \(b\bmod p^k\),
\[
 \nu(b+p^k\mathbb Z_p)\le p^{-k+O_{a,p,\epsilon}(k^{\theta_p+\epsilon})}
 \quad(\epsilon>0).
\]
Consequently the number of distinct residues of finite sums with the
first factorial prescribed, after division by \(a!\), is at least
\(p^{k-O_{a,p,\epsilon}(k^{\theta_p+\epsilon})}\). For sufficiently large
primes we can take \(\theta_p=2/3+O(1/p)\). These are statements about **many
targets at one fixed integer start**; they do not imply that the
particular target zero belongs to the set.

The Fourier levels and fixed row law are inspired by the
[Davis collection's tail argument](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/tail-estimate/),
which credits Durfee and Branch. We give the full calculation, including
the reverse lifting argument, so no estimates from that recursion or
unproved conjectures are needed here. For prior results distinguishing the parameter set from the target set,
see [Branch's November paper](https://github.com/oakplank/mathematics/blob/bfdb022fb08561b16a5567d5ee5c27f017890dfb/erdos/404/odd-prime-positive-measure.md):
it studies the parameters admitting zero and shows the fair subsum law
has a square-integrable density for almost every parameter. The present
bound is pointwise at the ordinary integer parameters, for a specified
row law; it does not prove absolute continuity. No priority claim is made.

## 1. One row law for all precisions

Write \(P_i(x)=\prod_{r=1}^i(x+r)\), with \(P_0=1\), and \(v=v_p\).
For a binary row of length \(p\) let
\(R(x)=\sum_{i=0}^{p-1}e_iP_i(x)\).
Let \(R_0\) be the number of distinct possible \(R(-p)\bmod p^2\);
choose one word per residue attained and choose a word uniformly among
these \(R_0\) words. Put
\[
 \sigma=\log_p R_0,\qquad
 \delta=2-\frac{p-1}{p}\sigma.
\]
Then \(0<\delta<1\). Indeed, after dividing by the last unit and
reversing, the row weights at \(-p\) are \((-1)^j/j!\) for \(0\le j<p\).
Each pair of consecutive weights at offsets \((1,2),(3,4),\ldots,(p-2,p-1)\)
consists of two units \(u,w\) with \(w\ne\pm u\bmod p^2\).
Adjoining both binary choices to any nonempty set of residues increases
its size by at least three or fills the group. To see this, adjoining
\(u\) alone increases the size by at least one unless already full.
If the increase is exactly one, the old set is a single cyclic interval
in step \(u\), by counting its runs. The new interval has length at least
two; translating it by \(w\) then adds at least two points unless it
fills the group (the shift and its negative are both at least two
steps). If the first increase was at least two, the second gives at
least one unless already full. Starting with offset zero therefore gives
\(R_0\ge(3p+1)/2\). For \(p\ge5\), this exceeds \(p^{p/(p-1)}\), since
\(p^{1/(p-1)}\le5^{1/4}<3/2\). At \(p=3\), the three weights \(1,-1,1/2\)
give six residues modulo 9, also above \(3^{3/2}\).

For completeness, \(R_0=p^2\) for all sufficiently large primes by the
short-product row theorem in the [Davis collection](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/hankel/)
or the carry-entropy proof in this series (use just precision 2).
This input is needed only for the sharper asymptotic exponent, not
for dimension one at any prime.

For \(x\in p\mathbb Z_p\), use independent copies of the same row law
at positions \(jp,\ldots,jp+p-1\) for each \(j\ge0\) and set
\[
 Z(x)=\sum_{i\ge0}e_iP_i(x),\quad
 \phi_k(x,t)=\mathbb E\exp(2\pi i(tZ(x)\bmod p^k)/p^k),
 \qquad D_k(x)=\sum_{t\bmod p^k,\ p\nmid t}|\phi_k(x,t)|^2 .
\]
Each of these levels only depends on \(x\bmod p^k\); at most \(k\)
rows are needed. Put \(T_0(x)=1\), and
\(T_k(x)=1+\sum_{i=1}^k D_i(x)\). Orthogonality gives
\[
 T_k(x)=p^k\sum_{b\bmod p^k}\Pr(Z(x)\equiv b)^2 .
\]

## 2. A deterministic inequality for overlapping windows

Fix an ordinary nonnegative integer \(z\) divisible by \(p\). Put
\(t_i=v(z+ip)\), \(V_j=\sum_{i=1}^j t_i=v(P_{jp}(z))\), \(V_0=0\).
Whenever \(V_j<k\), write \(\ell=k-V_j\) and \(x=z+jp\). We have
\[
 D_k(z)\le T_{V_j}(z)D_\ell(x),\qquad
 \frac{T_k(z)}{T_{k-1}(z)}\le 1+D_\ell(x).                     \tag{1}
\]
In fact \(Z(z)=A+P_{jp}(z) Z'(x)\), where the prefix \(A\) and
the fresh tail \(Z'\) are independent. Group the unit frequencies
modulo \(p^k\) by their residue \(u\bmod p^\ell\).
The tail factor is constant on each such group, and the sum of the
squared prefix factors over the \(p^{V_j}\) lifts is at most
\[
 p^{V_j}\Pr(A\equiv A'\bmod p^{V_j})=T_{V_j}(z)
\]
by orthogonality applied to an independent copy \(A'\) and the triangle
inequality. Multiplication of \(u\) by the unit
\(P_{jp}(z)/p^{V_j}\) permutes the primitive frequencies. This proves
the first inequality, and monotonicity of \(T\) proves the second.
Different levels may use overlapping tails: (1) always estimates the
same product measure. Also \(T_k/T_{k-1}\le p\) by splitting classes.

## 3. Reverse transfer with bounded jumps

For integers \(1\le B<\ell\), let \(\mathcal G(\ell,B)\) consist of
the classes \(x\equiv0\bmod p\) modulo \(p^\ell\) for which
\(v(x+ip)\le B\) for \(1\le i\le\ell\). We claim
\[
 \sum_{x\in\mathcal G(\ell,B)}D_\ell(x)
 \le p^{\,\delta\ell+2B+O_p(\log^2(2\ell))}.                 \tag{2}
\]

**One reverse step.** A completed first row has valuation \(s=v(x+p)\)
and is followed by remaining precision \(m\ge1\). Fix the successor
\(y_0\bmod p^m\) and successor unit character \(u\bmod p^m\).
Sum over predecessors \(x,t\bmod p^{m+s}\), with \(t\) a unit and
\[
 y=x+p\equiv y_0\bmod p^m,\qquad v(y)=s,\qquad
 tP_p(x)\equiv p^s u\bmod p^{m+s}.
\]
The successor factor in the squared Fourier modulus is then fixed.
The sum of the first-row squared factors is at most
\(p^{2s-\sigma}\).

To prove this put \(\lambda=tP_{p-1}(x)\). It is a unit and satisfies
\(\lambda y=p^su\bmod p^{m+s}\), so it determines the entire predecessor.
When \(m>s\), admissible \(\lambda\)'s lie in one class modulo \(p^{m-s}\);
when \(m\le s\), allow all units. Put \(d=(m-s)_+\) and
\(b=m+s-d=\min(2s,m+s)\ge2\).
For \(0\le j<p\) write
\[
 C_j(Y)=\prod_{i=1}^j(Y-i)^{-1}=\sum_{r\ge0} c_{jr}Y^r
 \quad\text{in }\mathbb Z_p[[Y]].
\]
The contribution at reverse offset \(j\) to the character argument is
\[
 tP_{p-1-j}(x)=\lambda C_j(y)
 =\lambda C_j(0)+c_{j1}p^su+
      \sum_{r\ge2}c_{jr}(p^su)^r\lambda^{1-r}
 \pmod {p^{m+s}}.
\]
The terms with \(r\ge2\) are independent of the lift since
\(2s+d\ge m+s\). Thus writing \(\lambda=\lambda_*+p^d w\), the row
character equals a word-dependent fixed phase times the character at
level \(b\) of \(wR(-p)/P_{p-1}(-p)\). Extend the sum over \(w\) to
all classes modulo \(p^b\) using this linear character formula and
nonnegativity of squared moduli. Orthogonality bounds it by \(p^b\)
times the collision probability of \(R(-p)\bmod p^b\), which is
\(1/R_0\) for \(b\ge2\). This proves the one-step bound.

**Summing different itineraries.** The terminal row has residual depth
\(g\le B\), and its starting parameter modulo \(p^g\) is necessarily
\(-p\). Its total primitive squared Fourier mass is at most \(p^g\).
Fix the number \(q\) of completed rows and \(g\). Construct predecessors
backwards from each terminal state. From a nonzero \(y_0\bmod p^m\)
the only possible \(s\) is \(v(y_0)<m\); from \(y_0=0\) the choices
are \(m\le s\le B\), forcing the new precision \(m+s\ge 2m\).
There are at most \(\log_2\ell\) ambiguous steps on any path and at
most \(B\) choices at each. More formally divide each transition's
nonnegative row weight by \(p^{2s-\sigma}\), and also by \(B\) at
ambiguous nodes. The sum of these normalized weights out of any state
is at most one by the one-step estimate. Therefore all length-\(q\)
path weights sum to at most one after normalization, even if some paths
are discarded. Restoring the factors costs at most
\[
 B^{\log_2\ell}p^{2(\ell-g)-\sigma q}
\]
on paths ending at depth \(\ell\). These are exactly the row factors
of the original product by independence and the character transition,
and the restrictions to good starts only discard paths.

For each good path, counting multiples of powers of \(p\) in the \(q\)
consecutive shifted row indices gives
\[
 \ell-g=\sum_{i=1}^q v(x+ip)
 \le q+\sum_{r=1}^{B-1}(q/p^r+1)\le qp/(p-1)+B.
\]
It follows that
\(g+2(\ell-g)-\sigma q\le\delta\ell+(1-\delta)g+(2-\delta)B\).
To get the stated \(2B\) rather than \(3B\), note that the same
count **including the terminal jump capped at \(g\)** gives
\(\ell\le(q+1)p/(p-1)+B\). Thus
\(2\ell-g-\sigma q\le\delta\ell+(2-\delta)B+\sigma-g\).
Summing over at most \(\ell^2\) choices of \(q,g\) proves (2).

## 4. Sampling every level at the fixed start

For large \(X\) put
\[
 L=\lceil\log_p X\rceil,\qquad
 c=\frac{1-\delta}{3+\delta},\qquad B=\lfloor c L\rfloor.
\]
For \(L\le k\le X\) choose the largest \(j\ge0\) with \(V_j\le k-L\).
Then \(j\le X\) and \(L\le\ell=k-V_j<L+t_{j+1}\).
For the fixed \(z\), all \(t_i\) with \(i\le X+2L+1\) are
\(O_{z,p}(L)\). Mark a start \(j\) exceptional if some one of its next
\(L+B\) row valuations exceeds \(B\). Among \(0\le j\le X\) there
are at most \(O_p(L(Xp^{-B}+1))\) such starts, by counting a single
residue class of \(j\) modulo \(p^B\) for each offset. Each start can
account for at most \(t_{j+1}=O_{z,p}(L)\) values of \(k\). Thus the
exceptional levels together cost at most
\(O_{z,p}(L^2(Xp^{-B}+1))\) in \(\log_p T_{\lfloor X\rfloor}\), by
the trivial factor \(p\).

For all other levels \(L\le\ell\le L+B\) and \(x=z+jp\) belongs to
\(\mathcal G(\ell,B)\). Each pair \(j,\ell\) gives just one \(k\).
For each fixed \(\ell\), the residues \(z+jp\bmod p^\ell\) occur
with multiplicity at most \(1+X/p^{\ell-1}\le 1+p\).
Using (1), \(\log_p(1+D)\le D/\log p\), and (2), the nonexceptional
cost is at most
\[
 p^{\delta(L+B)+2B+O_p(\log^2(2L))}.
\]
The first \(L-1\) levels cost \(O(L)\). Balancing the two displayed
costs via \(\delta+(2+\delta)c=1-c\) gives
\[
 \log_p T_k(z)\le k^{\theta_p+o(1)},\qquad
 \theta_p=1-c=\frac{2+2\delta}{3+\delta}<1 .                \tag{3}
\]

## 5. A simultaneous ball bound, not only a counting bound

Let \(\mu\) be the law of \(Z(z)\). At depth \(k\) the mean of
\(\mu(b+p^k\mathbb Z_p)\) for \(b\) sampled from \(\mu\) equals
\(p^{-k}T_k(z)\). By Markov's inequality the set of points where
this mass exceeds \(4k^2p^{-k}T_k(z)\) has measure at most \(1/(4k^2)\).
Removing all such sets for \(k\ge1\) leaves measure greater than
\(1/2\). Restrict \(\mu\) to the remaining set and renormalize.
Every ball meeting it has the required bound, with \(8k^2\) in place
of \(4k^2\). For any \(s<1\), (3) bounds the mass of all balls by
a constant times their radius to power \(s\), so the mass distribution
principle gives Hausdorff dimension at least one, the ambient dimension.

Finally choose a fixed positive multiple \(z\) of \(p\) with \(z>a\).
Prescribe \(a!\), skip the indices strictly between \(a\) and \(z\),
and use the above law from \(z!\) onward. The resulting normalized
sum is \(1+(z!/a!)Z(z)\). This only shifts depths by the fixed
\(v_p(z!/a!)\). Modulo any \(p^k\), the infinite tail is represented by
a finite truncation, proving the counting assertion too.

**Missing step.** Even very high dimension does not imply positive
Haar measure, an interior ball, or membership of zero. The proof
controls the accumulation of losses but allows infinitely many
exceptional levels. No fixed-start proof of Erdős #404 follows.
