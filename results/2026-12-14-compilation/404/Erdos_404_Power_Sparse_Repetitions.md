# Erdős #404: one fixed integer start with power-sparse repetitions

**Partial theorem, not a binary solution.** The original question requires
each factorial to occur at most once. Here the total number of extra copies
through index \(N\) is \(O(N^{0.669})\) for a single explicit prime, and the
exponent can be brought arbitrarily close to \(2/3\) by choosing a sufficiently
large prime once. There is no varying starting integer.

For the prime \(p=1009\), there are nonnegative integers \(c_m\), \(c_1=1\), with
\[
  \sum_{m\ge1}c_m m!=0\quad\text{in }\mathbb Z_p,\qquad
  \sum_{m\le N}(c_m-1)_+\ll N^{0.669},\qquad
  c_m\ll(\log(2m))^3.
\]
In fact there are deterministic bounds \(B_m\ge1\), independent of the target,
with the same two growth bounds such that
\[
  \left\{\sum_{m\ge p}c_m\frac{m!}{p!}:0\le c_m\le B_m,\ c_m\in\mathbb Z\right\}
  =\mathbb Z_p.
\]
The same conclusion holds for every sufficiently large prime with exponent
\(2/3+2/(p-1)+\delta\) for any \(\delta>0\), allowing constants to depend on
\(p,\delta\). In particular, for every \(\eta>0\) one may fix a prime once to
obtain exponent \(2/3+\eta\).

The Fourier setup is related to the [Davis collection's tail
estimate](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/tail-estimate/).
Here we use an exact reverse transfer, normalize one digit at a time, and
insert an independent small mixed-radix correction only at exceptional rows.
The normalization step is important: a bound for a sparse set of bad
classes at each depth alone does not yield any positive integer in a
limiting good set.

## 1. Two row alphabets

Write \(P_i(x)=\prod_{a=1}^i(x+a)\), \(P_0(x)=1\), and call
\(rp,\ldots,(r+1)p-1\) row \(r\), for \(r\ge1\). The valuation of each
\(m!/p!\) in that row is
\(V_r=v_p((rp)!/p!)\), and \(s_r=V_{r+1}-V_r=1+v_p(r+1)\).

Use two fixed laws on binary row words with disjoint permitted positions,
each making \(R(-p)=\sum_{i=0}^{p-1}e_iP_i(-p)\) uniform modulo \(p^2\).
Indeed \(P_{p-1-j}(-p)/P_{p-1}(-p)=(-1)^j/j!\). For \(p=1009\) the
following exact finite check gives two disjoint alphabets: choose one
representative subset per residue and choose the residue uniformly.

~~~python
import math
p = 1009
assert all(p % d for d in range(2, math.isqrt(p)+1))
q = p*p
mask = (1 << q) - 1
for start, end in [(0, 23), (64, 88)]:
    S = 1
    for j in range(start, end+1):
        w = (-1)**j * pow(math.factorial(j), -1, q) % q
        S |= ((S << w) & mask) | (S >> (q-w))
    assert S == mask
~~~

For all sufficiently large primes the same disjointness follows from the
companion *Carry entropy* argument with \(q=p^2\): split the full dyadic
bands into four groups instead of two. Each has \(\gg\log p\) bands whereas
only \(O(1+\log\log p)\) can leave support at most half when the exponent is
fixed at two. Pair the four groups and use pigeonhole.

Take both laws independently in every row, and independently across rows.
Their sum is binary by disjointness. This is the uncorrected raw law.

## 2. Fourier control for one valuation itinerary

Use \(e_k(v)=\exp(2\pi i(v\bmod p^k)/p^k)\). For one of the two laws, a
starting parameter \(x\in p\mathbb Z_p\), and \(L+1\) rows, put
\[
 Z_x=\sum_{a=0}^{L}P_{ap}(x)R_a(x+ap),\qquad
 D_k(x)=\sum_{t\bmod p^k,\ p\nmid t}|\mathbb E e_k(tZ_x)|^2.
\]
A choice of \(L\) completed row jumps \(s_1',\ldots,s_L'\) and terminal
depth \(g\ge1\) specifies
\[
 v_p(x+ip)=s_i'\ (1\le i\le L),\quad p^g\mid x+(L+1)p,\quad
 k=g+\sum_i s_i'.
\]
On that itinerary,
\[
 \sum_{x\bmod p^k} D_k(x)
 \le p^{(g-2)_++2\sum_i(s_i'-1)}. \tag{1}
\]
Only the indicated parameter classes are summed.

Here is a proof to keep the note self-contained for the explicit prime.
At the last row, \(x+Lp=-p\bmod p^g\); there is one parameter class, and
orthogonality with the initial two-digit uniformity gives the bound
\(p^{(g-2)_+}\). Reverse one completed row of jump \(s\) with \(m\ge1\)
digits remaining after it. Hold the next row parameter \(y_0\bmod p^m\)
and unit frequency \(u\bmod p^m\) fixed. The lifted parameter and frequency
\(x,t\bmod p^{m+s}\) obey
\[
 y=x+p\equiv y_0\pmod{p^m},\qquad
 \lambda=tP_{p-1}(x),\qquad
 \lambda y\equiv p^su\pmod {p^{m+s}}.
\]
Each unit \(\lambda\) determines the lift uniquely, and all admissible
values are congruent modulo \(p^a\) for \(a=(m-s)_+\). For \(0\le j<p\)
expand \(C_j(Y)=\prod_{b=1}^j(Y-b)^{-1}=\sum_{d\ge0}c_{jd}Y^d\) over
\(\mathbb Z_p\). We have
\[
 tP_{p-1-j}(x)=\lambda C_j(y)=
 \lambda C_j(0)+c_{j1}p^su+
 \sum_{d\ge2}c_{jd}(p^su)^d\lambda^{1-d}\pmod{p^{m+s}}.
\]
The terms after the first are constant across the lifts since
\(2s+a\ge m+s\). Writing \(\lambda=\lambda_*+p^a b\), the phase of one
row word is therefore a fixed unit complex number (depending on the word)
times \(e_{m+s-a}(bR(-p)/P_{p-1}(-p))\).
Extending the nonnegative squared Fourier sum to all \(b\bmod p^{m+s-a}\)
and using orthogonality, its total is at most
\(p^{(m+s-a-2)_+}\le p^{2(s-1)}\): group the words by the displayed
residue and bound each weighted group by its probability. The downstream
squared coefficient is constant on these lifts, by independence and
\(P_{p+i}(x)=P_p(x)P_i(x+p)\). Iteration gives (1).

For a probability on \(\mathbb Z_p\), define its level-\(k\) discrepancy
as the maximum over \(z\bmod p^k\) of
\[
 \left|p^k\Pr(Z=z\bmod p^k)-p^{k-1}\Pr(Z=z\bmod p^{k-1})\right|.
\]
For the independent sum of the two row laws this discrepancy is bounded
by \(\sqrt{D_k^{(1)}(x)D_k^{(2)}(x)}\) by Fourier inversion on the primitive
frequencies and Cauchy–Schwarz. Translation, unit scaling and convolution
with any independent summand cannot increase the discrepancy.

## 3. Count exceptional rows on the actual integer orbit

For \(X=2^d\), consider \(X\le r<2X\), and let \(L=\lceil\log_p X\rceil\).
For large \(X\) take the suffix from row \(r-L\) to row \(r\).
For each digit \(1\le g\le s_r\), take
\[
 x=(r-L)p,\qquad k=V_r-V_{r-L}+g,\qquad
 a_r=(1+\log_p(r+1))^{-2}.
\]
Mark row \(r\) if either energy \(D_k(x)>a_r/2\) at any such digit.
We may also mark all rows with any of the \(L+1\) jumps satisfying
\(s_i-1>L/3\). There are \(O_p(L X^{2/3})\) of these by divisibility.
Mark all rows in finitely many initial dyadic ranges.

On the remaining rows, at most one of \(r-L+1,\ldots,r+1\) has valuation
greater than \(\log_p L\). If \(b\) is the maximum valuation of the
first \(L\) of these integers, counting multiples gives
\[
 \sum_{i=r-L}^{r-1}(s_i-1)\le L/(p-1)+b,
 \qquad (g-2)_++2b\le 2L/3+O_p(\log(2L)).
\]
There are only \(L^{O_p(1)}\) possible itineraries and digit choices:
specify \(r\bmod p^{1+\lfloor\log_p L\rfloor}\), the possible single higher
valuation, and \(g\). Within each such choice \(k\ge L+1\), so the
\(x=(r-L)p\) are **distinct** modulo \(p^k\): two different row indices
differ by less than \(X\le p^L\). Thus (1) and the energy threshold bound
the number of marked rows in this dyadic range by
\[
 X^{2/3+2/(p-1)}(\log(2X))^{O_p(1)}. \tag{2}
\]
This count concerns actual positive integer rows, not Haar-almost-all
starting parameters.

## 4. An inexpensive correction on a marked row

At a marked row ending before \(n=(r+1)p\) put \(s=v_p(n)\).
Take \(M\) minimal with \(M!\ge p^s\), and \(D=v_p(M!)\).
For \(p\ge5\), \(M\le(p-1)s<p^s\), since \((p-1)!\ge p\);
in particular \(D\le s\) and \(n-1-M\ge p\) for \(r\ge1\).
Set
\[
 b_j=\frac{(n-1-j)!}{(n-1-M)!},\qquad 0\le j\le M.
\]
As \(b_j\equiv(-1)^{M-j}M!/j!\bmod p^s\), the sums
\(\sum_{j=1}^M c_j b_j\) with \(0\le c_j<j\) cover all residues modulo
\(p^s\). Indeed the signed mixed-radix sums before reduction span a
consecutive interval of length \(M!\): flip each negative digit to
\(j-1-c_j\), introducing just a constant translation.

For another such digit vector \(d_j\), use the exact identity
\[
 \sum_{j=1}^M d_j(b_{j-1}+j b_j)=n\sum_{j=1}^M d_j b_j.
\]
This adjusts the next \(D\) digits arbitrarily, as \(D\le s\). Thus the
combined nonnegative sums cover modulo \(p^{s+D}\) with each coefficient
at most \(O(M^2)\). The factorial \((n-1-M)!/p!\) has valuation
\(V_r-D\), because \(v_p(n-j)=v_p(j)\) for \(1\le j\le M\).
Choose a representative uniformly over the \(p^{s+D}\) classes
and multiply by this factorial ratio. The resulting correction variable
is uniform on the multiples of \(p^{V_r-D}\) modulo \(p^{V_{r+1}}\).

Use one independent correction per marked row, in addition to the binary
law. Attach that scalar random variable to the row containing \(n-1-M\),
its **first** possible position. Different corrections may overlap in
indices; their coefficients are added, and the variables remain independent.
In particular they do not replace or constrain any binary choices.

## 5. Rolling normalization and full coverage

Let \(Z\) denote the sum of all raw binary terms and corrections. The raw
variables are independent by their attachment rows, and a variable attached
to row \(i\) is divisible by \(p^{V_i}\). All series converge and only
finitely many variables are relevant to each fixed modulus.

Start with the raw probability \(\mu_0\). Recursively reweight to a law
\(\mu_v\) making \(Z\bmod p^v\) uniform. At digit \(v=V_r+g\),
\(1\le g\le s_r\), define
\[
 T_v(z)=p^v\mu_{v-1}(Z=z\bmod p^v).
\]
We show \(T_v(z)\ge1-a_r\) for large rows and \(T_v(z)=1\) on marked
rows. Multiplying the preceding probability measure by
\(1/T_v(Z\bmod p^v)\) then gives the required law, with the multiplying
factor at most \((1-a_r)^{-1}\) on unmarked rows and exactly one on all
marked rows.

On a marked row the raw discrepancy at that digit is zero by the independent
uniform correction. All earlier reweightings depend only on
\(Z\bmod p^{v-1}\), so the conditional distribution of the new digit
remains uniform. This includes every initially marked row.

For an unmarked row let \(w=V_{r-L}\), so \(v-w=k\) as in Section 3.
Under \(\mu_w\), the variables attached before row \(r-L\) have a sum
uniform modulo \(p^w\). The remaining variables retain their original
independent laws, independent of this prefix: reweighting through digit
\(w\) uses only prefix variables. After division by \(p^w\), the remaining
sum modulo \(p^k\) is the Section 3 binary suffix times a unit plus independent
corrections. Thus its level-\(k\) discrepancy is at most \(a_r/2\).
Consequently the level-\(v\) discrepancy under \(\mu_w\) is also at most
\(a_r/2\): condition on the prefix, which matches the required residue
modulo \(p^w\) with probability exactly \(p^{-w}\), cancelling the scale
factor \(p^w\).

The quotient \(d\mu_{v-1}/d\mu_w\) is a function of \(Z\bmod p^{v-1}\).
It is bounded by
\[
 \prod_{i=r-L}^r(1-a_i)^{-s_i}\le 2
\]
for large enough \(r\), by induction: the sum of the jumps over these
rows is \(O_p(L)\) by counting multiples of powers of \(p\), while
\(a_i=O_p(L^{-2})\). Enlarge the initially marked ranges as needed.
Multiplying the two probabilities in the discrepancy by the same quotient
on each lower class therefore costs at most two. Since the preceding
measure is uniform on the lower classes, \(|T_v(z)-1|\le a_r\).
This completes the induction.

In particular the raw support meets every residue at every depth. Compactness
of the product of the finite word and correction choices gives simultaneous
coverage of each target in \(\mathbb Z_p\).

## 6. Budget and fixed-start identity

Each marked row contributes at most \(O_p((\log(2r))^3)\) total extra copies
by Section 4. For any given index \(m\), only \(O_p(\log(2m))\) corrections
can include it, since their endpoints \(n\) satisfy
\(0<n-m\le1+(p-1)\log_p n\). This gives the claimed individual bound.
Summing (2) over dyadic ranges, including the \(O_p(\log N)\) possible
overshoot in endpoints, proves the total bound. For \(1009\),
\(2/3+2/1008<0.669\), leaving room for all logarithmic factors.

Finally include \(1!\) and \((p-1)!\) exactly once. Wilson's theorem gives
\(-(1!+(p-1)!)/p!\in\mathbb Z_p\); use this as the covered tail target.
A finite nonempty sum of positive integers cannot vanish in \(\mathbb Z_p\),
so the identity has infinitely many nonzero terms. Removing every extra
copy, rather than controlling their total number, remains necessary for
the original conjecture.

## 7. A consequence with no repetitions at all

For \(p=1009\), the set of p-adic sums of **distinct** factorials beginning
with any prescribed positive \(a!\) has Hausdorff dimension one.
This still holds with any compatible finite initial word prescribed, and
with all subsequent nonzero bits restricted to just **49 positions per
row**: the two reversed coordinate intervals from Section 1. No assertion
is made that the particular point zero belongs to that binary set.

To see this first take the raw binary support \(S\) of normalized tails from
\(p!\) on, using only those positions. Call the total correction support
\(C\); we proved \(S+C=\mathbb Z_p\). Since each component of \(C\) has
coefficient at most \(B_m-1\), and indices \(m\ge p(k+1)\) vanish modulo
\(p^k\) after normalization, the number of classes of \(C\) at depth \(k\)
is at most
\[
 \prod_{p\le m<p(k+1)} B_m
 \le \exp\!\left(\sum_{p\le m<p(k+1)}(B_m-1)\right)
 \le \exp(O(k^{0.669})).
\]
For any countable cover of \(S\) by balls of radii \(p^{-k_i}\), their
sums with \(C\) cover \(\mathbb Z_p\). Haar measure gives
\[
 1\le \sum_i p^{-k_i}\exp(O(k_i^{0.669})).
\]
For each \(d<1\) the summands are at most \(p^{-dk_i}\) for large
\(k_i\), proving the dimension claim, since p-adic covers may be taken
by balls. The same argument gives the lower bound
\(p^k\exp(-O(k^{0.669}))\) on occupied classes at every precision.

Discarding any fixed finite prefix leaves a tail whose finitely many
translates cover the old support, so that tail also has dimension one.
Prescribing the desired prefix and undoing the fixed normalization
are a translation and a similarity, respectively. For all sufficiently
large primes the same proof applies with the exponent of the main
theorem and the corresponding binary supports.
