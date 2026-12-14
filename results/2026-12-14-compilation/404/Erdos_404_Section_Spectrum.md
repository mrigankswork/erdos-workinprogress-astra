# Erdős #404: a sublinear primitive-phase criterion at one fixed pair

**Conditional reduction, not a solution.** This concerns actual positive
integer factorials, with all coefficients binary. It couples all earlier
carries through the same probability law. No lower section is spent
per high digit. The missing bound is an arithmetic lower estimate for the
energy of a single character, not a density claim about starting indices.

Fix \(p=1009\). We will use the two disjoint 2-digit row alphabets
of *One fixed integer start with power-sparse repetitions* and the
verified **one-row** height-11 spare construction in
*An explicit fixed-prime binary bridge*. We use the exact reverse estimate
proved in the former note and the overlapping collision inequality of
*Full dimension at every fixed start and every odd prime*. All constants
in the proposed arithmetic test can be given by elementary formulas
below; only its simplified asymptotic version uses big-O notation.

## The test

Take \(g\ge12\), a positive integer \(n\) with \(p^g\mid n\), and
**choose** any integer \(1\le L\le p^{g-2}\). Write
\[
 z=n-(L+1)p,\qquad D=L+v_p(L!),\qquad K=D+g.
\]
The \(L\) complete rows immediately before the terminal row
\([n-p,n-1]\) start at \(z\). Their endpoints (the first indices after
them) are \(n-ip\), \(i=L,L-1,\ldots,1\), with jump heights
\(s_i=1+v_p(i)\). The total is \(D\). In a row ending at \(N\) call
\(j\in[0,p-1]\) the reversed offset of the index \(N-1-j\).
Let \(J\) consist of the indices in these \(L\) earlier rows whose
height is at most two and whose reversed offsets are outside
\([0,23]\cup[64,88]\). Thus the terminal row is not in \(J\).
Put \(b_m=m!/z!\), and set \(a=10^{-5}\).

Here are two explicit nonnegative penalties \(R(L),Q(L)\) specified
in Section 2 below, independent of \(n,g\), both \(O_p(L^{0.669})\).
The test is
\[
 \boxed{\quad
 2\min_{p\nmid u}\sum_{m\in J}
       \left\|\frac{u b_m}{p^K}\right\|_{\mathbb R/\mathbb Z}^2
 \ \ge\ g\log p+R(L)+Q(L)+a(g-12)-\log(1-e^{-a}).
 \quad}                                                        \tag{T}
\]
If for **every** \((g,n)\) there is **some** allowed \(L\) satisfying
(T), then the normalized binary tail starting at \(p!\) fills
\(\mathbb Z_p\). In particular \(f(1,1009)=\infty\). Alternatively
at each pair the weaker test (M) of Section 3 suffices.

For instance \(L=g^2\) is allowed. A failure of the conclusion would
then force at some gate and at **every** permitted window size a
primitive character with energy below the threshold in (T). At size
\(g^2\) that threshold per fair coordinate is
\(O_p(g^{-0.662})\), since \(|J|=960(L-\lfloor L/p^2\rfloor)\).
For \(L=\lceil g^{1/0.669}\rceil\), the threshold is only \(O_p(g)\)
in total. This is not the elementary union bound over all
\(p^{D+g}\) frequencies, which would demand energy of order \(D+g\).
These asymptotics alone do not discharge even a single unchecked gate.

## 1. The raw law and conditional probabilities

Write \(V_r=v_p((rp)!/p!)\) for row \(r\ge1\), with height
\(s=V_{r+1}-V_r=v_p((r+1)p)\). The random variable is the full binary
sum of \(m!/p!\), \(m\ge p\). Choose independently in every row:

* The two fixed laws on reversed offsets \([0,23]\) and \([64,88]\),
  each uniform modulo \(p^2\) at the row parameter \(-p\), choosing
  one word per residue. Denote the two lanes by \(A,B\).
* On the remaining 960 positions take independent fair bits when
  \(s\le2\). When \(s\ge3\), instead choose one spare word per residue
  at parameter \(-p\) modulo \(p^{11}\), uniformly over those residues.

The lanes are also mutually independent. The spare law exists by
`verify_404_spare.cpp`; it is not the multirow extension. At every row
the raw law has zero primitive Fourier discrepancy for the first
\(\min(11,s)\) new digits: modulo these digits the normalized row
parameter equals \(-p\), later terms vanish, and one of the row laws
is uniform. This statement does not require any prior successful lifts.

For a probability \(\mu\) on normalized sums put
\[
 F_v(b)=p^v\mu(b\bmod p^v),\quad F_0=1,\qquad
 m_v=\min_{b\bmod p^v} F_v(b)/F_{v-1}(b).
\]
The latter is used only when all lower masses are positive, and
\(m_v\le1\). The induction target for the raw law is \(m_v\ge e^{-a}\)
for every \(v\). At every digit of zero primitive discrepancy we have
\(m_v=1\) provided the previous masses are positive.

We need a general local estimate. If a suffix beginning at some row
boundary of valuation \(w\) has level-\((v-w)\) discrepancy \(d\)
after division by \(p^w\), then
\[
   m_v\ge 1-d\prod_{w<i<v}m_i^{-1}.                            \tag{1}
\]
Indeed fix the desired residue \(b\); the earlier independent rows
must land in its class modulo \(p^w\). Averaging the normalized
discrepancy over such prefixes gives
\(|F_v(b)-F_{v-1}(b)|\le F_w(b)d\), whereas
\(F_{v-1}(b)\ge F_w(b)\prod_{w<i<v}m_i\).
This is the same carry accounting as rolling normalization, applied
directly to conditional masses. No independence of the digits of the
sum is asserted.

## 2. Explicit lower penalties

For either fixed lane, write \(T_d=p^d\sum_b\Pr(Z=b\bmod p^d)^2\)
for the collision factor of the lane on the \(L\) earlier rows,
normalized to their start \(z\). Write \(D_k^{(A)}(x)\) for the sum
of squared primitive Fourier magnitudes at level \(k\) of a fresh lane
beginning at a row parameter \(x\), and likewise for \(B\).
Only rows visible at that level matter. We bound
\[
 \log T_D\le R(L),\qquad
 \sum_{v=V_{z/p}+1}^{V_{z/p}+D} -\log m_v\le Q(L)                \tag{2}
\]
assuming for the second inequality that the induction target is already
known through the \(L\) earlier rows. The first inequality has no
such assumption. Immediate bounds are
\[
 R_0=(\log p)\sum_i(s_i-2)_+,\qquad Q_0=a\sum_i(s_i-11)_+ .
\]
For the first, a digit in a jump through its first two places has zero
primitive discrepancy for the individual lane; all other collision
ratios are at most \(p\). For the second use the exact raw digits above.

For \(L=1\) use these immediate bounds. For \(L\ge2\) arrange the
height list \(s_L,\ldots,s_1\) in chronological order, writing it as
\(t_1,\ldots,t_L\). Put \(l=\lceil\log_p L\rceil\). Declare the
first \(l\) rows bad, and also any row \(r>l\) with a height exceeding
\(1+l/3\) among rows \(r-l,\ldots,r\). Write
\(U=\sum_{r\ \mathrm{bad}}t_r\).
For each other row and each \(1\le j\le t_r\) form the itinerary
\((t_{r-l},\ldots,t_{r-1};j)\). Let \(\mathcal I\) be the set of
**distinct** such itineraries (omit those with \(j\le2\) if desired).
Define
\[
 C=\sum_{(s'_1,\ldots,s'_l;j)\in\mathcal I}
       p^{(j-2)_++2\sum_{i=1}^l(s'_i-1)},\qquad
 R=\min(R_0,U\log p+C),\qquad
 Q=\min(Q_0,aU+e^{a(4l+1)}C).                                 \tag{3}
\]
One may omit \(j\le2\) because the corresponding primitive masses
are identically zero.

To prove the bounds with (3), at a good row and digit use its suffix
starting \(l\) rows earlier; write \(k=\sum_i s'_i+j\) for its relative
precision. The parameters \(x\) in this interval attached to a fixed
itinerary are distinct modulo \(p^k\), as their row numbers differ by
less than \(L\le p^l\) and \(k\ge l+1\).
The exact reverse transfer (equation (1) of *Power-sparse repetitions*)
therefore bounds the sum of the corresponding \(D_k^{(A)}(x)\) by
the itinerary summand in \(C\), and the same holds for \(B\).
This is a sum over actual suffixes, not an assertion that the fixed
ordinary start is Haar-typical.

For the first part of (2) the overlapping collision inequality gives
\(\log(T_d/T_{d-1})\le D_k^{(A)}(x)\) for the corresponding digit
\(d\) in the \(L\)-row block. Indeed, group the primitive frequencies
at depth \(d\) by their reductions modulo \(p^k\). The sum of squares
of the prefix factors over each such group is at most \(T_{d-k}\)
by orthogonality, and \(T_{d-k}\le T_{d-1}\). The omitted rows cost
at most \(U\log p\).

For the second part of (2) Fourier inversion and Cauchy--Schwarz give
suffix discrepancy at most
\(d'=\sqrt{D_k^{(A)}(x)D_k^{(B)}(x)}\), unaffected by the independent
spares. We have \(k\le 4l\): count multiples of each power of \(p\)
in \(l+1\) consecutive row numbers, with maximum excess height at most
\(l/3\). By (1), \(1-m_v\le e^{4al}d'\); by the preceding induction
target, \(-\log m_v\le e^a(1-m_v)\). Summing the actual discrepancies,
using \(d'\le (D_k^{(A)}+D_k^{(B)})/2\), proves (3). It is important
here not to charge a fixed error at each of the regular rows.

Finally \(U\ll_p L^{2/3}(1+\log L)^2\), by counting multiples of
\(p^{\lfloor l/3\rfloor+1}\) and allowing each to spoil \(l+1\) windows.
There are \(l^{O_p(1)}\) itineraries: the valuations in a window
are determined by its position modulo \(p^{1+\lfloor\log_p(l+1)\rfloor}\)
except for at most one larger valuation, whose position and value
give polynomially many extra possibilities, as does \(j\).
Among the completed rows the sum of excess heights is at most
\(l/(p-1)+b\), with \(b\) their maximum excess. At most one excess in
the whole window exceeds \(\log_p(l+1)\), so
\((j-2)_++2b\le 2l/3+O_p(\log(2l))\). Hence
\[
 C\le L^{2/3+2/(p-1)}(1+\log L)^{O_p(1)} .
\]
Since \(2/3+2/1008+4a/\log(1009)<0.669\), the claimed penalty
bounds follow.

## 3. Carry coupling across the entire upper layer

For the digit at absolute precision \(v=V_{z/p}+D+g\) normalize the
suffix to start at \(z\). Write \(\phi_A(u),\phi_B(u)\) for its two
fixed-lane transforms modulo \(p^K\). The terminal row disappears
upon reduction modulo \(p^D\). For every \(t\bmod p^g\),
\[
 \sum_{u\bmod p^K,\ u\equiv t\bmod p^g}|\phi_A(u)|^2
 \le T_D^{(A)}\le e^R.                                          \tag{4}
\]
Indeed expanding the squared transform with an independent copy,
the sum over the \(p^D\) lifts enforces equality of their residues
modulo \(p^D\); take absolute values. The same applies to lane \(B\).
For comparison, a uniform single-valued section of the lower residues
would give equality with 1 in the first bound. No such section is needed.

The remaining independent fair positions \(J\) give magnitude
\[
 P(u)=\prod_{m\in J}|\cos(\pi u b_m/p^K)|.
\]
All other independent factors have magnitude at most one. Applying
Cauchy--Schwarz **within each of the groups (4)**, the primitive
discrepancy of this whole suffix is at most
\[
 e^R \sum_{t\bmod p^g,\ p\nmid t}\ 
       \max_{u\equiv t\bmod p^g} P(u).
\]
Thus the following weaker, exact test may replace (T):
\[
 \sum_{t\bmod p^g,\ p\nmid t}\ 
       \max_{u\equiv t\bmod p^g} P(u)
 \ \le\ (1-e^{-a})e^{-R-Q-a(g-12)}.                                    \tag{M}
\]
The bound \(|\cos(\pi x)|\le e^{-2\|x\|^2}\) shows that (T)
implies (M). In (1) the \(L\) completed rows cost at most
\(Q(L)\), while the previous \(g-1\) terminal-row digits cost at
most \(a(g-12)\) because the first eleven are free. Thus (1)
gives \(m_v\ge e^{-a}\), closing the induction. The extra linear
term has no effect on the two quoted window sizes. The first eleven
digits of every row already hold unconditionally. Thus all residues
at all finite depths occur, and compactness gives the full binary tail.
Wilson's theorem applied to \(1!+(p-1)!\) gives the fixed starting
index \(1\); the zero cannot have finite support because all selected
ordinary factorials are positive.

## What remains

The small-phase examples in *Exact reverse transfer and small
primitive phases* show why a very short suffix cannot suffice.
The longer-window bound (T) or (M) is **not proved**. The saving in
this reduction is that the phase cost need only dominate a sublinear
lower-digit penalty, despite having to make the same binary choices
handle all previously crossed jumps. The [Davis collection on
#404](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/)
describes earlier fixed-start and typical-start partial results.

## Next route: fractional reuse without physically repeating any bit

There is a useful unconditional analytic variant of (4). Define
\[
 E(u)=\sum_{m\in J}\sin^2(\pi u b_m/p^K),\qquad
 W_\alpha(u)=\exp(-\alpha E(u)),\qquad \alpha\ge0 .
\]
The fair factor is bounded by \(W_{1/2}\), by
\(\sqrt{1-x}\le e^{-x/2}\). Each \(W_\alpha\) is itself the transform
of a probability: for one summand take the difference of two independent
Poisson variables of mean \(\alpha/4\), multiplied by \(b_m\), and
multiply the transforms. This is **only a Fourier majorant**, not an
extra random variable in the actual binary construction.

For a lane let \(T_D(\alpha)\) denote the collision factor of the lane
times this envelope, i.e. the sum of squared magnitudes of the product
of the two transforms at the lower depth \(D\), using the same underlying
positions. The grouping proof of (4) gives for \(0\le\lambda\le\alpha\)
\[
 \sum_{p\nmid u\bmod p^K}
        |\phi_A(u)W_\alpha(u)|^2
 \le p^g\exp\left(-2\lambda\min_{p\nmid u}E(u)\right)
             T_D(\alpha-\lambda).                             \tag{5}
\]
Indeed split off \(W_\lambda\) and apply (4) to the product remaining
in each group. This particular argument would not automatically work
with arbitrary fractional powers of the absolute cosine itself.
The same identity works with a longer terminal part, replacing \(g\)
by the full number of digits beyond the chosen cut.

**Proposed follow-up, not part of the proof above.** One can try
testing a jump of height \(s\) also at the next \(Cs\) rows, restricted
to horizons whose additional valuation is \(O_C(s)\). The preceding
window of \(s^A\) rows (fixed \(A>1\), large \(s\)) has individual
jumps of height at most \(1+A\log_p s\). Hence (5) could spend
\(\lambda(s)=s^{-\varepsilon}\) at the outer jump while leaving most
of a fixed exponent budget for the smaller nested jumps. On chains of
large heights decreasing from \(s\) to at most \(1+A\log_p s\)
these expenses have a bounded sum, tending to zero if the lower
cutoff tends to infinity. The intended benefit is to handle rows near
a previous large jump by that longer-horizon test, instead of paying
the entire exceptional-row cost \(U\) in (3). This suggests aiming
for an energy input nearer \(s^{1+2\varepsilon}\) in a much longer
window. To make that argument complete one would need a simultaneous
induction for weighted collisions and conditional masses, including
the boundary rows of each nested window, and most importantly a
proof of an arithmetic lower bound for the actual primitive phases.
Neither is asserted here. An independent direction is to estimate
(M) directly by counting the number of upper character classes that
admit any low-energy lift, rather than ruling out all such lifts.
