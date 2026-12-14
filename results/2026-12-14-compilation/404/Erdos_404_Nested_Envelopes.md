# Erdős #404: hierarchical Fourier budgets at a fixed integer start

**Conditional criterion, not a solution.** The point of this note is to
prove a genuinely smaller sufficient *arithmetic* input at a very long
window, without the previous power-size lower-level penalty. Neither
the new arithmetic input nor its failure is proved. We work with
distinct positive factorials and the single prime \(p=1009\).

Use the notation and raw law of *A sublinear primitive-phase criterion
at one fixed pair* (Erdos_404_Section_Spectrum.md), Sections 1 and 2,
including the two disjoint binary row laws \(A,B\), each uniform
through two digits at the row parameter \(-p\), and 960 spare bits
at reverse offsets outside \([0,23]\cup[64,88]\). At row height at
most two the spare bits are fair; at larger heights choose one uniform
word through eleven digits at \(-p\) on those positions, as verified by
verify_404_spare.cpp. A row ending at \(n\) means the factorial
positions \([n-p,n-1]\); its height is \(v_p(n)\). Put \(a=10^{-5}\).

## 1. The arithmetic input

Let \(g\ge12\), \(p^g\mid n\), \(n>0\), and put
\[
 L=g^{20},\qquad z=n-(L+1)p,\qquad
 D=L+v_p(L!),\qquad K=D+g+m,\qquad 0\le m\le 4g^2.
\]
Here \(L\le p^{g-2}\), since this holds at 12 and the ratio of the
right side to the left side increases. Thus \(z\ge p\). In the
\(L\) rows ending at \(n-Lp,\ldots,n-p\) let \(J\) consist of the fair
spares, and set
\[
 E(n,g,m)=\min_{p\nmid u}\sum_{i\in J}
      \sin^2\!\left(\pi\frac{u(i!/z!)}{p^K}\right).
\]
In fact \(v_p((n-1)!/z!)=D\); the heights of these rows from left to
right are \(t_i=1+v_p(L+1-i)\), \(1\le i\le L\).

Define a rank \(r(g)\) by \(r(g)=0\) for integers \(0\le g<12\),
and recursively
\[
 r(g)=1+r(1+\lfloor20\log_p g\rfloor)\qquad(g\ge12).
\]
The argument decreases strictly. The rank is nondecreasing, and
\(r(g)=O(1+\log^*g)\): beyond a fixed constant, applying the
argument map twice gives at most \(\log g\). Use
\[
 \lambda_g=\frac1{8r(g)(r(g)+1)},\qquad c_a=-\log(1-e^{-a}).
\]

**Theorem.** Define \(S(L)\) by the explicit finite formula in Section 2.
If for every \(g,n,m\) above we have
\[
 2\lambda_g E(n,g,m)
    \ \ge\ 2g\log p+2S(g^{20})+a g+c_a,                     \tag{H}
\]
then the normalized binary tail from \(p!\) covers every element of
\(\mathbb Z_p\). Consequently \(f(1,1009)=\infty\).

The right side after division by \(2\lambda_g\) is
\(O_p(g(1+\log^*g)^2)\). In particular this input asks for mean
energy only \(O_p(g^{-19}(1+\log^*g)^2)\) per spare position,
but for **all** unit characters and every indicated longer horizon.
The former criterion at this long a window had a penalty bound
\(O_p(g^{13.38})\), and tested only \(m=0\). The new longer-horizon
condition is a real extra assumption; the two criteria are not
asserted to imply one another. For each fixed \(g\) the test is finite:
the factorial ratios are integer polynomials in \(n\) and only
residue classes modulo \(p^K\) matter. The theorem needs all heights,
not just an asymptotic estimate with an unchecked initial range.

## 2. Explicit numerical penalty

For any \(L\ge1\) use the same height list \(t_i=1+v_p(L+1-i)\).
Put \(h=1+\lfloor\log_p L\rfloor\), \(l=\max(1,\lceil\log_p L\rceil)\),
\(I=\min(L,l+h^{20})\) and \(U=\sum_{i\le I}t_i\).
For every \(i>I\) and \(1\le j\le t_i\) form the itinerary
\[
 (s_1,\ldots,s_l;j)=(t_{i-l},\ldots,t_{i-1};j),
\]
and let \(\mathcal I\) be the set of **distinct** itineraries.
Write \(b=\max(s_1,\ldots,s_l,j)\) and
\(b_* = b\) if \(b\ge\max(12,\sqrt l)\), zero otherwise. Define
\[
 C(L)=\sum_{\mathcal I}
  p^{(j-2)_++2\sum_{i=1}^l(s_i-1)-2b_*},\qquad
 S(L)=\min\left\{\log p\sum_{i=1}^L(t_i-2)_+,\quad
                 U\log p+ e^{a(5l+5)}C(L)\right\}.                  \tag{1}
\]
All constants here are fixed; in particular \(S\) is not a recursively
postulated bound.

There are \(l^{O_p(1)}\) itineraries: the row numbers modulo the least
power of \(p\) exceeding \(l+1\) determine the ordinary valuations,
with at most one exceptional larger valuation, and all heights and
\(j\) are bounded by \(l+1\). For a completed list
\(\sum_{i=1}^l(s_i-1)\le l/(p-1)+\max_i(s_i-1)\) by counting
multiples. Among the completed heights and terminal \(j\) only one
can exceed \(1+\log_p(l+1)\). Therefore the exponent in each summand
is at most \(2l/(p-1)+O_p(\sqrt l+\log(2l))\), with the maximum
removed when \(b_*>0\). Also \(U\le(l+h^{20})h\). Thus
\[
 S(L)\ll_p L^{0.003},
 \qquad 2/(p-1)+5a/\log p<0.003.                              \tag{2}
\]

## 3. Majorants and a local induction

For a consecutive block starting at a row boundary \(x\), take all
coefficients normalized by \(x!\). Write \(\phi\) for the Fourier
transform of either fixed lane alone. At precision \(d\) multiply it by
\[
 W_\alpha(u)=\exp\left(-\alpha
    \sum_{i\ \mathrm{fair\ spare}}\sin^2(\pi u(i!/x!)/p^d)\right).
\]
For \(\alpha\ge0\) this is itself a probability transform: one position
uses a difference of independent Poisson variables of mean \(\alpha/4\).
This is an analytic majorant, **not** a physical repetition of a bit.
The raw binary transform is bounded in magnitude by the product of
the two lane transforms each times \(W_{1/4}\), since
\(|\cos\theta|\le e^{-\sin^2\theta/2}\). Independent row factors can be
split at any row boundary, including for these envelope laws.

For a lane with envelope let \(T_d(\alpha)\) be the sum of squared
transform magnitudes over all characters at precision \(d\). It is
nondecreasing in \(d\), starts at 1, and increases by exactly the sum
over primitive characters. For a cut at lower depth \(w<d\), holding
the reduction of the frequency modulo \(p^{d-w}\) fixed, the sum of
squares of the prefix transform over the \(p^w\) lifts is at most
\(T_w(\alpha)\). This is orthogonality after expanding the square
with an independent copy: it imposes equality of their prefix residues
modulo \(p^w\), leaving factors of modulus one. Hence
\[
 \frac{T_d(\alpha)}{T_{d-1}(\alpha)}-1
 \le \sum_{p\nmid u\bmod p^{d-w}}
       |\phi_{\rm suffix}(u)W_{\alpha,\rm suffix}(u)|^2.           \tag{3}
\]
A change of normalization at the cut permutes frequencies by a unit.

For the full raw law starting at \(p!\), let \(m_v\) be the minimum
ratio of successive normalized masses at absolute normalized precision
\(v\) as in Section 1 of *Section Spectrum*. When all previous masses
are positive, for any such suffix cut the elementary conditional bound
is
\[
 1-m_v\le d_{\rm suffix}\prod_{w<i<v}m_i^{-1},                  \tag{4}
\]
where \(d_{\rm suffix}\) is an upper bound for the sum of absolute
primitive Fourier magnitudes of the normalized suffix at depth \(v-w\).
Indeed the absolute change in normalized mass is at most the normalized
mass at the cut times this discrepancy by conditioning on the earlier
prefix. Cauchy--Schwarz bounds the discrepancy by the geometric mean
of the two primitive sums in (3) at \(\alpha=1/4\).

Consider any regular block of \(L\) rows with the height list in
Section 2, all ending before the current digit if (4) is used. Put
\[
 \eta(L)=\sum_{k=1}^{r(h)}\frac1{8k(k+1)}<1/8.
\]
We prove, by induction on \(L\), assuming (H) only for
\(12\le b\le h\),
\[
 \log T_{\sum t_i}(\alpha)\le S(L)\quad(\alpha\ge\eta(L)),\qquad
 \sum_{v\ \mathrm{in\ block}}-\log m_v\le S(L).                 \tag{5}
\]
The second inequality assumes \(m_v\ge e^{-a}\) has already been
proved through that block. The first is local to the block and has no
such assumption. The first alternative in (1) is immediate: the first
two digits per row are uniform, every other lane collision ratio is
at most \(p\), and the raw losses cost at most \(a\) per digit.

For the second alternative, pay \(U\log p\) for the initial \(I\)
rows. For each remaining digit use the suffix of \(l\) completed rows
and terminal digit \(j\) of Section 2. Write \(k=\sum s_i+j\), let
\(x\) be this suffix start, and let \(D_k^{(A)}(x)\) denote the
primitive sum of squares of the **unweighted** lane transform
at that precision; similarly for \(B\). We claim the bound
\[
 \log(T_d/T_{d-1})\le p^{-2b_*}D_k^{(A)}(x),\qquad
 -\log m_v\le e^{a(5l+5)}p^{-2b_*}
               (D_k^{(A)}(x)+D_k^{(B)}(x))/2.                    \tag{6}
\]
Here \(d\) denotes the digit relative to the start of the regular
block, and \(v\) the same digit relative to \(p!\).

If \(b_*=0\), (3), (4) with the suffix above and the induction
assumption on the raw masses give (6), since
\(k\le 5l+4\) by the same count of multiples, and
\(-\log m_v\le e^a(1-m_v)\). Suppose now that \(b_*=b>0\).
There is a unique designated maximum since \(b>1+\log_p(l+1)\).
Take the row of that maximum, ending at \(n\), and the \(b^{20}\)
completed rows immediately before it. They lie inside the block by
the choice of \(I\). They form a regular block on their own because
\(p^b\mid n\), \(b^{20}\le p^{b-2}\). If the designated row is
terminal, its tested digit is \(j=b\) and take \(m=0\). Otherwise
its height is exactly \(b\) and the remaining number of digits
after that row is \(m\le 4b^2\): apply the count of multiples to
the remaining at most \(l\le b^2\) rows, each tested height at most
\(b\). Thus the actual primitive phases at these spare positions
have energy at least \(E(n,b,m)\).

Extend the cut to include those \(b^{20}\) preceding rows if needed.
Call the newly included part the extra prefix. If nonempty it is an
initial segment of that regular \(b^{20}\)-row block. It costs at most
\(S(b^{20})\) for either quantity in (5), by monotonicity and the
induction hypothesis, since \(b^{20}\le h^{20}<L\).
For the envelope claim we may spend \(\lambda_b\) on this extended
suffix and still have
\(\alpha-\lambda_b\ge\eta(b^{20})\), because
\(r(1+\lfloor20\log_p b\rfloor)=r(b)-1\) and \(b\le h\).
Split off \(W_{\lambda_b}\) before summing, and group the remaining
frequencies by their reduction to the original suffix. The extra
prefix then costs at most \(\exp S(b^{20})\) by the prefix
orthogonality argument. Dropping all remaining suffix envelope
factors, the resulting primitive bound for (3) is
\[
 \exp\!\big(S(b^{20})-2\lambda_b E(n,b,m)\big) D_k^{(A)}(x).
\]
It holds for the other lane too. For (4) one more factor at most
\(\exp S(b^{20})\) accounts for the raw losses of this extra prefix.
Now (H) gives (6) in both cases.

For each fixed itinerary the \(x\)'s in this block are distinct modulo
\(p^k\) since \(k\ge l+1\), the ordinal differences are smaller than
\(L\le p^l\), and consecutive row starts differ by \(p\).
The exact reverse estimate of *Exact reverse transfer and small
primitive phases*, Section 1, with two-digit uniformity gives
\[
 \sum_x D_k^{(A)}(x)\le p^{(j-2)_++2\sum_i(s_i-1)}.
\]
It is a sum over those distinct parameters, not a bound on a typical
start. The same holds for the other lane. Summing (6) proves (5).

## 4. Closing the conditional induction

The first eleven digits of each row, or its whole height if smaller,
have zero primitive discrepancy under the raw law. Suppose that the
current digit is the \(g\)-th of a row ending at \(n\), with \(g\ge12\),
and every earlier \(m_v\) is at least \(e^{-a}\).
Take the suffix of its \(g^{20}\) preceding rows and the current row,
and apply (4). Split off \(W_{\lambda_g}\) in each lane at exponent
\(1/4\), with \(1/4-\lambda_g\ge\eta(g^{20})\). Grouping by the
\(p^g\) upper characters as in the extra-prefix argument, each primitive
sum of squares is bounded by
\[
 p^g\exp\big(S(g^{20})-2\lambda_g E(n,g,0)\big).
\]
The previous raw losses are at most \(S(g^{20})+a(g-1)\), by (5) and
the digit induction. Consequently
\[
 1-m_v\le p^g\exp(2S(g^{20})+a(g-1)-2\lambda_g E(n,g,0))
          \le 1-e^{-a}.
\]
This proves the induction. All residues occur at every depth; compactness
gives coverage in \(\mathbb Z_p\). By Wilson,
\(1!+(p-1)!\equiv0\bmod p\), so the normalized tail from \(p!\)
can supply the negative of this prefix after division by \(p!\).
Positive summands prevent finite support.

**Remaining gap.** No lower bound of the required size for the actual
\(E(n,g,m)\) is known here. A counterexample to (H) alone would only
refute this sufficient route. The argument and the two finite alphabet
checks do not give a fixed-start solution by themselves.
