# Fixed integer starts: consequences of the high-moment transfer for Erdős #404

**Partial theorems.** Use the notation of *A high-moment transfer past
the one-third exponent*. Take \(p=1009,\ \beta=0.369\), or any sufficiently
large fixed prime \(p,\ \beta=0.374\). Write \(\gamma=1-\beta\).

* The normalized binary sums of factorials beginning at any prescribed
  positive integer \(a\), after division by \(a!\), occupy at least
  \(p^{k-O_{p,a}(k^\gamma)}\) classes modulo \(p^k\). This is a bound
  on how many targets occur, not on whether the target zero occurs.
* In the version permitting repetitions, the whole normalized tail
  from \(p!\) covers \(\mathbb Z_p\) with deterministic nonnegative
  integer coefficient caps \(B_m\) satisfying
  \[
    B_m\ll_p\log(2m),\qquad
    \sum_{p\le m\le X}(B_m-1)\ll_p X^\gamma .
  \]
  Thus a zero beginning at \(1!\) exists **with this repetition budget**
  by taking \(1!+(p-1)!\) first and applying Wilson's theorem.

## Marking troublesome rows

Number rows \(r=1,2,\ldots\), the factorial indices in row \(r\) running
from \(rp\) to \((r+1)p-1\). Put \(V_r=v_p((rp)!/p!)\) and
\(s_r=V_{r+1}-V_r=v_p((r+1)p)\). Use the raw three-lane laws and
the primitive discrepancy sum \(d_k\) of the companion note. For
\(0\le t<r\) put
\[
 d(r,t)=\max_{1\le j\le s_r}d_{V_r-V_{r-t}+j}((r-t)p).
\]
Take \(a_0=10^{-5}\). Define charges in order by
\[
 E_r=s_r\min_{0\le t<r}\left(d(r,t)
      \exp\!\left(2\sum_{i=r-t}^{r-1}\omega_i\right)\right),
 \qquad \omega_r=\min(a_0,2E_r).
\]
Mark row \(r\) when \(2E_r\ge a_0\). We claim that uniformly in every
interval of \(X\) consecutive positive row numbers,
\[
 \#\{r\text{ marked in the interval}\}\ll_p X^{\gamma-\delta}
 \tag{A}
\]
for some \(\delta>0\).

First obtain a deliberately weaker bound
\(\sum\omega_r\ll_p X^{0.669}\) on every such interval. Put
\(L=\lceil\log_p X\rceil+1\). Pay \(a_0\) per row for \(r\le L\)
or when one of \(s_{r-L},\ldots,s_r\) exceeds \(1+L/3\).
This costs \(O_p(X^{2/3}(1+\log X))\) by counting multiples.
For the remaining rows use \(t=L\) in the minimum; the exponential
factor is at most \(e^{2a_0 L}\). There are \(L^{O_p(1)}\) itineraries
of completed heights and terminal digit, by the reasoning of Section 3
of the companion note. On each, the parameters \((r-L)p\) are distinct
modulo the tested precision, since it is at least \(L+1\). Inequality (2)
of that note and Cauchy--Schwarz bound the sum of the discrepancies by
\(p^{2L/(p-1)+2L/3+O_p(\log L)}\) per itinerary. Indeed
\(\sum_{i=r-L}^{r-1}(s_i-1)\le L/(p-1)+\max_{r-L\le i<r}(s_i-1)\),
and at most one height including the terminal one exceeds
\(1+\log_p(L+1)\). The outside factor \(s_r\) is \(O(L)\). Thus the
coarse bound follows from
\(2/3+2/(p-1)+2a_0/\log p<0.669\).

Now use the high-moment bad-row estimate (5) of that note on the same
interval with \(r>2L\), taking terminal parameters \(y=rp\), distinct
modulo \(p^L\). At each good row the witnessing \(t\in\{L,2L\}\)
satisfies
\[
 E_r\le O(L)\exp(-L^{0.670}+O_p(L^{0.669}))<a_0/2
\]
for all sufficiently large \(X\), by the coarse estimate on the
preceding \(t\) rows. Such a row is never marked. The count (5) plus
\(2L\) gives (A). Crucially, it is the count of marks that is improved,
not the total charge bound.

## Coverage with corrections

Independently of the raw laws, at each marked row allow one correction
variable \(Y_r\) supported on \(p^{w_r}\mathbb Z_p\) for some row
boundary \(w_r=V_i\le V_r\), with law uniform on the multiples of
\(p^{w_r}\) modulo \(p^{V_{r+1}}\). Attach the variable to that row
\(i\). Assume only finitely many are attached at or before each row.
Take the law of the sum of the raw normalized factorial tail and all
correction variables, and define \(F_v,m_v\) by Section 4 of the
companion note. At each digit in row \(r\) we claim
\[
 m_v=1\ \text{if marked},\qquad
 m_v\ge1-\omega_r/s_r\ \text{otherwise}.
\]
At a marked row uniformity follows by convolution with \(Y_r\).
For an unmarked row, use a minimizing \(t\), cutting at \(V_{r-t}\).
Variables attached before this cut are part of the prefix; variables
attached from the cut onward are independent of that prefix and divisible
by the cut power, so they can only decrease the suffix discrepancy.
Apply (8) of the companion proof. The product of inverse earlier ratios
in that estimate costs at most
\(\exp(2\sum_{i=r-t}^{r-1}\omega_i+2a_0)\) by induction and
\(-\log(1-u)\le2u\) for \(0\le u\le a_0\). Therefore
\(1-m_v\le e^{2a_0}E_r/s_r\le\omega_r/s_r\), proving the claim.
All targets occur at all precisions, and therefore in the full p-adic
sum by compactness.

For a pure count of binary targets, take \(Y_r\) uniform on
\(p^{V_r}\{0,\ldots,p^{s_r}-1\}\). Only \(r\le k\) can affect precision
\(k\) because \(V_r\ge r-1\). The correction sum has at most
\(p^{O_p(k^\gamma)}\) possible residues there by (A) and
\(s_r=O_p(\log(2r))\). Hence the raw binary support occupies at least
\(p^{k-O_p(k^\gamma)}\) residues. For any fixed positive first index
\(a\), choose a fixed row start \(rp>a\). Removing all earlier rows
shrinks the number of attainable classes by at most a fixed factor,
since there are only finitely many earlier words. Normalize this
remaining tail by \(a!\) instead of \(p!\); this shifts the precision
by a fixed amount and does not affect the bound. Adding the mandatory
term \(1=a!/a!\) simply translates these classes.

For actual repeated factorials take the closed-window correction of
*Recursively recycling the lower digits of one correction*. Its endpoint
is \(n=(r+1)p\); its first index \(n-1-L_{s_r}\) has valuation after
normalization equal to the \(V_i\) of its containing row. That note's
correction lemma supplies exactly the uniformity used here and a cap
\(O_p(\log(2m))\) at index \(m\) including overlaps. A single mark costs
\(O_p(s_r^2)\) extra copies, and only endpoints up to
\(X+O_p(\log(2X))\) contribute through index \(X\). Applying (A) absorbs
the logarithmic factors into the slack \(\delta\). This proves the
claimed cap bound without turning the corrections into binary choices.

