# Erdős #404: a high-moment transfer past the one-third exponent

**Partial theorem.** Fix a prime \(p\) and exponent \(\beta\) as follows:
* \(p=1009\), \(\beta=0.369\);
* any sufficiently large fixed prime \(p\), \(\beta=0.374\).

For positive integer \(x\), let
\(g_p(x)\) be the supremum of the \(p\)-adic valuations of finite sums
of distinct factorials starting at \(x!\), minus \(v_p(x!)\).
Write \(b_p\) for the Haar measure of the parameters \(x\in\mathbb Z_p\)
where \(\sum e_i P_i(x)=0\) for a binary sequence starting with
\(e_0=1\), with \(P_i(x)=\prod_{j=1}^i(x+j)\) and \(P_0=1\).

Then uniformly for every length-\(X\) arithmetic progression of positive
integers with step prime to \(p\),
\[
 \frac1X\#\{x\text{ in the progression}:g_p(x)\ge
          \lfloor X^\beta\rfloor\}\longrightarrow b_p.              \tag{1}
\]
This is the same full limiting proportion as in the previous polynomial
depth proof, but with an exponent **above** \(1/3\). The argument still
does not single out a fixed integer at unbounded binary precision.
It builds on the [Davis collection's tail method](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/tail-estimate/)
and earlier calculations on exact reverse transfer and growing blocks.
The proof below gives all the estimates it uses. The key change is to count a
single large spare Fourier coefficient, rather than to use a second
moment of all three lanes together.

## 1. Fixed row laws

Use row parameters \(x\in p\mathbb Z_p\). A row comprises indices
\(0,\ldots,p-1\) at its own start \(x\), and its height is
\(s=v_p(x+p)\). The next row starts at \(x+p\); multiply its normalized
contribution by \(P_p(x)\), of valuation \(s\). Reverse offsets in a
row refer to \(j=p-1-i\).

Take three independent binary laws on disjoint positions, with fresh
independent choices at each row. For sufficiently large primes, take
three disjoint sets of reverse offsets, each of size \(o(p)\), such that
the subset sums of \((-1)^j/j!\) for the offsets from each set cover
all classes modulo \(p^2\). To construct them, apply the [Davis collection's consecutive-products theorem](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/hankel/) to modulus \(p^2\) in three disjoint consecutive strips of length \(p^{o(1)}\), all within \(0\le j\le p-1\). Traverse each strip in decreasing \(j\): the ratio of successive weights is \(-j\), rising by one on each step, and all weights are units. Each of
the lanes A, B, C uses one such set; C uses all the remaining offsets
as independent fair bits. Let \(f\) be the number of these fair
positions per row. For the explicit prime \(p=1009\) use:
* A and B use offsets \([0,23]\) and \([64,88]\), respectively.
* C uses \([89,112]\) and the remaining 936 offsets, all of the latter
  independently fair.

In each of the three designated sets alone choose uniformly one word
per residue of the row sum modulo \(p^2\) at parameter \(-p\).
These words exist by the exact test below, since the weights at that
parameter are a common unit times \((-1)^j/j!\). The entire law C
remains uniform there.

~~~python
import math
p=1009
assert all(p%d for d in range(2,math.isqrt(p)+1))
q=p*p; mask=(1<<q)-1
for lo,hi in [(0,23),(64,88),(89,112)]:
    S=1
    for j in range(lo,hi+1):
        u=(-1)**j*pow(math.factorial(j),-1,q)%q
        S |= ((S<<u)&mask)|(S>>(q-u))
    assert S==mask
~~~

For lane \(i\), write \(\phi_{i,k}(x,u)\) for the normalized Fourier
transform of its total sum modulo \(p^k\), evaluated at character
\(u\); thus it is the expectation of \(e^{2\pi i u Z/p^k}\), interpreted
via residues. Define
\[
 D_{i,k}(x)=\sum_{p\nmid u\bmod p^k}|\phi_{i,k}(x,u)|^2,
 \qquad T_{i,k}=1+\sum_{d=1}^k D_{i,d},
 \qquad
 d_k(x)=\sum_{p\nmid u\bmod p^k}
              |\phi_{A,k}\phi_{B,k}\phi_{C,k}|.
\]
All the transforms in a product are at the same \((x,u)\).
The last sum bounds the one-digit change in normalized mass in
sup norm by Fourier inversion.

Here are two estimates used repeatedly. For a fixed itinerary of
completed heights \(s_1,\ldots,s_t\) and terminal digit \(j\ge1\)
(the terminal height need only be at least \(j\)), put
\(k=\sum s_i+j\). Over any subset of **distinct** starting parameters
modulo \(p^k\) of this itinerary,
\[
 \sum_x D_{i,k}(x)
   \le p^{(j-2)_++2\sum_{i=1}^t(s_i-1)}.                         \tag{2}
\]
Here is the exact reverse calculation. At the terminal row, the
parameter is prescribed modulo \(p^j\) as \(-p\), and the sum of
squares is at most \(p^{(j-2)_+}\) by orthogonality and uniformity
at the first \(\min(2,j)\) digits. For a completed row of height \(s\)
and downstream precision \(m\ge1\), fix the downstream parameter
\(y_0\bmod p^m\) and primitive character \(u\bmod p^m\). Sum over
\(x,t\bmod p^{m+s}\) with \(t\) a unit, \(y=x+p\equiv y_0\bmod p^m\),
\(v_p(y)=s\), \(tP_p(x)\equiv p^su\bmod p^{m+s}\). The unit
\(\lambda=tP_{p-1}(x)\) determines \(y=p^su/\lambda\bmod p^{m+s}\)
and hence both inputs. Possible units lie in a single class modulo
\(p^a\) with \(a=(m-s)_+\). Writing
\(C_j(Y)=\prod_{i=1}^j(Y-i)^{-1}\) for \(0\le j<p\), we have
\[
 tP_{p-1-j}(x)=\lambda C_j(y)
 =\lambda C_j(0)+\text{constant}\pmod {p^{m+s}} .
\]
Indeed Taylor coefficients are integral at \(p\); degree one is
constant and degree \(r\ge2\) becomes a constant times
\(p^{rs}\lambda^{1-r}\), invariant since \(2s+a\ge m+s\).
For \(\lambda=\lambda_*+p^az\) a word contributes a fixed phase
times a linear character at precision \(b=m+s-a=\min(2s,m+s)\)
of \(z\) times its sum with weights \(C_j(0)\). Extend this expression
to all \(z\bmod p^b\) when summing squared magnitudes. Orthogonality
bounds the sum by \(p^b\) times the collision probability of these
word sums modulo \(p^b\), hence by \(p^{(b-2)_+}\le p^{2s-2}\).
The independent downstream factor is constant in each such sum,
because \(P_{p+i}(x)=P_p(x)P_i(y)\). Iterating proves (2). The same
upper bounds hold with powers \(2q\ge2\) in place of squares because
all magnitudes are at most one.

For a cut at complete rows with valuation \(w<k\), the ratio
\(T_{i,k}/T_{i,k-1}\) is at most \(1+D_{i,k-w}(y)\), with \(y\)
the new start. Indeed, group the primitive characters by their
reduction modulo \(p^{k-w}\). The prefix sum of squares on each group
is at most \(T_{i,w}\) by orthogonality, since it forces two copies
to agree modulo \(p^w\). Now \(T_{i,w}\le T_{i,k-1}\).
Also the ratio is at most \(p\), by the collision interpretation
\(T_{i,k}=p^k\sum_b\Pr(Z=b\bmod p^k)^2\).

## 2. A high-moment bound at one completed large jump

Let \(L\to\infty\), \(q=\lfloor L^{0.329}\rfloor\), and consider a
completed jump of height \(s\) with
\(\sqrt L\le s\le cL\). Here \(c=0.3696\) at \(p=1009\), and \(c=0.3741\) in the
sufficiently-large-prime case. Write \(m\ge1\) for the precision
remaining after that jump. Put
\[
 H=\min(2s,m+s),\quad
 J=p\left\lfloor\frac{0.999H}{p\log_p L}\right\rfloor,\quad
 d=v_p((J-1)!),\quad b=\lfloor\log_p J\rfloor .
\]
Use the block of \(J/p\) complete rows ending at this jump.
Uniformly over every downstream parameter and primitive character,
the reverse sum of the \(2q\)-th powers of its C transform is at most
\[
          p^{(1-\rho)H+o(L)},\qquad
          \rho=\frac{0.999\cdot0.329\cdot f}{2p}.          \tag{3}
\]
The high moment is used only to estimate a Fourier sum. No repeated
factorials are used in the actual construction.

Here are details of the reverse calculation. Let \(x\) be the block
start, \(y=x+J\), \(k=m+s+d\). Fix \(y_0\bmod p^m\) and a unit
\(u\bmod p^m\). The predecessors are \(x,t\bmod p^k\) with \(t\) a
unit, \(y\equiv y_0\bmod p^m\), \(v_p(y)=s\) and
\(tP_J(x)\equiv p^{s+d}u\bmod p^k\). Since \(b<s\),
\(v_p(P_{J-1}(x))=d\). Lift both variables freely to modulus
\(p^{k+b}\), multiplying the sum by \(p^{2b}\). Using the integer
representative of \(y\) modulo that modulus define
\[
 \lambda=t\prod_{i=1}^{J-1}(y-i)/p^d,\qquad w=\lambda y
                    \pmod {p^{k+b}} .
\]
This change is injective, since \(\lambda\) is a unit and \(w\)
recovers \(y\) given \(\lambda\). There are at most \(p^{d+b}\)
choices for \(w\), from \(w\equiv p^su\bmod p^{m+s}\). At each
\(w\) the admissible \(\lambda\)'s lie in a single class modulo
\(p^{a_0}\), \(a_0=(m-s)_+\), by \(w/\lambda\equiv y_0\bmod p^m\).

At global reverse offset \(0\le j<J\), the phase numerator is
\[
 tP_{J-1-j}(x)=p^d\lambda\prod_{i=1}^j(y-i)^{-1}
   = A_j\lambda + B_j w +\sum_{r\ge2} C_{jr}w^r\lambda^{1-r}
                 \pmod {p^k},\qquad A_j=(-1)^j p^d/j! .
\]
The coefficient at order \(r\) has valuation at least
\(d-v_p(j!)-rb\ge-rb\). Since \(s>b\) this expansion converges,
and changing \(w\) by a multiple of \(p^{k+b}\) leaves it unchanged
modulo \(p^k\). Within each class of \(\lambda\bmod p^a\) for
\(a=\max(0,k-2s+2b)\ge a_0\), the nonlinear terms are constant
because \(a+r(s-b)\ge k\) for \(r\ge2\).

For \(\lambda=\lambda_*+p^a v\), the transform to the power \(q\)
is consequently the transform of a sum of \(q\) independent copies
of a C block, with a fixed unit complex phase for each word tuple,
and a varying linear character of the sum of its \(A_j\)-weights
at precision \(k-a\ge H-2b\). Enlarge the nonnegative squared sum
to all \(v\bmod p^{k+b-a}\) using this linear formula.
Orthogonality bounds it by \(p^{k+b-a}\) times the maximum atom
of the weighted sum.

For the atom bound, condition on everything except fair positions with
global offsets \(j>q\); at least \(M=fJ/p-q-1\) such positions
remain. Their multiplicities in the \(q\) copies are independent
\(\mathrm{Binomial}(q,1/2)\), with each atom at most \(O(q^{-1/2})\).
These multiplicity vectors give distinct sums modulo \(p^{k-a}\).
Indeed multiply all weights by the unit \((J-1)!/p^d\).
In a nonzero difference the first nonzero offset \(j>q\) dominates
all the later terms, since
\(q\sum_{i>j}j!/i!\le q/j<1\). The total absolute difference is
below \(3q(J-1)!<p^{H-2b}\) for large \(L\), since
\(\log_p((J-1)!)\le J\log_p L\le0.999H\) and
\(H\ge\sqrt L\). The atom bound is thus
\((O(q^{-1/2}))^M\).

There are at most \(p^{a-a_0}\) classes to sum for each \(w\).
Undoing the \(p^{2b}\) lift multiplicity, the bound is
\[
 p^{d+b+a-a_0+k+b-a-2b}(O(q^{-1/2}))^M
       =p^{H+2d}(O(q^{-1/2}))^M.
\]
Since \(d=O_p(L/\log L)\) and \(M\log_p q/2=\rho H+o(L)\),
this proves (3).

## 3. Uniform count of problematic terminal rows

Take any list of terminal row parameters \(y\in p\mathbb Z_p\)
distinct modulo \(p^L\) (one lift per class or fewer), and put
\(B= cL\). Call \(y\) bad if some row among the previous \(2L\)
or the terminal one has height above \(B\), including infinity, or
if no choice \(t\in\{L,2L\}\) supplies
\[
 d_k(y-tp)\le e^{-L^{0.670}}
 \quad\text{for all terminal digits }1\le j\le v_p(y+p),
 \quad k=\sum_{i=1}^{t}v_p(y-(i-1)p)+j.                           \tag{4}
\]
We claim that the number bad is at most
\[
                  p^{(1-\beta)L-\Omega(L)}.                            \tag{5}
\]

Indeed the rows exceeding this cutoff cost at most
\((2L+1)p^{L-\lfloor B\rfloor}\), by divisibility. For the remaining
rows there are only \(L^{O_p(1)}\) itineraries, since the residue of
the row number modulo the least power of \(p\) above \(2L+1\)
determines all heights except possibly one, and the latter is at
most \(B\). Each itinerary has at most one height at least
\(\sqrt L\) for large \(L\).

If there is no completed height at least \(\sqrt L\) in the last
\(L\) completed rows, take \(t=L\). By (2), Cauchy--Schwarz in
the frequencies and then in the sampled parameters, the sum of
\(d_k\) for this itinerary is bounded by
\(p^{B+2L/(p-1)+O(\sqrt L)}\). Here
\(\sum(s_i-1)\le L/(p-1)+\max_i(s_i-1)\) by counting multiples.
The parameters are distinct modulo \(p^k\) since \(k\ge L+1\).
Markov's inequality gives (5) for this case.

Otherwise take \(t=2L\) so that the completed large jump of height
\(s\ge\sqrt L\) has at least \(L\) previous rows available.
All other heights in these \(2L+1\) rows are at most
\(1+\log_p(2L+1)\). We first check
\[
   T_{i,k}(y-2Lp)\le\exp(L^{0.6695})\qquad(i=A,B)                \tag{6}
\]
apart from at most \(p^{B+4L/(p-1)+o(L)}\) samples per itinerary.

To see this, a block of at most \(2L+1\) rows whose heights are
at most \(1+\log_p(2L+1)\) contributes
\(O_p(L^{0.669})\) to the sum of the logarithms of successive
collision ratios, even with arbitrary earlier prefix. For clarity,
take \(l=\lceil\log_p(2L+1)\rceil\), paying \(\log p\) per digit
for its first \(l\) rows or any whose last \(l+1\) rows contain
a height above \(1+l/3\). These rows together have
\(O_p(L^{2/3}(1+\log L)^2)\) digits by counting multiples. For
the rest, use the local ratio inequality of Section 1 with \(l\)
completed rows. Parameters of any fixed itinerary are distinct
modulo \(p^{l+1}\), and (2) pays at most
\(p^{2l/(p-1)+2l/3+O_p(\log(2l))}\), since only one height in a
short window exceeds \(1+\log_p(l+1)\). There are \(l^{O_p(1)}\)
itineraries. The stated bound follows since
\(2/3+2/(p-1)<0.669\).

Use this on either side of the large completed jump. For the digits
of the large jump itself use the whole prefix from \(y-2Lp\).
It has at least \(L\) completed rows before this jump, so every
tested precision is above \(L\), and (2) sums the primitive squares
over distinct parameters with total at most
\(p^{B+4L/(p-1)+O_p(\log L)}\), including the sum over those digits.
Discard the samples where this inner sum exceeds 1, for either
lane. Since the logarithmic collision ratios cost no more than
these primitive squares, this proves (6).

If (4) fails for one of these surviving samples at a digit, (6) and
Cauchy--Schwarz force at least one primitive frequency with
\[
          |\phi_{C,k}(y-2Lp,u)|\ge e^{-2L^{0.670}}.
\]
Its \(2q\)-th power is at least \(\exp(-4L^{0.999})=p^{-o(L)}\).
Sum these powers over the whole itinerary. Use (3) on the block
ending at the large jump, which fits in the available preceding rows,
and (2)'s individual predecessor estimates elsewhere. Excluding the
large jump the sum of the excess heights is at most
\(2L/(p-1)+O_p(\log L)\). The terminal tested digit is logarithmic.
Thus the number of such samples is at most
\[
 p^{(1-\rho)\,2B+4L/(p-1)+o(L)}.
\]
The coefficient is strictly below \(1-\beta\). At \(p=1009\) it is
\[
 2(0.3696)(1-0.999\cdot0.329\cdot936/(2\cdot1009))
     +4/1008 < 0.63049 < 0.631.
\]
For sufficiently large primes, \(f/p\to1\), and the limiting coefficient
is \(2(0.3741)(1-0.999\cdot0.329/2)=0.6252441789\ldots<0.626\).
This proves (5), including the polynomial number of itineraries and
terminal digits. It is important that (5) counts bad rows, not a
sum of the discrepancies over all good rows.

## 4. Conditional summation and transfer to integer starts

Let \(N_L=\lfloor p^{\beta L}\rfloor\) and
\(W_L(x)=\sum_{k\le L}(D_{A,k}(x)+D_{B,k}(x))\).
For any list of starts \(x\in p\mathbb Z_p\) distinct modulo \(p^L\),
all but \(p^{L-\Omega(L)}\) satisfy
\[
 W_L(x)\le1/2\quad\Longrightarrow\quad
 \text{the binary tail at }x\text{ covers every class modulo }p^{N_L}.
                                                                    \tag{7}
\]
For each relative terminal offset \(i\) from \(2L\) through \(N_L\),
apply (5) to the distinct translates \(y=x+ip\). The union bound
costs at most \((N_L+1)p^{(1-\beta)L-\Omega(L)}=p^{L-\Omega(L)}\).
Thus every later terminal row has an available local suffix (4).
For the first \(2L\) rows discard samples with any height above \(L/4\);
this costs \(p^{3L/4+O_p(\log L)}\). At any digit \(k>L\)
in these first rows the whole prefix has distinct parameters at
that precision. Apply (2) to it. The unique possible large jump
costs at most \(L/2\) in the exponent, all other heights at most
\(4L/(p-1)+O_p(\log L)\). By summing the polynomially many
itineraries and digits and using Markov, outside a further
\(p^{(1/2+4/(p-1))L+o(L)}\) samples the sum of
\(D_{A,k}+D_{B,k}\) for these early digits above \(L\) is at most
\(1/4\).

For every remaining start satisfying the premise, use the raw
three-lane binary measure. Write \(F_v(b)=p^v\Pr(Z=b\bmod p^v)\)
and \(m_v=\min_b F_v(b)/F_{v-1}(b)\), where \(F_0=1\).
The total primitive discrepancy for the first \(2L\) rows is at most
\(3/8\) by Cauchy--Schwarz and the early bounds. Throughout these
rows \(F_v\ge5/8\) and
\(\sum(1-m_v)\le(3/8)/(5/8)=3/5\), so the product of all these
\(m_v\)'s is at least \(2/5\).

For later digits, at any complete-row cut of valuation \(w<v\),
conditioning on the prefix and applying Fourier inversion to the
suffix gives
\[
 1-m_v\le d_{v-w}(y_{\rm cut})\prod_{w<i<v}m_i^{-1}.              \tag{8}
\]
Indeed the absolute change in normalized mass is at most
\(F_w(b)d_{v-w}\) for a given target \(b\), and the previous
normalized mass is bounded below by \(F_w(b)\) times the product.
Inductively take \(m_v\ge1-4e^{-L^{0.670}}\) in all later rows.
For the suffix of (4) there are at most \(5L\) digits for large
\(L\), by the height cutoff and counting multiples. The product
in (8) therefore costs at most
\((5/2)(1-4e^{-L^{0.670}})^{-5L}<4\), proving the induction.
No summation of \(e^{-L^{0.670}}\) over exponentially many rows
is needed. Every residue has positive mass, proving (7).

Finally, the set \(G=\{x\in p\mathbb Z_p:W_\infty(x)\le1/2\}\)
has positive Haar measure. Under conditional Haar probability on
\(p\mathbb Z_p\) discard starts with a row of height above 2 in the
first 31 rows, of probability at most \(31/p^2\). Otherwise every
primitive term through precision 31 vanishes by terminal uniformity.
For each \(k\ge32\), discard the event of a height exceeding
\(\lfloor k/8\rfloor\) among the first \(k\) rows, with probability
at most \(kp^{-\lfloor k/8\rfloor}\). Off this event (and counting
zero on the event), (2) bounds the conditional expectation of the
two primitive sums at precision \(k\) together by
\[
  2^k p^{1-k+3k/8+2k/(p-1)}.
\]
Indeed, there are at most \(2^{k-1}\) compositions of \(k\) into
completed heights and one terminal digit, each parameter class has
conditional mass \(p^{1-k}\), and the sum of completed excess heights
is at most \(k/(p-1)+k/8\). For \(p\ge1009\) the sum of the discarded
probabilities is below \(10^{-3}\) (group \(k\)'s in eights) and
the expectation bounds sum to less than \(10^{-3}\) by a geometric
series. Markov proves the positive measure assertion. Also \(b_p>0\):
for \(x+2\in G\), the prefix \(1+(x+1)=x+2\) is divisible by
\((x+1)(x+2)\) in \(\mathbb Z_p\); at \(x=-2\) it is already zero.
The two lanes alone supply any tail target at every precision by
Cauchy--Schwarz and Fourier inversion since \(W_\infty\le1/2\),
and compactness supplies an infinite word.

In each depth-\(L\) class
with any violating lift in (7), select one such lift. By the uniform
list bound their union has measure \(p^{-\Omega(L)}\). Summability
shows that for almost every \(x\in G\), every sufficiently deep
prefix of length \(L\) has every lift covered at precision \(N_L\).

Let \(K\) now denote the exact success set in the statement, and
\(E_j\) the clopen success sets through precision \(j\), with first
bit one. Compactness gives \(E_j\downarrow K\). Ergodicity of
translation by one on \(\mathbb Z_p\) implies almost every
\(x\in K\) has some fixed positive translate \(x+i\) in that
full-measure subset of \(G\). Apart from negative integer parameters,
\(v_p(P_i(x))\) is finite. The successful first \(i\) bits vanish
modulo this valuation and that property persists on all sufficiently
deep lifts, with the same valuation. The translated tail covers the
remaining digits on every such lift. Thus the union \(H_L\) of
depth-\(L\) classes entirely inside \(E_{N_L}\) has measure tending
to \(b_p\), since it eventually contains almost every point of
\(K\) and lies inside each fixed \(E_j\) eventually.

Take \(L=\lceil\log_p X\rceil\). The entries of any progression in
(1) are distinct modulo \(p^L\), and equidistributed to error
\(O(p^j/X)\) at each fixed depth \(j\). For large \(L\) the success
set at the requested precision contains \(H_L\) and is contained
in \(E_j\). The sampled proportion in \(E_j\setminus H_L\) is at
most \(p\mu(E_j\setminus H_L)\), where \(\mu\) is Haar probability.
Sending \(X\to\infty\) and then \(j\to\infty\) proves (1).
