# Erdős #404: recursively recycling the lower digits of one correction

**Partial result only.** The original problem permits no repetitions.
The following refinement of *One fixed integer start with power-sparse
repetitions* makes the individual cap logarithmic rather than cubic
logarithmic. The new local lemma is elementary; the sparse trigger count
and rolling normalization remain as in that note. No novelty claim.

For \(p=1009\), there are deterministic caps \(B_m\ge1\) for \(m\ge p\)
such that
\[
 B_m\ll_p\log(2m),\qquad \sum_{p\le m\le N}(B_m-1)\ll_p N^{0.669},\qquad
 \left\{\sum_{m\ge p} c_m m!/p!: 0\le c_m\le B_m,\ c_m\in\mathbb Z\right\}
 =\mathbb Z_p.
\]
In particular one may take \(c_1=c_{p-1}=1\) and all other \(c_m=0\)
below \(p\), and obtain a zero in \(\mathbb Z_p\) by Wilson's theorem.
The same argument applies to any of the sufficiently large fixed primes and
associated exponents of the companion sparse-repetition result. It does
not retain the separate translated-interval control on the number of
individual sites in *Uniform repetition sites*.

## Closed windows

Fix any prime \(p\ge5\). Write \(v=v_p\), and let \(l_s\) be least with
\(l_s!\ge p^s\), for a positive integer \(s\). Then
\(l_s\le(p-1)s<p^s\), since \((p-1)!\ge p\). Choose integers
\(L_s\ge l_s\) such that always \(L_s\le(p-1)s<p^s\), and, for all
sufficiently large \(s\),
\[
 L_s=l_s+O_p(\log s),\qquad
 L_s\bmod p^r\ \ge L_r\quad(1\le r\le\lfloor\log_p L_s\rfloor).       \tag{1}
\]
Here the remainder is least nonnegative. For example at small \(s\) use
\(L_s=l_s\); for large \(s\) round \(l_s\) upwards to the next integer
congruent to \(-1\bmod p^a\), where \(p^a\) is the least power of \(p\)
exceeding \((p-1)\log_p(s^2)\). This changes \(l_s\) by
\(O_p(\log s)\), and \(l_s\sim s\log p/\log s\) by Stirling. Choose
the cutoff large enough that \(L_s\le(p-1)s<s^2\) there. For \(r\le a\)
the remainder is \(p^r-1\ge L_r\); for \(r>a\) the remainder is at least
\(p^a-1\ge(p-1)r\ge L_r\). In particular whenever \(1\le k\le L_s\)
is divisible by \(p\), we have \(k+L_{v(k)}\le L_s\) at all large \(s\).

At an endpoint \(n\ge2p\) divisible by \(p\) put \(s=v(n)\),
\(L=L_s\), \(D=v(L!)\). Our window consists of factorials indexed
\(n-1-L,\ldots,n-1\); the first index is at least \(p\) since
\(n\ge 2p\) for \(s=1\), and \(n\ge p^s\) otherwise. Put
\[
 b_j=(n-1-j)!/(n-1-L)!,\qquad 0\le j\le L.
\]
Then \(v((n-1)!)-v((n-1-L)!)=D\), since \(L<p^s\).
A correction at this endpoint is a nonnegative integral combination
of these \(b_j\) that can give **any** prescribed residue modulo
\(p^{s+D}\), with a predetermined cap at each coordinate.

## One correction from all smaller ones

First settle the residue modulo \(p^s\) with digits \(0\le c_j<j\)
for \(1\le j\le L\). Indeed
\(b_j\equiv(-1)^{L-j}L!/j!\bmod p^s\); after reflecting the negative
digits, the possible ordinary mixed-radix values form a translate of an
interval of length \(L!\). To correct the remaining \(D\) digits, it
suffices to represent a prescribed residue modulo \(p^D\) by
\(\sum_{j=1}^L d_j b_j\), for then
\[
 n\sum_{j=1}^L d_j b_j
   =\sum_{j=1}^L d_j(b_{j-1}+j b_j)
\]
supplies any desired multiple of \(p^s\) modulo \(p^{s+D}\), using only
positions already in the window. The multiplier \(n/p^s\) is a unit.
At small \(s\) the original second mixed-radix pass suffices because
\(v(L!)\le L/(p-1)\le s\).

At all larger \(s\), run the correction procedure recursively at
**every** internal endpoint \(n-k\), \(1\le k\le L\), \(p\mid k\).
Its height is \(r=v(k)<s\), and its offsets in the parent are exactly
\(k,\ldots,k+L_r\), contained in \([1,L]\) by (1). The endpoints
are at least \(2p\) by taking the large-height cutoff large enough.
Process them in increasing order of the actual integer \(n-k\).
The correction at \(n-k\), before normalization, attains any multiple
of its first factorial's valuation power through precision
\(v((n-k)!)\). Therefore after dividing all its factorials by
\((n-1-L)!\), it can leave all previously settled digits unchanged and
supply any next \(r\) digits through absolute precision \(v((n-k)!)\).
Indeed its initial valuation is no higher than \(v((n-k-1)!)\) and no
lower than \(v((n-1-L)!)\). These internal jumps together give exactly
\(D\) digits. Contributions at overlapping coordinates are added, not
assigned twice independently to a binary position.

## Cap accounting, including overlaps

Allow one correction per endpoint in any family. If the windows of two
distinct endpoints \(n<n'\) contain a common coordinate, then
\(n'-n\le L_{v(n')}<p^{v(n')}\). Thus \(v(n)<v(n')\) and
\(v(n)\le\lfloor\log_p L_{v(n')}\rfloor\). This applies equally to the
family of children inside a correction. Define \(A_s\) to bound the
**sum** of the predetermined coefficient caps at any given coordinate
in any such family of heights at most \(s\), with \(A_0=0\).
Finite initial values are enough for the finitely many small heights,
since each height can occur at most once at a coordinate.
For large \(s\), write \(m(s)=\lfloor\log_p L_s\rfloor\). Inside the
height-\(s\) correction each \(d_j\) is at most \(A_{m(s)}\). So
\(c_j+j d_j+d_{j+1}\) (taking missing digits zero) is at most
\(L_s+(L_s+1)A_{m(s)}\). Every other concurrent outer correction at
that coordinate costs in total at most another \(A_{m(s)}\). Hence
one can use
\[
 A_s=\max\{ A_{s-1},\ L_s+(L_s+2)A_{m(s)}\}.
\]
This accounts for the additional incidence at offset \(j-1\) as well.

In fact \(A_s=O_p(s)\). Put \(U_s=1+A_s\). In the recursion for
\(U_s/s\), a step to \(s-1\) costs at most one, and a step to \(m(s)\)
costs at most
\[
 \frac{(L_s+2)m(s)}s\le 1+O_p(1/\log s).
\]
For the last estimate use
\(l_s\log l_s=s\log p+O_p(l_s)\), by minimality and Stirling, and
\(L_s-l_s=O_p(\log s)\). Increase the cutoff so that
\(1\le m(s)\le\sqrt s\) at large heights. Along any path the logarithms
of the heights at which the latter type of step is taken decrease by
at least a factor two each time. Their reciprocal sum is uniformly
bounded by a geometric series, so the product of the costs is bounded.
This proves the claimed estimate.

## Inserting the corrections at the sparse triggers

Use the same trigger set and raw binary law as in the companion
power-sparse repetition proof. At a trigger sample a uniform residue
modulo \(p^{s+D}\), choose a correction word for it, and attach this
**one independent scalar variable** to the row containing its earliest
possible index. The recursive representation only constructs that
word; it does not introduce additional stochastic dependencies between
different trigger variables. Its contribution is uniform on multiples
of the first valuation power through precision \(v(n!)\), exactly the
input to rolling normalization in the companion proof. Thus that proof
still gives full coverage.

At a coordinate \(m\) each contributing endpoint satisfies
\(n-m\le1+(p-1)\log_p n\), so its height is \(O_p(\log(2m))\).
The family estimate (already summed over all overlaps) gives the
logarithmic pointwise cap, adding one for the raw bit. A single trigger
costs \(O_p(s^2/\log(2s))\) copies since \(L_s=O_p(s/\log(2s))\).
This is only a polylogarithmic factor in the endpoint, absorbed by
the same exponent slack in the trigger count. As in the earlier note,
the finite cutoff at \(N\) requires including possible endpoints up to
\(N+O_p(\log(2N))\).

**Limit of this method.** Recycling all internal jumps avoids spending
a second full set of mixed-radix digits, but the exact identity for
\(n b_j\) still spends \(j\) copies of \(b_j\) per unit of \(d_j\).
This is not an admissible binary representation and is not a solution
of the original question.
