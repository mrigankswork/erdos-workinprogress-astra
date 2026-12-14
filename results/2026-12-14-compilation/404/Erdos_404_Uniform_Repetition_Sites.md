# Erdős #404: uniformly sparse repetition sites

This strengthens the location control in *Uniform barrier rows* and uses
the same proof as *One fixed integer start with power-sparse repetitions*,
except for the choice of correction digits. It remains a relaxation of
the distinct-factorial problem.

At the same explicit prime \(p=1009\) one may simultaneously achieve
\[
 \sum_{m\ge1}c_m m!=0\quad\text{in }\mathbb Z_p,\quad c_1=1,\quad
 \sum_{m\le N}(c_m-1)_+\ll N^{0.669},\quad
 \sup_{b\ge0}\#\{b<m\le b+X:c_m>1\}\ll X^{0.669}.
\]
Here \(c_m\) are nonnegative integers. Unlike the prefix bound, the
translated-interval bound counts **sites**, not total extra copies. The
same bounds hold for deterministic target-independent coefficient caps
giving full normalized tail coverage as in the main theorem. The tradeoff
is that the per-site cap is now
\[
 \exp\!\left(O_p((\log(2m))^{1/3}(\log\log(3m))^{2/3})\right)=m^{o(1)}
\]
as \(m\to\infty\), rather than polylogarithmic. For every \(\eta>0\)
all sufficiently large fixed primes work with both exponents replaced
by \(2/3+\eta\).

## Grouped digits

Take the fixed set of positive offsets
\[
 A=\bigcup_{d\ge0}\{j:p^d\le j<p^{d+1},\ p^{\lfloor d/3\rfloor}\mid j\}.
\]
It includes 1. Consecutive entries \(j<j'\) have gap \(O_p(j^{1/3})\),
including at the transitions between ranges. Modulo \(p^\ell\) it occupies
\(O_p(p^{2\ell/3})\) classes: the ranges \(d<\ell\) contribute at most
\(\sum_{d<\ell}p^{d+1-\lfloor d/3\rfloor}\), and for \(d\ge\ell\) all entries
are multiples of \(p^{\lfloor\ell/3\rfloor}\).

At a trigger ending just before \(n=(r+1)p\), write \(s=v_p(n)\).
Take \(M\) to be the least element of \(A\) with \(M!\ge p^s\).
By the gap estimate and Stirling's formula,
\(M\sim s\log p/\log s\) as \(s\to\infty\) with \(p\) fixed.
Thus for all sufficiently large \(s\), \(M<p^s\),
\(D=v_p(M!)\le s\) and \(n-1-M\ge p\). At smaller \(s\) retain the
ordinary correction of the main note.

List \(A\cap[1,M]\) as \(1=J_0<J_1<\cdots<J_q=M\).
Using \(b_j=(n-1-j)!/(n-1-M)!\), replace each of the two mixed-radix
sums in Section 4 of the main note by
\[
 \sum_{i=1}^q e_i b_{J_i},\qquad
 0\le e_i<J_i!/J_{i-1}!.
\]
Indeed the unsigned weights \(M!/J_i!\) and these radices still span a
full interval of length \(M!\), and any negative signs only translate that
interval after reflecting digits. Modulo \(p^s\), \(b_{J_i}\) are exactly the
signed weights. In the second sum use the same exact carries
\(n b_{J_i}=b_{J_i-1}+J_i b_{J_i}\) as before to settle the higher
\(D\) digits. Thus only sites \(n-1-j\) and \(n-j\) for \(j\in A\)
are used. Attach the scalar to the row containing \(n-1-M\) as before.
No other change to the rolling proof is needed.

All radices are at most \(M^{O_p(M^{1/3})}\), giving the stated per-site
bound since \(s\le\log_p n\) and \(M=O_p(\log n/\log\log n)\). The
\(O_p(\log n)\) possible overlaps per site and the polynomial factors
in \(M\) are absorbed in the exponential. Each trigger costs \(n^{o(1)}\)
extra copies in total. At \(p=1009\) the trigger count exponent before
logarithms in *Uniform barrier rows* is strictly less than \(0.669\),
so the total prefix bound remains valid. The same slack is available
by choosing the large-prime parameters in terms of \(\eta\).

## Uniform site count

For an arbitrary interval of length \(X\) let
\(\ell=\lceil\log_p X\rceil\), with \(X\) sufficiently large.
Triggers with \(s<\ell\) have windows of length \(O_p(\log X)\) so
all their endpoints contributing in the interval lie in an enlarged
interval of length \(X+O_p(\log X)\). Their combined site count obeys
the desired estimate by the uniform trigger bound and its exponent slack.

For triggers with \(s\ge\ell\), independently of their number or
distance, \(n\equiv0\bmod p^\ell\) and the grouped construction applies.
Thus all possible sites lie in the classes \(-A\) and \(-1-A\) modulo
\(p^\ell\). Their total number in a length-\(X\) interval is
\(O_p(p^{2\ell/3})=O_p(X^{2/3})\) by the residue estimate for \(A\).
This proves the translated-interval claim.
