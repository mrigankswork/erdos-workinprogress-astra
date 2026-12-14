# A uniform version of the power-sparse repetition theorem

This addendum uses the notation of *One fixed integer start with
power-sparse repetitions*. It concerns the same relaxation of Erdős #404,
not a binary solution. The rows that trigger a correction can be chosen
**uniformly sparse in every translated interval**, not just in prefixes.
For \(p=1009\), any interval of \(X\) consecutive positive row indices has
\(O(X^{0.669})\) such triggers with an absolute implied constant. This
counts triggers, not all individual copies in a long mixed-radix correction.
A very high jump may require a correction window much longer than a small
interval around its endpoint.

Choose \(a=10^{-5}\). Call row \(r\) good if for some \(1\le L<r\)
we have
\[
 \sum_{i=r-L}^r s_i\le4L,\qquad
 D_{V_r-V_{r-L}+g}^{(j)}((r-L)p)\le a\exp(-8aL)
 \quad (1\le g\le s_r,\ j=1,2).
\]
Mark all other rows. Use exactly the same correction mechanism as in
Section 4 of the main note, and the same rolling normalization, with
\(a_r=a\) everywhere. At a good row use its witnessing \(L\); the quotient
of previous weights since the start of this suffix is at most
\((1-a)^{-4L}\le\exp(8aL)\), which offsets the strengthened discrepancy
threshold. Thus the construction still works. In particular no dependence
on the absolute position of the interval is needed in the local test.

Fix any interval of length \(X\), and choose
\(L=\lceil\log_p X\rceil\), assuming \(X\) sufficiently large. Ignore at
most \(L\) rows too near the beginning of the positive orbit. The count of
rows having a jump \(s_i-1>L/3\) anywhere in their \(L+1\) rows is
\(O_p(LX^{2/3})\), uniformly in the translate. All other rows have
\(\sum_{i=r-L}^r s_i\le L+1+(L+1)/(p-1)+L/3\le4L\), by counting multiples.
The argument of Section 3 applies verbatim: indices within the interval
still differ by less than \(p^L\), and jump itineraries require only
\(L^{O_p(1)}\) choices. Dividing the integrated bound (1) by the new
threshold introduces a factor \(a^{-1}\exp(8aL)\), giving at most
\[
 X^{2/3+2/(p-1)+8a/\log p}(\log(2X))^{O_p(1)}
\]
marked rows in this interval. The exponent before the logarithms is less
than \(0.669\) for \(p=1009\), as claimed. For all sufficiently large primes
the same reasoning gives any exponent \(2/3+2/(p-1)+\delta\) by choosing
\(a>0\) sufficiently small as a function of \(p,\delta\).

There is no proof that the positive orbit has no further marked rows, or
that all correction variables can be replaced by binary choices.
