# Erdős #404: compatible, digit-restricted chains of integer starts

**Partial result.** This applies the Davis tail recursion with the improved
row alphabet in *Faster fixed-prime depth for varying starts*. It does not
produce an eventually constant chain, which would solve the problem.

Fix a sufficiently large prime \(p\), use the absolute constant \(c\) from
that row construction, and put
\[
 H=\lfloor c\log p\rfloor,\qquad Q=p^H,\qquad
 L=\left\lfloor Q/(20\log_2 p)\right\rfloor,\qquad M=\lfloor\sqrt L\rfloor.
\]
There is a single sequence \(\xi_i\in\{1,2\}\) such that for **every** \(N\ge1\)
the positive integer
\[
 x_N=p^{H+1}+\sum_{i=1}^N \xi_i p^{H+1+iM},\qquad a_N=x_N-2
\]
satisfies \(f(a_N,p)-v_p(a_N!)\ge NL\). The normalized sum can always
start with \(a_N!,(a_N+1)!,(a_N+2)!\). In particular, each successive
start agrees with its predecessor on all the predecessor's digits,
and the excess divided by the digit length is asymptotically at least
\(L/M\). The parameter \(x=\lim_N x_N\) gives an actual normalized infinite
identity at \(a=x-2\) in \(\mathbb Z_p\), but is not an ordinary integer.
One may prescribe the first \(\lfloor p^{2H-1}/(4L)\rfloor\) symbols
arbitrarily. Given any such prescription, the probability of success under
fair independent remaining symbols tends to one as \(p\to\infty\).
The same existence and probability claims hold for symbols \(\{0,1\}\),
without a guarantee that any successful word is eventually zero.

## Proof

Use \(P_j(z)=\prod_{i=1}^j(z+i)\), \(P_0=1\), and the two independent
row laws on disjoint positions in the companion note. Write \(D_k^{(i)}\)
for the nonnegative level energies of the two laws and
\(W_d=\sum_{k=1}^d(D_k^{(1)}+D_k^{(2)})\), as in the
[Davis tail estimate](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/tail-estimate/).
Set \(K=p^{2H-1}\). For \(k>K\), \(B_k=\lceil6\log_p k\rceil\), the
companion recursion gives, uniformly in this range, for either law,
\[
 \int_{G(k,B_k)}D_k\,d\lambda\le p^{-k+9k/Q}.
\]
Indeed the error \(O((B_k+\log(2k))\log(2k))\) is at most \(k/Q\) for
large \(p\), already at \(K\), by monotonicity of
\((\log(2k))^2/k\). Here \(\lambda\) is Haar probability on
\(p\mathbb Z_p\), and \(G(k,B)\) requires all \(v_p(z+ip)\le B\)
for \(1\le i\le k\).

Take fair independent symbols. For \(z=x_N+p\) or \(z=x+p\), every
\(t_i=v_p(z+ip)\le\lceil\log_p((i+1)p+1)\rceil\): otherwise the
digit at that last position in \(x_N\) or \(x\) would be \(p-1\),
by congruence to \(-(i+1)p\). Thus all sampled points are in
\(G(k,B_k)\) when \(k>K\); also \(t_i\le 2H\) for \(i<K\)
(at \(i=K-1\) this follows directly from \(v_p(x_N)=v_p(x)=H+1\)).
At level \(K\) itself one never needs row \(K\), since one earlier row
has jump at least two: \(x_N\) and \(x\) are divisible by \(p^2\), so
row \(p-1\) has this property. Consequently all the first \(K\) energies
vanish at the sampled points by row uniformity.

For \(k>K\), write \(m_k=\lfloor(k-H-2)/M\rfloor\). The law of \(x_N+p\)
puts mass at most \(2^{-\min(N,m_k)}\) on each class modulo \(p^k\).
Since \(D_k\) is constant on these classes and nonnegative, the integral
bound gives
\[
 \mathbb E D_k(x_N+p)\le 2^{-\min(N,m_k)}p^{9k/Q}.
\]
The same bound holds at \(x+p\) with exponent \(m_k\) in place of the minimum.
For \(N\ge m_k\) the value is identical to that at \(x+p\). For \(N<m_k\)
we need consider it only when \(k\le NL\). Thus, summing the nonnegative
terms over one copy of each shared level plus all the separate levels,
\[
 \mathbb E\sup_{N\ge1} W_{NL}(x_N+p)
 \le 2\sum_{k>K} 2^{-m_k}p^{9k/Q}
   +2\sum_{N>K/L} NL\,2^{-11N/20}=o(1)
\]
as \(p\to\infty\). Indeed \(m_k\ge k/(2M)\) in this range,
\(9\log_2 p/Q\le9/(20L)\), and \(K/L\gg p^{H-1}\log p\).
Conditioning on a prescribed prefix of length at most \(K/(4L)\)
increases this expectation by a factor of at most \(2^{K/(4L)}\), which
still leaves it \(o(1)\): the first sum decays as \(O(M2^{-K/(3M)})\)
and the second as \(O((K+L)2^{-11K/(20L)})\). Markov's inequality now
gives the asserted success probability. Choose a word with the supremum
less than one and with \(x\) transcendental over \(\mathbb Q\); the latter
condition has probability one because the distribution is nonatomic.
Both disjoint supports
then exceed half the residues at each requested precision, so their sum
is the whole group. The limiting parameter has \(W_\infty<1\) by
agreement at each fixed precision and the same uniform bound.

Finally, the initial triple divided by \(a_N!\) has sum \(x_N^2\).
Allowing bits only from the additional indices \(a_N+2+p+j,\ j\ge0\),
the normalized expression becomes
\[
 x_N\bigl[x_N+(x_N-1)P_p(x_N)\sum_{j\ge0}e_j P_j(x_N+p)\bigr].
\]
The required tail target \(-x_N/((x_N-1)P_p(x_N))\) is integral
in \(\mathbb Z_p\), since \(v_p(P_p(x_N))=1\).
Coverage to precision \(NL\) therefore gives the claim using a finite
sum. At the limit use compactness for the infinite tail. No finitely
supported word can work at the chosen transcendental parameter, since
each finite normalized expression is a nonzero integer polynomial.

The entropy obstruction is explicit: for an eventually-zero sequence
there are only finitely many random symbols to offset the factor
\(p^{9k/Q}\) at all later levels. The proof gives no such sequence.
