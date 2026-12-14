# Erdős #404: Hamming distance and rate bounds for binary repairs

**Obstructions, not a disproof.** They concern how many coordinates a high-jump repair must change, even if the positions are arbitrarily interlaced. The arguments do not preclude a sufficiently large correlated repair. No priority claim.

Fix a prime \(p\). Let \(n=p^h\), \(V=v_p((n-1)!)\), so the terminal gap is from \(V\) to \(V+h=v_p(n!)\). A binary word represents the sum of the selected factorials among \(1!,\ldots,(n-1)!\). No restrictions on the earlier rows, and no independence, are imposed below except where stated. All logs are natural unless subscripted.

## 1. A nonlocal distance bound

Let two binary words have a nonzero difference \(Z\) of their represented sums, with \(v_p(Z)\ge V\). Write
\[
 Z=\sum_{i=1}^k\epsilon_i m_i!,\qquad
 1\le m_1<\cdots<m_k<n,\quad \epsilon_i\in\{-1,1\},
 \qquad M=n-1-m_1 .
\]
For each fixed \(c>0\), assume either \(M\ge c h\) or \(v_p(Z)\ge V+c h\). Exclude the pair \(Z=\pm((n-2)!+(n-1)!)\) with exactly those two differing coordinates; it has valuation \(V+h\). Then, as \(h\to\infty\),
\[
 k\ge (1/2-o(1))\,\frac{\log h}{\log\log h}.
 \tag{1}
\]
If the first difference is itself in a window \(M\le h^A\) for fixed \(A>0\), the leading constant improves from \(1/2\) to \(1\).

**Proof.** Put \(w_i=m_i-m_1\), \(F_i(X)=\sum_{j\le i}\epsilon_j\prod_{a=0}^{w_j-1}(X-M+a)\), and \(v_i=v_p(F_i(n))\). Then \(m_1!F_i(n)\) is the partial sum through the \(i\)-th difference. None of these partial sums vanishes: the largest positive-index factorial exceeds the sum of all smaller such factorials. The final sum and the unconsumed terms are divisible by \(p^{v_p(m_{i+1}!)}\), so for \(i<k\)
\[
 v_i\ge v_p(m_{i+1}!/m_1!)\ge\lfloor w_{i+1}/p\rfloor,
 \qquad w_{i+1}<p(v_i+1).
 \tag{2}
\]
We also have
\[
 v_k\ge V-v_p(m_1!)=v_p(M!),
\]
because \(v_p(n-j)=v_p(j)\) for \(1\le j<n\). Under either hypothesis \(v_k\gg_{c,p}h\), using \(v_p(M!)\ge\lfloor M/p\rfloor\) in the first case. For \(M=0,1\) this high valuation is impossible except for the excluded pair (for the opposite signs the relative valuation is \(v_p(n-2)\le1\) for large \(h\)). Thus take \(M\ge2\).

First use the ordinary size bound \(|F_i(n)|\le 3n^{w_i}\): the sum of factorials through any positive index is less than three times the last factorial. Consequently \(v_i\le h w_i+\log_p3\). Starting with \(w_1=0\), (2) implies
\[
 w_k+1\le (C_p h)^k,\qquad
 M\le p(v_k+1)\le (C'_p h)^{k+1};
\]
the second bound uses \(v_k\ge\lfloor M/p\rfloor\). We may suppose \(k\le\log h\), or the result is immediate. Therefore \(\log M=O_p((\log h)^2)\).

Now use \(F_i(n)\equiv F_i(0)\pmod{p^h}\). The evaluations \(F_i(0)\) are nonzero: they are signed sums of distinct entries of the list \(M!/j!\), \(0\le j\le M\), including the entry for \(j=M\). The two equal entries for \(j=0,1\) either cancel, combine, or occur at most once; their common size exceeds the sum for \(j\ge2\). The remaining individual entries strictly dominate the sum of all smaller entries since \(\sum_{a>j}j!/a!<1\) for \(j\ge1\). In particular there is no cancellation to zero when \(M\ge2\). Also \(|F_i(0)|\le 3 M^{w_i}\), by the reciprocal-factorial sum bound after scaling by the largest entry in this prefix. It follows that
\[
 \min(v_i,h)\le \log_p3+w_i\log_p M.
 \tag{3}
\]
Take \(b>0\) fixed small enough that \(v_k\ge bh\), \(b<1\), and stop at the first \(i\) with \(v_i\ge bh\). Until this point (3) bounds \(v_j\) itself, so induction in (2), then (3) at the stopping point, gives
\[
 b h\le [C_p(1+\log M)]^k .
\]
Substitution of \(\log M=O_p((\log h)^2)\) gives (1); \(\log M=O_A(\log h)\) gives the improved constant. This proof remains valid for \(v_p(n)=h\) and \(\log n\le h^B\) for fixed \(B\) if \(M<p^h\); the main statement needs only the pure powers.

## 2. Consequences and their scope

* **Independent switches.** Suppose there is one independently toggleable binary gadget at each valuation \(V+g\), \(0\le g<h\), with disjoint coordinate sets. By this we mean that two settings of the gadget alone have difference of valuation exactly \(V+g\); this is a sufficient type of digit control but is not necessary. The last \(\lfloor h/2\rfloor\) gadgets each cost \(\ge(1/2-o(1))\log h/\log\log h\) positions by (1). In fact for each fixed \(0<c<1\) the same applies to all \(g\ge ch\), giving at least \((1/2-o(1))h\log h/\log\log h\) positions in total by letting \(c\downarrow0\). This is a cost in **number of positions**, not the length of an interval containing them. It holds without requiring contiguity, terminal placement, or a fixed window length. Polynomial-width gadgets double the leading lower bound.
* **Arbitrary correlated full fiber.** Suppose words varying only on a set of \(N\) coordinates meet every residue modulo \(p^{V+h}\) above **one fixed** residue modulo \(p^V\). This is weaker than uniform coverage over every lower residue. Select one word per lift. Partition the \(p^h\) selected words by all the variable coordinates in the last \(\lfloor h/2\rfloor\) positions. If there are \(s\) such coordinates, each of the at most \(2^s\) classes is a binary code on \(R=N-s\) positions with distance at least (1), since now the first difference necessarily has \(M\ge\lfloor h/2\rfloor\). The words are equal on all other positions. The initial entropy bound \(N\ge h\log_2 p\) gives \(R\ge h/2\). Hamming balls of radius \(r=(1/4-o(1))\log h/\log\log h\) (rounded down, strictly below half the guaranteed distance) are disjoint **within each class**. Thus
\[
 p^h \binom{R}{r}\le 2^N,
 \quad
 N\ge h\log_2 p+
 \left(\frac1{4\log 2}-o(1)\right)\frac{(\log h)^2}{\log\log h}
\]
by \(\binom Rr\ge(R/r)^r\). Again the second constant doubles for windows of polynomial width. Neither conclusion supposes the requested lower residue is zero. Conversely, finding just one word for the zero target does **not** require a full fiber.

## 3. A stronger linear rate bound for the full-fiber case

The preceding distance argument is most useful for interlaced switches. For the unrestricted full fiber there is a simpler linear overhead: at each valuation strictly below \(V\) with a variable position, reserve one such position. No two subsets of the reserved positions can have the same sum modulo \(p^V\), by looking at the least valuation where they differ. With at most \(p\) positions per valuation and at most \(p\) positions at \(V\), this gives \(N\ge (h\log_2p-1)/(1-1/p)\).

For \(p=1009\), one can approach the full \(\log p\) loss per occupied row proportionally to its size. Suppose at most \(B\) positions are available per row, \(B=960\) (two disjoint earlier alphabets retained) or \(B=1009\) (all available). Then
\[
 N\ge \frac{(h-1)\log p}{\log2-(\log p-\log(1+10^{-52}))/B}.
 \tag{4}
\]
In particular the bound with the 960 spare positions is \(N>10.0835(h-1)\).

To prove this, choose all \(N\) variable bits independently and fairly just for counting words. In a row the weights after dividing out their common valuation and scaling by a unit are the residues of \(i!\), \(0\le i<p\), possibly with index 0 omitted in the first row. For any subset \(S\) of \(u\) available indices, the largest atom \(\alpha(S)\) of the row sum modulo \(p\) is at most
\[
 \alpha(S)\le ((1+10^{-52})/p)^{u/B}.
 \tag{5}
\]
For \(u=1\) it is \(1/2\). For \(2\le u\le400\), Fourier inversion and Hölder give
\[
 \alpha(S)\le p^{-1}\sum_{a\bmod p}|\cos(\pi a/p)|^u
 \le p^{-1}+\sqrt{2/(\pi u)},
\]
using \(|\cos(\pi x)|\le e^{-\pi^2 x^2/2}\) on \([-1/2,1/2]\) and integrating the decreasing Gaussian. The log of the right side is convex in \(u\) (log-sum-exp of a constant and a convex function), and at \(2\) and \(400\) the right side is less than \(p^{-u/960}\). For the remaining sizes let \(E_u\) be the minimum over \(t\ne0\bmod p\) of the sum of the \(u\) smallest values \(\|ti!/p\|_{\mathbb R/\mathbb Z}^2\), \(0\le i<p\). Exact finite checks:
~~~python
p = 1009
a = [1]
for i in range(1,p):
    a.append(a[-1]*i % p)
for t in range(1,(p+1)//2):
    b = sorted(((t*x+p//2)%p-p//2)**2 for x in a)
    assert all(sum(b[:u]) > e*p*p for u,e in [(400,4),(500,7),(960,65)])
~~~
By Fourier inversion with \(|\cos(\pi x)|\le e^{-2\|x\|^2}\), we have \(\alpha(S)\le p^{-1}+e^{-2E_u}\). Hence (5) follows on \([400,499]\) from \(E_u>4\), on \([500,959]\) from \(E_u>7\), and on \([960,B]\) from \(E_u>65\), since \(p e^{-130}<10^{-52}\).

For each row of valuation below \(V\), matching the fixed lower residue requires its own digit to take a prescribed value after conditioning on all earlier rows. Later rows cannot affect this digit. Multiplying (5) for all these rows gives an upper bound \(((1+10^{-52})/p)^{(N-B)/B}\) on the fraction of words matching the prescribed residue. At least \(p^h\) of the \(2^N\) words must match it, proving (4). This last estimate has no implications for the existence of a single prescribed-target word, and does not exclude full-fiber repairs with more positions.
