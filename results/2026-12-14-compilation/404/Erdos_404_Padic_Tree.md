# Erdős 404: a fixed-prime tree of normalized starting indices

Research note. The theorem concerns **varying starts**, not a solution at any single positive integer start.

## Theorem

Let \(p\) be a prime and \(G\ge1\) such that the subset sums of
\[
 b_j=\prod_{i=1}^{j}(i-p),\qquad 0\le j<p,
\]
cover \(\mathbb Z/p^G\). The choice \(G=1\) works for every prime: each successive nonzero summand increases the size of a proper subsum set modulo \(p\) by at least one. Let \(E_p\) consist of the \(a\in\mathbb Z_p\) admitting
\[
 1+\sum_{j\ge1}\epsilon_j(a+1)\cdots(a+j)=0,\quad \epsilon_j\in\{0,1\}.
\]
Then \(E_p\) is closed and nowhere dense but has Hausdorff dimension at least \(\delta=1-p^{-G}\). In fact the dimension bound persists after forcing both \(\epsilon_1=\epsilon_2=1\). For every sufficiently large \(N\) the positive integer starts \(a\) with \(f(a,p)\ge v_p(a!)+N\) have natural density at least
\[
 p^{-p^{-G}N} N^{-O_{p,G}(1)}.
\]
Here \(f\) denotes the supremum of valuations of finite factorial sums beginning with \(a!\). The density inequality still holds if one requires the first three indices to be \(a,a+1,a+2\).

## Proof

Each product of length \(j\) has valuation at least \(\lfloor j/p\rfloor\). Uniform convergence on the compact product of starts and bit strings gives closedness by projection. No negative integer \(a=-h\), \(h>2\), belongs to \(E_p\): the series terminates, and its integer value is \(1\bmod h-1\). Such integers are dense. The exceptional point \(a=-2\) is allowed.

Set \(x=a+2\in p\mathbb Z_p\), \(P_j(x)=\prod_{i=1}^j(x+i)\), \(m_0=\max(2,G)\). Force the first three factorials, then allow indices \(a+2+j\) only for \(j\ge m_0p\). The normalized sum becomes \(x F(x)\), where
\[
 F(x)=x+(x-1)\sum_{j\ge m_0p} e_jP_j(x).
\]
For each finite or infinite choice of the bits \(e_j\), the correction \(F(x)-x\) is a strict contraction on \(p\mathbb Z_p\) into that ball: its difference at \(x,y\) is divisible by \(p(x-y)\), by telescoping the product and retaining at least one of the factors indexed by \(p,2p\). Thus \(F\) is an isometry with a unique zero, by the contraction mapping theorem applied to \(x-F(x)\). The zero cannot be \(-i\) for any positive integer \(i\), by the negative-integer argument above.

At stage \(m\ge m_0\), let \(x_m\) be the zero for bits with \(j<mp\) retained and the rest set to zero. Write
\[
 D_m=v_p(P_{mp}(x_m))\ge m,\qquad
 u_m=\min(G,v_p(x_m+(m+1)p)).
\]
The next block of products \(P_{mp+j}(x_m)/P_{mp}(x_m)\), \(0\le j<p\), reduces to \(b_j\bmod p^{u_m}\). Choose one subset per residue and assign the \(p^{u_m}\) children equal probability. All descendant zeros \(x\) agree with \(x_m\bmod p^{D_m}\), by evaluating the extended function at \(x_m\) and using its isometry. Since each old factor has valuation strictly smaller than \(D_m\) (there are at least two multiples of \(p\)), its valuation is unchanged at \(x\); also \(D_m\ge G\). Therefore
\[
 D_m=v_p(P_{mp}(x)),\qquad u_m=\min(G,v_p(x+(m+1)p)).
\]
Children remain distinct modulo \(p^{D_m+u_m}\): at any descendant zero the normalized block coefficients are unchanged modulo \(p^{u_m}\), the factor \(x-1\) is a unit, and terms beyond this block vanish modulo \(p^{D_m+u_m}\). Evaluating the difference between the two extended functions there proves the separation by isometry.

Write \(\mu\) for the pushforward of the tree probability to the zeros \(x\). Continuity follows from the uniform agreement through precision \(D_m\ge m\). For \(N\ge D_m(x)\) the residue ball at \(x\) of precision \(N\) has mass at most
\[
 p^{-\sum_{r=m_0}^{m-1} u_r(x)},\qquad
 \sum_{r=m_0}^{m-1}u_r(x)=(m-m_0)\sum_{k=0}^{G-1}p^{-k}+O(G).
\]
Indeed \(D_{r+1}\ge D_r+u_r\); count \(r\) in each residue class \(r+1\equiv-x/p\bmod p^k\). In particular there are no atoms, even at \(x=0\).

To control unusual valuation spikes, put \(N_i=\lceil8\log_p i\rceil\). On the event \(x\equiv-i\bmod p^{N_i}\), take \(m=\lfloor3\log_p i\rfloor\), so \(mp<i\) for all sufficiently large \(i\). Then
\[
 D_m(x)=v_p\!\left(\frac{(i-1)!}{(i-1-mp)!}\right)
 \le mp/(p-1)+\log_p i\le 7\log_p i.
\]
The first inequality counts multiples of powers of \(p\) in an interval. The event is one residue ball, so its mass is at most \(p^{m_0-m}=O_{p,G}(i^{-3})\). Remove these events for all sufficiently large \(i\), retaining a set of mass at least \(1/2\). The finitely many early valuations are bounded uniformly by compactness and the exclusion of the points \(-i\). Hence on the remaining set, \(\max_{i\le mp}v_p(x+i)=O_{p,G}(\log(m+2))\). Counting the multiples of successive prime powers again gives
\[
 D_m(x)=mp/(p-1)+O_{p,G}(\log(m+2)).
\]
Choose \(m=\lfloor (p-1)N/p-C_{p,G}\log N\rfloor\) to ensure \(D_m(x)\le N\) uniformly there. The ball estimate bounds the mass of every precision-\(N\) ball hitting that set by \(p^{-\delta N}N^{O_{p,G}(1)}\). The mass distribution principle yields the dimension claim after translating by \(-2\).

At least \(p^{\delta N}N^{-O_{p,G}(1)}\) distinct classes modulo \(p^N\) therefore contain such starts. Each positive integer in a class inherits the normalized congruence by polynomiality and uniform truncation, so dividing by \(p^N\) gives the asserted natural-density bound.

The full problem asks for an actual positive integer in the limiting closed set, not just many positive integers at each finite precision.

## Stronger bound using incomplete blocks

In fact set \(B_g=\#\{\sum_{j=0}^{p-1}e_j b_j\bmod p^g:e_j\in\{0,1\}\}\). These counts stabilize as soon as \(p^H>\sum_j|b_j|\), since no two distinct integer sums can then be congruent modulo \(p^H\). In the theorem and its density conclusion one may replace \(\delta\) by
\[
 \delta_*=\frac{p-1}{p}\sum_{g=1}^\infty(1-p^{-1})p^{1-g}\log_p B_g,
\]
that is, the density lower bound becomes \(p^{-(1-\delta_*)N}N^{-O_p(1)}\).

To prove this, replace the cap \(G\) by \(H\) and take one child for each distinct residue of the block, weighting each by \(1/B_{u_m}\). The separation argument does not require all residues. In the ball estimate replace \(\sum u_r\) by \(\sum \log_p B_{u_r}\); its mean per stage is the geometric average displayed above before the factor \((p-1)/p\), with total error \(O_p(1)\). Indeed, the frequency of \(v_p(x+(r+1)p)\ge g\) is \(p^{1-g}\) up to a counting error of at most one, and only thresholds through \(H\) matter. The spike estimate still holds since \(B_{u_r}\ge p\). As \(B_g\ge p^{\min(g,G)}\), this improves or matches the stated theorem.

For \(p=2\) the block is \((1,-1)\), so \(B_1=2\), \(B_{\ge2}=3\) and \(\delta_*=(1+\log_2 3)/4\). For \(p=3\) the block is \((1,-2,2)\), so \(B_1=3\), \(B_{\ge2}=6\) and \(\delta_*=(4+2\log_3 6)/9\).

## Grouping preceding blocks

For integers \(2\le s\le H\) and \(1\le r\le p^{s-1}\), put \(d=v_p((rp-1)!)\). Suppose single-block coverage holds through \(s-1\), and that for each \(s\le u\le H\) and \(n=p^u t\) with \(0\le t<p^d\) (requiring \(p\nmid t\) only if \(u<H\)), the subset sums of
\[
 w_j=\prod_{i=1}^j(n-rp+i),\qquad 0\le j<rp,
\]
cover modulo \(p^{d+u}\). Then the original theorem holds with \(\delta=1-p^{-H}\).

Indeed take \(m_0\) a multiple of \(p^{s-1}\) greater than \(H+d+2\). The initial root is zero, so every descendant lies in \(p^s\mathbb Z_p\). Consequently the indices \(m+1\) at which \(x+(m+1)p\) is divisible by \(p^s\) are precisely multiples of \(p^{s-1}\). Group the last \(r\) blocks before each such boundary into one stage, leaving other blocks unchanged. At a group beginning with block \(m\) set \(n=x_m+(m+r)p\) and \(u=\min(H,v_p(n))\). The group's normalized products are the displayed \(w_j\). All offsets \(i=1,\ldots,rp-1\) satisfy \(v_p(i)<s\), so the increment of \(D\) over the group is \(d+v_p(n)\). Every possible \(n\) modulo \(p^{d+u}\) is covered by the stated tests. Since \(D_m\ge m_0>d+H\), these normalized products are unchanged to the required precision at a descendant. Choose one child per residue modulo \(p^{d+u}\). Separation and stability follow as before. The exponent \(d+u\) is exactly the sum of the individual valuation increments capped at \(H\). Thus at group boundaries the same cylinder estimate holds with cap \(H\), and for intermediate \(m\) one may move back at most \(r-1\) blocks, changing the capped sum by at most \(rH\). This constant has no effect on the spike or dimension estimates.

The following finite checks give \((p,r,s,H)=(5,5,2,4),(7,4,3,5),(11,3,3,5),(17,2,4,5)\). Thus, for instance, at the single prime \(17\), the lower dimension is \(1-17^{-5}\), and the natural-density lower bound for precision \(N\) is \(17^{-N/1419857}N^{-O(1)}\). The checks concern finite local coverage only; no such finite check resolves the infinite problem. Related smaller-depth window experiments are recorded in the [Thesis 2786 notes](https://thsis.org/board/2786).

Reproducible Python verification (bit position \(j\) represents the residue \(j\); each update unions the current set with its cyclic translate):

~~~python
def cover(p, r, n, q):
    mask = (1 << q) - 1
    w = S = 1
    for j in range(r*p):
        S |= ((S << w) & mask) | (S >> (q-w))
        if S == mask:
            return True
        w = w * (n-r*p+j+1) % q
    return False

for p,r,s,H in [(5,5,2,4), (7,4,3,5), (11,3,3,5), (17,2,4,5)]:
    assert r <= p
    d = r - 1  # v_p((rp-1)!) for these r
    assert cover(p, 1, 0, p**(s-1))
    for u in range(s,H+1):
        for t in range(p**d):
            if u == H or t % p:
                assert cover(p, r, t*p**u, p**(d+u))
~~~
