# Erdős #404: the polynomial-depth density at the explicit prime 1009

**Checked quantitative partial.** At \(p=1009\), the proportion \(b_p\) of zero-admitting \(p\)-adic starting parameters satisfies
\[
 1-\frac8p-\frac{27}{p^2}-\frac{989}{p^3}-\frac{10700}{p^4}
 \ \le b_p\le\
 1-\frac8p.
\]
In particular \(0.99204<b_{1009}<0.99208\). By the companion polynomial-depth and uniformity results, this is also the range for the limiting proportion of ordinary starts in every \(N\)-term arithmetic progression of positive integers with step coprime to 1009 that attain at least \(\lfloor N^{0.332}\rfloor\) extra valuation with distinct factorials. Uniform convergence does not identify one positive start working to unbounded depth.

## First-gate calculation

For \(x\in\mathbb Z_p\) let \(b\in\{1,\dots,p\}\) be the least positive \(j\) such that \(x+j\in p\mathbb Z_p\), and write \(r=b-1\), \(s=v_p(x+b)\). Conditional on \(b\), the parameter \(y=x+b\) is Haar-uniform on \(p\mathbb Z_p\), and \(\Pr(s>j)=p^{-j}\). The next terms after the first \(r+1\) possible positions all contain \(x+b\) and vanish modulo \(p^s\). At precision \(p^j\) with \(j\le s\), the initial weights are the fixed values \(P_i(-b)=(-1)^i r!/(r-i)!\) for \(0\le i\le r\), because \(x\equiv-b\bmod p^s\). Dividing by the unit \(P_r(-b)\) turns them into \(u_i=(-1)^i/i!\) in reverse order, with \(u_r\) forced and the earlier \(u_i\) optional.

At modulus \(p\) the target \(-u_r\) is absent for 8 values of \(r\) and at modulus \(p^2\) for 20. The second failure set contains the first, as follows also by reduction in precision. Exact reproduction:

~~~python
p = 1009
for e, expected in [(1, 8), (2, 20)]:
    q = p**e
    support, mask, fac = 1, (1 << q) - 1, 1
    failures = []
    for r in range(p):
        if r:
            fac = fac*r % q
        u = ((-1)**r * pow(fac, -1, q)) % q
        if not ((support >> ((-u) % q)) & 1):
            failures.append(r)
        support |= ((support << u) & mask) | (support >> (q-u))
    assert len(failures) == expected
    print(e, failures)
~~~

Thus \(b_p\le 1-8/p\), and the probability of first-gate ignition is at least
\[
 1-\frac8p-\frac{12}{p^2}-\frac{989}{p^3}.
\]
For the 12 classes that succeed modulo \(p\) but not modulo \(p^2\), require \(s=1\). For the 989 that succeed modulo \(p^2\), require \(s\le2\). This lower bound does not use any favorable \(s>2\) cases.

## Full tail and conclusion

Use the same proof as in the explicit-prime uniformity note, retaining the sharper (delta=2/p) in its reverse mean estimate. The probability on (pmathbb Z_p) that (y
otin G_infty) is at most
[
 15p^{-2}+100p^{-4}+327680p^{-9/2}<15p^{-2}+10700p^{-4}.
]
The first two terms account for a jump above 2 in the first 15 rows and subsequent failures of the cutoffs (B=lfloorell/4
floor). For (ellge16) the integrated good-cutoff Fourier term is bounded by (2ell^{log_2ell}p^{3-.49ell}), since (2/p<.01) and (B^{log_2ell}leell^{log_2ell-2}). The first term is at most (131072p^{-9/2}), and each subsequent ratio is at most (e^{1/2}p^{-.49}<1/5), by differentiating ((log ell)^2/log 2). Sum using the geometric ratio and apply Markov at (1/2). The final rational inequality uses (sqrt{1009}>31). The two row supports are disjoint and cover every tail residue at all precisions on \(G_\infty\). Once the prefix cancels modulo \(p^s\), divide its sum by \(P_b(x)\) (which has valuation \(s\)) and use this tail to cancel the quotient. The point \(x=-b\) is irrelevant to Haar probability. Subtracting the tail failure probability from the ignition bound proves the displayed lower bound. No independence between ignition and the tail is assumed.

