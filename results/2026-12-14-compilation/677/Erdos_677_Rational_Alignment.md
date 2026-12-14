# Erdős #677: excluding rational alignments at every block length

**Partial theorem, not a resolution.** Suppose \(n\ge0,\ m\ge n+k,\ k\ge1\), and
\(M=\mathrm{lcm}(n+1,\ldots,n+k)=\mathrm{lcm}(m+1,\ldots,m+k)\).
Then for every \(1\le i,j\le k\), the reduced fraction
\[
 \frac{m+j}{n+i}=\frac ab
\]
satisfies **\(a+b\ge12\)**. In particular no earlier term can be \(c p^e\) with \(1\le c\le3\), and no later term can be \(c p^e\) with \(1\le c\le6\), where \(p\) is prime and \(e\ge1\).

The numerical thresholds here use an exact finite sieve. The general estimates below have no computational input. Compare [Dickson Wu's Nov 29 record](https://open-research-index.vercel.app/r/palomar/PALOMAR-2026-11-29-000011) on prime powers and doubles; this argument does not depend on that record or claim priority.

## 1. Exact alignment

Write \(J_s=\mathrm{lcm}(1,\ldots,s)\). For a block of length \(h\) ending at \(z\), its product divided by its LCM divides \((h-1)!\), because at most \(\lfloor(h-1)/q\rfloor\) multiples beyond the first occur for each prime power \(q\). In two blocks of the same length these excess counts differ by at most one per power \(q<h\). Thus the reduced product ratio has numerator and denominator dividing \(J_k\). We use \(\log J_s=\psi(s)\le1.04s\) (Rosser–Schoenfeld, Theorem 12, also stated in [Lemma 5 here](https://link.springer.com/article/10.1007/s40993-023-00476-4)). Consequently
\[
 (m+1)/(n+k)\le J_k^{1/k}<2.83.
\]
In particular if \(m\ge100k\), then \((m+k)/(n+1)\le1.01/(1/2.83-0.01)<3\).

Assume \(k\ge3\), since the LCM increases strictly at lengths one and two. Fix coprime \(a>b\ge1\) with at least one exact pair \(a(n+i)=b(m+j)\). The exact pairs have the form \((n+i,m+j)=(bv,av)\) for \(\ell\) consecutive positive integers \(v\) ending at \(z\). Thus \(1\le\ell\le 1+(k-1)/a\). The \(k^2\) values
\(a(n+i)-b(m+j)\) all have absolute value at most
\[
 S=(a+b)(k-1)-ab(\ell-1).
\]
Indeed, relative to the first exact pair the last one has indices increased by \(b(\ell-1),a(\ell-1)\). For the largest difference, \(i=k,j=1\), the first pair's \(j\) is at most \(k-a(\ell-1)\); for the smallest difference interchange roles.

Each prime power dividing \(M\) divides both members of some pair, hence also its difference. If it exceeds \(S\), this pair must be exact and the power divides \(v\) since \((a,b)=1\). Therefore
\[
 M\mid J_S\binom z\ell .
\]
Indeed \(S\ge k-1\ge\ell\), and for every prime power \(q>S\) dividing \(M\), the number of multiples of \(q\) in the \(\ell\) consecutive \(v\)'s exceeds \(\lfloor\ell/q\rfloor=0\). Each such power contributes one to the corresponding binomial valuation; all other contributions are nonnegative.

Since \(z\le(m+k)/a\le m\), we obtain
\[
 m^k\le(k-1)!\,M\le e^{1.04S}\frac{(k-1)!}{\ell!}m^\ell
 \le e^{1.04S} k^{k-1-\ell}m^\ell .
\]
In particular \(\log(m/k)<1.04 S/(k-\ell)\). When \(b\ge2\),
\(S=(a+b)(k-\ell)+(a+b-ab)(\ell-1)\le(a+b)(k-\ell)\).
When \(b=1,\ m\ge100k\), necessarily \(a=2\), so \(S/(k-\ell)\le4\).

## 2. All heights for small slopes

If \(a+b\le11\), the preceding inequalities give \(m/k<e^{11.44}<93000\) (also trivial if \(m<100k\)). By [Axler, Theorem 1.2, n=3](https://arxiv.org/pdf/2203.05917#page=2), for \(m\ge17051708\) there is a prime
\[
 m<p\le m\left(1+\frac{0.048669}{(\log m)^3}\right)<m+m/93000<m+k.
\]
Such a prime cannot divide the earlier LCM.

The companion **verify_677_alignment.cpp** treats \(3\le m<17051708\). It sieves the smallest prime factor and largest prime-power divisor of each integer through 17052708. For each \(m\), restrict \(3\le k\le m\) to those lengths ending strictly before the first prime greater than \(m\). If \(m<100k\), test every disjoint earlier start. Otherwise take the later terms \(y\) with largest prime-power divisor \(>11(k-1)\). Each of them must occur in an exact pair by Section 1, so \(a\) divides their gcd. Try all coprime \(a>b\ge1,\ a+b\le11\) passing this test; with no such terms the gcd is taken as zero. If there is a forced term \(y\), any one suffices; otherwise try every later \(y\) divisible by \(a\). For a witness the earlier start is \(n=by/a-i,\ 1\le i\le k\). Compare LCMs exactly by testing whether each primary factor of every term in either block has a multiple in the opposite block. No hash or probabilistic test is used. The run gave:

    First bounding prime 17051887
    Max k 179; windows 186998502; broad 1326; narrow survivors 293; tests 844970; passed initial filter 52369; no collisions.

This also excludes every collision with \(m<100k\): the larger heights in that range are already impossible by Axler. If an earlier term equals \(c p^e\), match a later multiple of \(p^e\); the reduced denominator \(b\) divides \(c\). For \(c\le3\), we have \(a<3b\), hence \(a+b\le11\). For a later term \(c p^e\) we instead have \(a\mid c\), so \(c\le6\) gives \(a+b\le11\). Both are impossible.

## 3. A forbidden neighborhood of every fixed rational slope

For arbitrary coprime \(a,b>0\) put \(X=2n+k+1,\ Y=2m+k+1,\ s=(a+b)(k-1)+1,\ T=|aX-bY|/2\). If \(T\le(s-1)/2\), the differences need not attain zero, but all have modulus at most \(s-1\). Unless there is an exact pair, \(M\mid J_{s-1}\); the product lower bound then gives \(\log(m/k)\le1.04(a+b)\). With an exact pair Section 1 gives \(\log(m/k)\le1.04\max(4,a+b)\) when \(m\ge100k\).

Thus if \(\log(m/k)>1.04\max(4,a+b)\) and \(m\ge100k\), necessarily \(T>(s-1)/2\). Every maximal prime power of \(M\) now divides one of the \(s\) positive consecutive integers centered at \(T\) (take absolute differences). Hence \(M\) divides their LCM. A length-\(s\) LCM ending at \(Z=T+(s-1)/2\) divides \(J_s\binom Zs\), by the same valuation argument as before. It follows that
\[
 (m/k)^k\le M\le(e^{2.04} Z/s)^s,\qquad
 |aX-bY|> e^{-2.04}s(m/k)^{k/s}
\]
since \(Z<2T\). For \(a=b=1\) this yields \(m-n\gg\sqrt{km}\) without any height condition: below the fixed threshold for \(m/k\) use \(m-n\ge k\). These are restrictions on an individual possible collision, not a proof that every pair is excluded.
