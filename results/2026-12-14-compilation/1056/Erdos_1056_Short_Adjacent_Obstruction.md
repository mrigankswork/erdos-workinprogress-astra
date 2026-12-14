# Erdős #1056: short adjacent product-one intervals are rare

A pair consists of two adjacent nonempty intervals of integers, each with product 1 modulo the same prime. Their combined length is the number of integers in their union. The literal convention allows a singleton.

**Theorem.** Let the two lengths be \(r,s\), with \(d=r+s\). Then
\[
 \log p\le rs\log d+\min(r,s)\log2.
\]
In particular, every such pair for a large prime has combined length at least
\[
 (2\sqrt{2}-o(1))\sqrt{\frac{\log p}{\log\log p}}.
\]
For \(x\ge3\), the number of primes \(p\in[x,2x]\) admitting a pair of combined length at most \(Y\ge2\), with unrestricted starting integer, is
\[
 \ll \frac{Y^4\log(2Y)}{\log x}.
\]
Consequently, for any fixed \(A>1/4\), almost all primes \(p\) have no such pair of combined length at most \(p^{1/4}/(\log p)^A\). This bounds how short a witness can be. It does not resolve [Erdős #1056](https://www.erdosproblems.com/1056), guarantee the existence of long witnesses, or assert priority.

## The two adjacent interval polynomials have no common complex root

After translating the variable, the sets of shifts are \(0,\ldots,r-1\) and \(r,\ldots,r+s-1\). A common root of the two monic interval polynomials formed by subtracting 1 from each product would give both products equal to 1 over the complex numbers. If either side is a singleton, the root is integral. Every factor of the other product is then a nonzero integer of absolute value 1. An interval of length at least two cannot consist of such integers: the only possibility would be to contain both \(-1\) and \(1\), and the interval would then also contain zero. Two distinct singleton shifts have distinct roots.

Suppose both lengths are at least two. Each block needs a term of modulus at most 1. The two unit disks for such terms correspond to shifts whose distance is at least one. At distance more than two they are disjoint; at distance exactly two they intersect only at the real midpoint. The intermediate shift belongs to one of the adjacent blocks and would give a zero factor there, which is impossible. Thus the selected terms must be adjacent endpoints. Write their values as \(-u+iv\) and \(1-u+iv\), where \(0<u<1\). These strict bounds follow from the intersection of the two closed disks: at an endpoint of the allowable real coordinates the imaginary part would be zero and one term would vanish.

The right factors have strictly positive real parts. The modulus-one condition gives \(|v|\le (s-1)!^{-1}\), since the first factor has modulus at least \(|v|\) and the others have moduli at least \(1,2,\ldots,s-1\). If \(v\ne0\), their arguments have the same nonzero sign and the sum of the absolute arguments is less than
\[
 \frac{\pi}{2}+|v|\sum_{j=1}^{s-1}\frac1j
 \le \frac{\pi}{2}+1<\pi,
\]
using \(H_t\le t!\) for \(t\ge1\). Their product cannot be positive real. Thus \(v=0\).

For real \(u\), put \(G_m(t)=t(t+1)\cdots(t+m-1)\). The modulus equations read \(G_r(u)=G_s(1-u)=1\). The unique \(a_m\in(0,1)\) with \(G_m(a_m)=1\) decreases strictly with \(m\ge2\). The value \(a_2=(\sqrt5-1)/2\) lies between \(0.6\) and \(0.625\), and \(a_3<0.35\) by substitution. Thus \(a_r+a_s>1\) if \(r=s=2\), and it is less than 1 otherwise. This contradicts \(a_r+a_s=1\).

## Resultant bound and prime count

The integer resultant of the two monic polynomials is nonzero and is divisible by \(p\) whenever they share the starting-residue root modulo \(p\). At any complex root of the left polynomial, a left factor has modulus at most 1. Every right factor has modulus at most \(d\) by the triangle inequality. The right polynomial therefore has modulus at most \(d^s+1\le2d^s\) there. Taking the product over the \(r\) roots gives \(2^r d^{rs}\); exchanging the polynomials gives \(2^s d^{rs}\). This proves the explicit inequality. Since \(rs\le d^2/4\), inversion gives the stated lower bound on \(d\).

For each pattern its resultant has at most \(\log|\mathrm{Res}|/\log x\) prime divisors in \([x,2x]\). There are \(\ll Y^2\) length patterns with \(r+s\le Y\); each has \(\log|\mathrm{Res}|\ll Y^2\log(2Y)\). The count follows. More precisely, their ordered length products sum to
\[
 \sum_{r,s\ge1,\,r+s\le Y}rs=\binom{\lfloor Y\rfloor+2}{4}.
\]
At \(Y=c(x/\log x)^{1/4}\) for fixed \(c>0\), the prime count is therefore at most \((c^4/96+o(1))x/\log x\). The \(\min(r,s)\log2\) terms are lower order. Taking instead \(Y=(2x)^{1/4}/(\log x)^A\) with \(A>1/4\) gives \(o(x/\log x)\). The prime number theorem and summing over dyadic segments imply the relative-density version among primes.

For a chain of \(K\) adjacent product-one intervals, apply the pair bound to \(\lfloor K/2\rfloor\) disjoint pairs. This multiplies the lower bound on the combined length by \(\lfloor K/2\rfloor\). It still gives no bound on \(K\) independent of \(p\).

