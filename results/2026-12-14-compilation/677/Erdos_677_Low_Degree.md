# Erdős #677: excluding perfect-power ratios of low residual degree at all heights

**Theorem (finite exact certificate).** Let \(k\ge7\), \(P_k(n)=\prod_{i=1}^k(n+i)\), \(m\ge n+k\), \(n\ge0\). Suppose
\[
 P_k(m)/P_k(n)=b/a=(u/v)^d,\quad (a,b)=(u,v)=1,
 \quad d\ge2,\quad d\mid k,\quad h=k/d\le 100,
\]
and both \(a,b\) divide \(J_k/k\), where \(J_k=\operatorname{lcm}(1,\ldots,k)\). Then there is **no such pair**. In particular, this excludes every perfect-power ratio with exponent dividing the length for equal-LCM collisions at lengths \(7\le k\le200\), and additional cases out to length 891. The range concerns the residual degree \(h\), **not** a cutoff on the location of the blocks. No length-seven ratio is of this form. The theorem does not settle the full-degree cases or the unrestricted Erdős problem.

The companion analytic proof in **Erdos_677_Perfect_Power_Cutoff.md** supplies the Runge inequality used here. The bounded search is inspired by [Julsgaard, §3](https://aixiv.online/pdf/2612.03214#page=6), with an extra quadratic test derived below. For comparison, that preprint settles all lengths through six and gives a finite start bound for length seven. No novelty claim beyond the stated verification is needed.

An equivalent way to phrase the result for collisions is
\[
   [\mathbf Q((b/a)^{1/k}):\mathbf Q]\ \ge\ \min(k,101).
\]
For the positive real \(\alpha=(b/a)^{1/k}\), let \(D_*=\gcd(k,(v_p(b/a))_p)\). Then \(\alpha^{k/D_*}\) is rational. Conversely if \(f=[\mathbf Q(\alpha):\mathbf Q]\), taking norms of \(\alpha^k=b/a\) gives \(k\mid f v_p(b/a)\) for every prime, forcing \(k/D_*\mid f\). Thus the degree is exactly \(k/D_*\). The theorem excludes \(D_*>1\) and \(k/D_*\le100\) simultaneously.

## Enumerating the ratios

If the LCMs agree the reduced product ratio must have numerator and denominator dividing \(J_k/k\). Indeed for each prime power \(p^j\) the excess of the number of multiples over one, truncated at zero, contributes to the valuation of the product divided by the LCM. The excess never varies when \(p^j\ge k\) or \(p^j\mid k\), and otherwise varies by at most one. Thus the allowed absolute valuation difference is at most
\[
 e_p=\#\{j\ge1:p^j<k,\ p^j\nmid k\}=v_p(J_k/k).
\]
In particular \(2^d<k\) since \(b\ge2^d\) is divisible by some prime's \(d\)-th power. For \(h\le H\le100\) we have \(k\le dH\), so \(d\ge11\) is impossible (\(2^d/d\) increases). The verifier loops over \(7\le k\le10H\), \(2\le d\le10\) dividing \(k\), with \(k/d\le H\) and \(2^d<k\). For each prime \(p\le\sqrt k\), assign the exponent of \(p\) in \(u/v\) independently from \(-\lfloor e_p/d\rfloor\) through \(\lfloor e_p/d\rfloor\). Larger primes have \(e_p\le1\). Retain \(u>v\) and deduplicate by \((k,b,a)\), keeping the largest eligible \(d\). This is a superset, not an assumption that all exponent combinations are simultaneously realized by actual blocks.

Use doubled centers \(X=2n+k+1, Y=2m+k+1\) and
\[
 F(T)=\prod_{i=1}^k (T+2i-k-1),\quad
 \alpha=(u/v)^{1/h}.
\]
The program verifies \(2^h u<3^h v\) in every case. Since \(F(T)/T^k\) is strictly increasing for \(T>k-1\), the equation \(a F(Y)=bF(X)\) implies \(1+2k/X\le Y/X<\alpha<3/2\). Therefore \(X>4k\). By the companion Runge inequality, using \(D\le d^{2\lfloor h/2\rfloor}\le d^h\) there, we may take
\[
 X<\mathrm{cap}=k+2k u (2kd)^h<2^B
\]
where \(B\) is the bit length of the integer cap.

## A narrower approximation to the real branch

Write \(A_0=(k^2-1)/6\), \(A(t)=A_0(t-t^{-1})\). We use
\[
 \left| (\alpha X-Y)X-A(\alpha)\right|\le k^4/X^2. \tag{1}
\]
For \(T\ge2k\), put \(F(T)^{1/k}=T\exp(-f(T))\). Pairing opposite offsets \(j\) gives \(f(T)=-k^{-1}\sum_{j>0}\log(1-j^2/T^2)\), with sum over the positive offsets and \(\sum_{j>0} j^2=k A_0\). The logarithm series for \(0\le j^2/T^2\le1/4\) gives
\[
 0\le f(T)-A_0/T^2\le \tfrac23 k^2 A_0/T^4,\qquad
 f(T)\le\tfrac43 A_0/T^2 .
\]
The error of \(\exp(-f)\) from \(1-f\) is at most \(f^2/2\), so
\[
 |F(T)^{1/k}-(T-A_0/T)|\le k^4/(6T^3).
\]
Consequently \(\delta=\alpha X-Y>0\) differs from \(\alpha A_0/X-A_0/Y\) by at most \(2k^4/(3X^3)\), whence \(\delta\le 2k^2/(3X)\). Replacing \(1/Y\) by \(1/(\alpha X)\) costs at most \(A_0\delta/(\alpha XY)\le k^4/(9X^3)\) in this formula. This proves (1).

## Integer verifier

Set \(S=2^{2B+48}\), \(R=\lfloor\alpha S\rfloor\), \(r=R/S\), \(T=2^{18}\). The floor is computed by taking the integer \(h\)-th root of \(\lfloor u S^h/v\rfloor\). For every dyadic window \(L\le X<2L\), \(2k<L<\mathrm{cap}\), choose a reduced continued-fraction convergent \(p/q\) to \(r\) with \(1\le q\le L\). Specifically use the last one with denominator at most \(L/K\), where
\[
 K=2+\lfloor\sqrt{\lfloor A(r)\rfloor+1}\rfloor+\lfloor k^2/L\rfloor .
\]
Assertions check the Euclidean recurrence, that the rational expansion does not run out, and the determinant with the previous convergent. The specific choice of convergent is for speed only.

Write \(t=X/L\in[1,2)\), \(z=pX-qY\), and set
\[
 D=\lfloor(p-qr)LT\rfloor,\quad E=\lfloor qTA(r)/L\rfloor,\quad
 w=10+\lfloor qT k^4/L^3\rfloor .
\]
Then
\[
 |Dt^2-zTt+E|\le w. \tag{2}
\]
Indeed before the floors the left side is \((qT/L)|(rX-Y)X-A(r)|\). By (1) the contribution for \(\alpha\) is at most \(qTk^4/L^3\); replacing \(\alpha\) by \(r\) costs at most \((qT/L)(X^2+k^2)/S<1\) for a solution since \(q\le L\), \(X,k<2^B\), and \(A'\le k^2\) on \([1,\infty)\). The floors cost less than five more.

Dividing (2) by \(t\) gives integer search limits for \(z\) by enclosing \(zT\) in \([\min(D,2D)-w,\max(D,2D)+E+w]\); the verifier pads the truncating integer divisions by one. For \(D\ne0\) put \(J=|D|,\ c=\operatorname{sgn}(D)zT,\ \Delta=c^2-4DE\). Then
\[
 \Delta-4Jw\le(2Jt-c)^2\le\Delta+4Jw .
\]
Discard a negative upper bound. Otherwise round the square roots outwards using the floor square root of the nonnegative part of the lower bound and one more than the floor square root of the upper bound. Test both signs. For \(D=0\) use the linear inequality or the constant test directly. Square roots use a floating-point starting guess corrected by exact integer comparisons. A 128-bit signed intermediate handles discriminants, with checked small ranges for the other signed arithmetic. All unbounded arithmetic uses GMP.

Intersect the resulting rational intervals for \(X\) with \([L,2L)\), keeping every integer in the progression \(X\equiv p^{-1}z\pmod q\), using the preceding convergent for the inverse. Recover \(Y=(pX-z)/q\) exactly. Check parity, separation and the product equation modulo 65537, then exactly if necessary. Duplicated endpoints are harmless. The test does not assume either block has a special prime factor.

## Reproduction

Compile with assertions enabled:

    g++ -std=c++17 -O3 verify_677_low_degree.cpp -lgmpxx -lgmp -o /tmp/low677
    /tmp/low677 7
    /tmp/low677 50
    /tmp/low677 64
    /tmp/low677 100

Final lines:

    H=7 lengths=7 maxk=35 classes=13 windows=487 lines=3085 candidates=7 exact_checks=0 roots=0
    H=50 lengths=152 maxk=350 classes=1770 windows=566115 lines=6987939 candidates=7909 exact_checks=0 roots=0
    H=64 lengths=207 maxk=567 classes=3463 windows=1485042 lines=20875532 candidates=20364 exact_checks=0 roots=0
    H=100 lengths=352 maxk=891 classes=22147 windows=16904855 lines=307614136 candidates=248713 exact_checks=3 roots=0

For \(H=7\) the only lengths are 9, 10, 14, 15, 18, 21, 35. The proof excludes a first isolated solution in the indicated classes because the cap is unconditional and the verifier covers every smaller location, not just the relative spacing between two possible solutions.

**Independent check for \(H=7\).** Running `python verify_677_degree7_audit.py` uses ordinary Python integers and a broader sieve with no quadratic-window test or modular product filter. The estimate \(\delta\le 2k^2/(3X)\) above gives \(|rX-Y|X\le k^2\). The script checks \(qk\le L\) and \(|p-qr|L\le k\), so \(|pX-qY|\le 3k\) by the triangle inequality. It enumerates the entire corresponding progression in each window, then tests both block products exactly whenever this coarser inequality and the separation and parity checks hold. Output:

    H=7 classes=13 exact_products=53686 roots=0
