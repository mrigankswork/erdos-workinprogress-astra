# Erdős #677: a uniform cross-gcd restriction for every length

**Partial result, not a resolution.** For an integer \(k\ge2\) write
\(M_k(n)=\operatorname{lcm}(n+1,\ldots,n+k)\) and \(P_k(n)=\prod_{i=1}^k(n+i)\).
Suppose \(0\le n<m\) and \(M_k(n)=M_k(m)\). Put \(L=\log(n+1)\).
There is an effective absolute constant \(C\) such that for every \(1\le i,j\le k\),
\[
  \frac{L}{k}-Ck\sqrt{L+1}\ \le\ \log\gcd(n+i,m+j)
   \ \le\ \frac{L}{k}+Ck^2\sqrt{L+1}.
\]
Thus for \(L\gg k^4\) with sufficiently large constant, every cross-gcd is at least \((n+1)^{1/(2k)}\). For \(k=o(L^{1/6})\) all cross-gcd logarithms are simultaneously \((1+o(1))L/k\). No disjointness hypothesis is needed.

This extends the local-branch method of [Julsgaard, Proposition 10.2](https://aixiv.online/pdf/2612.03214#page=23) beyond length seven. The quantitative dependence on \(k\) is central here. The note does not claim priority or improve his explicit numerical seven-term cutoff.

## 1. Uniform local coordinates

Write \(P_k(m)/P_k(n)=b/a>1\) in lowest terms. Both \(a,b\) divide \(\operatorname{lcm}(1,\ldots,k)\). Indeed for each prime \(p\), the valuation of \(P_k(n)/M_k(n)\) is the sum over positive powers \(p^e\) of the excess over one of the number of multiples in the block, with negative excess replaced by zero. Each summand vanishes for \(p^e\ge k\) and its variation between two blocks is at most one. Hence \(\log(ab)=O(k)\) by the standard Chebyshev bound, and \(m+1\ll n+k\) by comparing products.

Fix \(i,j\). Write \(z=n+i,\ w=m+j\), and
\(F_r(T)=\prod_{h=1}^k(T+h-r)\), \(u_r=F_r'(0)=(-1)^{r-1}(r-1)!(k-r)!\).
Then
\[
 P(Z,W)=aF_j(W)-bF_i(Z),\qquad P(z,w)=0 .
\]
This curve is absolutely irreducible by [Rakaczki, Theorem 4](https://www.impan.pl/shop/en/publication/transaction/download/product/83210#page=4), after translations to falling factorials: equal lengths, additive constant zero and positive ratio different from one avoid all exceptions.

The formal solution \(W=r(Z)\) through the origin satisfies
\[
 r(Z)U_j(r(Z))=\lambda Z U_i(Z),\qquad
 U_d(T)=\prod_{h\ne d}(1+T/(h-d)),\qquad
 \lambda=bu_i/(au_j).
\]
Write \(\lambda=A/B\) in lowest terms with \(B>0\), and take \(D=B\operatorname{lcm}(1,\ldots,k)\). Since \(u_i/u_j\) is a signed ratio of binomial coefficients in row \(k-1\), \(\log D+\log(1+|\lambda|)=O(k)\).
For every \(\ell\ge1\), \([Z^\ell]r\) belongs to \(D^{-\ell}\mathbb Z\) and has magnitude at most \(\exp(O(k\ell))\). Here are details verifying both bounds.

* Set \(J=\operatorname{lcm}(1,\ldots,k)\) and \(r(DX)=J V(X)\). Then \(V U_j(JV)=A X U_i(DX)\) has integral coefficients and linear coefficient one on the left. Coefficient recursion gives \(V\in\mathbb Z[[X]]\).
* On \(|W|=1/(8k)\) the modulus of \(WU_j(W)\) is at least \(1/(16k)\) by the reverse triangle inequality on each factor. For \(|Z|\le1/(100k(1+|\lambda|))\) the right side has modulus less than \(1/(16k)\). Rouché gives a unique simple root inside that circle, varying holomorphically. Cauchy's estimate proves the magnitude bound.

## 2. A low-height auxiliary polynomial

Let \(t\ge2\) be an integer, \(N=tk^2,\ s=(t-1)k\). Define
\[
 Q(Z,W)=a\frac{F_j(W)-F_j(r(Z))}{W-r(Z)}.
\]
This is a polynomial in \(W\) of degree \(k-1\) with formal-series coefficients in \(Z\); its leading \(W\)-coefficient is \(a\). A coefficient at \(Z^\ell\) for \(\ell<N\) has denominator dividing \(D^\ell\) and absolute value \(\le\exp(O(kN))\). Indeed expand the divided difference of each monomial; the coefficients of \(F_j\) are \(\exp(O(k\log k))\), and powers of the zero-constant-term series \(r\) contribute at most \(2^\ell\) compositions with sizes bounded as above.

Choose a nonzero integer polynomial \(g(Z)\) of degree \(<N\), and write
\[
 H(Z,W)=D^N [g(Z)Q(Z,W)]_{Z^{<N}},
\]
where the bracket discards powers of \(Z\) at least \(N\). Require \(\deg_{\rm total}H\le N-s\). In the coefficient of \(W^\ell\) there are \(s+\ell-1\) required zeros, so there are at most
\[
 R=k(s-1)+k(k-1)/2\le N-k^2/2
\]
homogeneous integer equations in \(N\) unknowns. Their coefficient heights are \(\exp(O(kN))\). Pigeonholing vectors with entries \(0,\ldots,U\) against their images (at most \((2N U\exp(O(kN))+1)^R\) possibilities) gives a nonzero solution of log-height \(O(kN^2/k^2)=O(t^2k^3)\). Thus \(H\) is integral of log-height \(O(t^2k^3)\) and nonzero, since its leading \(W\)-coefficient is \(aD^N g(Z)\).

Since \(\deg_W H<k\), the resultant \(\operatorname{Res}_W(P,H)\) is a nonzero integer polynomial in \(Z\). Its coefficient log-height is \(O(t^2k^4)\): the Sylvester matrix has fewer than \(2k\) rows and each entry has coefficient \(\ell^1\)-norm at most \(\exp(O(t^2 k^3))\). Cauchy's root bound implies that if \(H(z,w)=0\) then \(\log z\le C_0t^2 k^4\), for an effective absolute \(C_0\).

## 3. Denominators at the integer point

Assume \(L>C_0t^2 k^4\), increasing the absolute constant if necessary. Then \(H(z,w)\ne0\), and \(w=O(z)\) since \(n\gg k\). With \(r_N=[r]_{Z^{<N}}\), the identity
\[
 D^N\{(W-r_N(Z))H(Z,W)-D^N g(Z)P(Z,W)\}\in Z^N\mathbb Z[Z,W]
\]
follows by the defining truncation and \(P(Z,r(Z))=0\). The outer \(D^N\) clears every denominator of \(r_N\).

At a prime \(p\) set \(e=v_p(z), f=v_p(w), d=v_p(D)\). If \(e>d\) and \(f<e-d\), then \(v_p(r_N(z))\ge e-d\) termwise and consequently \(v_p(w-r_N(z))=f\). The displayed identity gives \(v_p(H(z,w))\ge N(e-d)-f\ge N(e-f-d)\). Otherwise \(e-\min(e,f)-d\le0\). It follows in both cases that
\[
 (z/\gcd(z,w))^N\mid D^N H(z,w).
\]
On the other hand, \(|H(z,w)|\le z^{N-s}\exp(O(t^2k^3))\) by its degree, height, and \(w=O(z)\). Hence
\[
 \log\gcd(z,w)\ge \frac{s}{N}\log z-O(tk)
 \ge (1-1/t)L/k-O(tk).
\]
For \(L\) sufficiently large compared with \(k^4\), take \(t=\lfloor c\sqrt L/k^2\rfloor\) with sufficiently small absolute \(c>0\). This proves the lower bound; otherwise enlarge the absolute constant and use \(\gcd(z,w)\ge1\).

Finally \(\prod_{j=1}^k\gcd(z,m+j)\mid z(k-1)!\), since the total valuation outside the term of maximal valuation is bounded by \(v_p((k-1)!)\) prime by prime (count excess multiples of each prime power). Applying the lower bound to all but the target column proves the upper bound.

## Consequences and limitation

For odd \(k\), take the centers \(X=n+(k+1)/2,\ Y=m+(k+1)/2\) and \(\rho=(b/a)^{1/k}\). For \(L\gg k^4\) the reduced denominator \(q\) of \(Y/X\) satisfies \(q\le X^{1-1/(2k)}\). Pairing symmetric offsets in the product gives \(|\rho-Y/X|\ll k^2/X^2\), hence \(\ll k^2 q^{-2-2/(2k-1)}\). This supplies a superquadratic approximation for every sufficiently large odd-length collision; it does not provide a usable effective irrationality measure to exclude such approximations. In particular, nothing here establishes the nonexistence of all collisions.

