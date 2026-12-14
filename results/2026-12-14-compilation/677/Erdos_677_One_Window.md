# Erdős #677: all high solutions of one product equation occupy one log-height window

**Partial, not a first-point bound.** For \(k\ge3\), let \(a,b\) be coprime positive integers with \(a<b\) both dividing \(\mathrm{lcm}(1,\ldots,k)\). Put \(X=2n+k+1,\ Y=2m+k+1,\ F(Z)=\prod_{i=1}^k(Z+2i-k-1)\). There are effective absolute constants \(C,C'\) such that for any two solutions with \(0\le n<m\) of
\[
 P(X,Y)=aF(Y)-bF(X)=0,\qquad X_2>X_1,\qquad \log X_1\ge C k^2\log(2k),
\]
we have \(\log X_2\le C'k\log X_1\).

In particular this applies to every pair of equal-LCM collisions of one fixed length and product ratio. The ratio condition follows by counting excess multiples: for each prime power below \(k\) the count of multiples in a block in excess of one, truncated below at zero, varies by at most one; larger powers give no excess. The result bounds the last height relative to the first high point, not absolutely. It uses two-point Thue–Siegel interpolation with a conic in the second point and a bounded-size Wronskian in the first.

## Coordinates and sizes

Write \(r=b/a\). Chebyshev gives \(\log(ab)=O(k)\). The curve is absolutely irreducible by [Rakaczki, Theorem 4](https://www.impan.pl/shop/en/publication/transaction/download/product/83210#page=4), after an affine change of variables to falling factorials; the ratio is positive and not one, and the additive shift is zero. At each of its \(k\) distinct points at infinity use \(t=1/X\) and
\[
 Y/X=W_\rho(t)=\rho+c_\rho t^2+e_\rho t^4+O(t^6),\qquad
 \rho^k=r,\qquad
 c_\rho=\frac{\sum_i(2i-k-1)^2}{2k}(\rho^{-1}-\rho)\ne0.
\]
The parity and coefficient follow on substituting in the equation. Positive large solutions use the positive root, by monotonicity for \(Y>k\).

Here are uniform height details used below. Let \(V=W_\rho/\rho\). With \(h_i=2i-k-1\),
\[
 \prod_i(V+h_i\rho^{-1}t)=\prod_i(1+h_it),\quad V(0)=1.
\]
On \(|V-1|=1/(10k)\) we have \(|V^k-1|\ge 1/10-(e^{1/10}-1-1/10)>0.09\). For \(|t|\le1/(1000k^2)\) the perturbations of the two products from \(V^k,1\) total less than \(0.01\) by the binomial bound. Rouché gives one simple analytic root there, and \(|W_\rho|\ll1\) uniformly. Cauchy thus bounds coefficients of \(W_\rho^j\) through order \(O(d)\) by \(\exp(O(d\log(2k)))\) for \(j=O(d)\).

Before reduction of powers of \(\rho\), the coefficient of \(t^\ell\) in \(V\), \(\ell>0\), is a polynomial in \(\rho^{-1}\) of degree at most \(\ell\) with denominator dividing \(k^{2\ell-1}\). Indeed isolate \(k(V-1)\); each remaining term either contains at least two factors of \(V-1\) or carries a positive power of \(t\), so recursion proves the assertion. Consequently products of a bounded number of these power series, or powers with exponent \(O(d)\), through order \(O(d)\), reduce in the basis \(1,\rho,\ldots,\rho^{k-1}\) with a common denominator of log-size \(O(d\log(2k))\) for \(d\ge k\). Reduction uses only \(O(1+d/k)\) powers of \(a,b\) because the unreduced exponents are \(O(d)\). The same estimates hold on multiplying by bounded powers of \(\rho,c_\rho,e_\rho,1/c_\rho\): use
\[
 (1-\rho^2)^{-1}=\frac{1+\rho^2+\cdots+\rho^{2k-2}}{1-r^2}.
\]
Each such multiplier has magnitude at most \(\exp(O(k))\) at every embedding. Coefficient magnitudes after reduction follow from the values at the \(k\) roots by discrete Fourier inversion on the circle of radius \(r^{1/k}\ge1\). This argument works even when \(T^k-r\) is reducible.

## Interpolation

Set \(L_i=\log X_i,\ \theta=L_2/L_1\), and suppose \(\theta\ge10^5 k\). Put \(d=\lfloor3\theta\rfloor\). Seek an integral polynomial \(G(X,Y,Z,T)\) of total degree at most \(d\) in the first pair, degree in \(Y\) below \(k\), and total degree at most two in the second pair. At a cusp \(\rho\) use the following basis of conics in \((Z,T)\), putting \(U=T-\rho Z\):
\[
 Z^2,\quad Z,\quad 1,\quad U,\quad U^2,\quad
 ZU-c_\rho-(e_\rho/c_\rho^2)U^2 .
\]
It is a basis by a triangular change. Its values on the branch \(T=Z W_\rho(1/Z)\) have orders of growth bounded respectively by \(Z^j\) for \(j=2,1,0,-1,-2,-4\), with constants \(\exp(O(k\log(2k)))\); the last bound uses cancellation of the constant and \(Z^{-2}\) terms.

For each of the first five basis vectors, write \(A_{\rho,j}(X,Y)\) for its coefficient in \(G\). Impose vanishing through orders strictly below
\[
 m_j=\lceil d+j\theta+d/10\rceil
\]
on \(t^d A_{\rho,j}(1/t,W_\rho(t)/t)\) at zero, simultaneously at every cusp. Each order gives at most \(k\) rational linear equations by the preceding basis reduction. There are at most \(k(5.5d+5)\) such equations versus \(6k(d+1-(k-1)/2)\) unknowns. Their gap is \(\gg kd\), and integral matrix entries after clearing denominators have log-size \(O(d\log(2k))\). The elementary pigeonhole form of Siegel's lemma thus gives a nonzero integral \(G\) with coefficient log-height \(O(d\log(2k))\): count images of coefficient vectors in a box of side \(\exp(C_1d\log(2k))\) for a sufficiently large absolute \(C_1\).

## An integer jet at the first solution

Fix \((Z,T)=(X_2,Y_2)\), and take the positive analytic branch at the first solution. For complex \(x\) with \(|x-X_1|\le X_1/2\), write \(y(x)=xW_\rho(1/x)\). Cauchy's estimate for the power series with the above vanishing and the conic bounds give
\[
 |G(x,y(x),X_2,Y_2)|
 \le \exp(O(d\log(2k))) X_1^{-d/10}.
\]
Indeed each first-five exponent is \(d-m_j+j\theta\le-d/10\) and the last is \(d-4\theta\le-d/10\). Replacing \(X_1\) by \(|x|\) costs \(\exp(O(d))\).

For \(j\ge1\), the coefficient of \(u^j\) in the Taylor series at \(x=X_1+u\) becomes an integer after multiplication by \(P_Y(X_1,Y_1)^{2j-1}\). This follows by expanding \(P(X_1+u,Y_1+v)\) in integral coefficients and recursively solving for \(v\), as in the denominator argument above; the same denominator bound holds under polynomial substitution. The constant term is already integral. Since \(0<|P_Y(X_1,Y_1)|\le\exp(O(k\log(2k)))X_1^{k-1}\), the Cauchy coefficient bound on that disk forces every coefficient for \(0\le j\le J=\lfloor d/(100k)\rfloor\) to vanish when \(L_1\ge Ck^2\log(2k)\) with \(C\) large enough. Indeed the logarithm of the cleared upper bound is at most \(O(d\log(2k))-(d/10-2kJ)L_1<0\).

## Wronskian and multiplicity

Take a basis \(B_1,\ldots,B_s\), \(1\le s\le6\), of the coefficient polynomials in the first pair (with respect to the six ordinary monomials in the second pair), selected from among them. After multiplication by a nonzero integer of log-size \(O(d\log(2k))\), we may write
\[
 \text{const}\cdot G=\sum_{i=1}^s B_i(X,Y) H_i(Z,T)
\]
with nonzero integral conics \(H_i\), of degrees at most two and log-heights \(O(d\log(2k))\), by Cramer's rule on a minor of size at most six. No \(H_i\) vanishes at \((X_2,Y_2)\): the resultant in \(T\) with \(P(Z,T)\) is nonzero by irreducibility and \(k\ge3\), and has log-height \(O(kd\log(2k))\) by the Sylvester determinant. Its possible positive roots have logarithm \(O(kd\log(2k))\), whereas \(L_2=\theta L_1\) exceeds this bound.

Put \(\mathcal D=P_Y\partial_X-P_X\partial_Y\) and
\[
 R(X,Y)=\det(\mathcal D^{j} B_i)_{0\le j<s,\,1\le i\le s}.
\]
The \(B_i\) are independent even over \(\mathbf C\) on the curve: they are independent polynomials and have \(Y\)-degree below \(k\). Hence the Wronskian is nonzero on the curve, since on a smooth local branch \(\mathcal D=P_Y\,d/dX\), and independent convergent series have nonzero Wronskian in characteristic zero (change basis to distinct initial orders). The jets above give a nonzero constant linear combination of its columns vanishing to order at least \(J+1-(s-1)\ge J-4\) at the first point. Thus \(R\) vanishes to that order there.

The polynomial \(R\) has total degree \(O(d)\), \(Y\)-degree \(O(k)\), and coefficient log-height \(O(d\log(2k))\), since the number of differentiations and products is bounded. Therefore \(R_0(X)=\mathrm{Res}_Y(P,R)\) is a nonzero integral polynomial of log-height \(O(kd\log(2k))\). Its order at \(X_1\) is at least \(J-4\) by the polynomial Bézout identity for the resultant evaluated on the analytic branch. Divide away any power of \(X\) from \(R_0\). The resulting nonzero integer constant coefficient is divisible by \(X_1^{J-4}\), because the monic factor \((X-X_1)^{J-4}\) divides over the integers. Thus
\[
 (J-4)L_1\ll kd\log(2k),\qquad L_1\ll k^2\log(2k).
\]
Increasing \(C\) gives the contradiction, and proves the claimed window with \(C'=10^5\).
