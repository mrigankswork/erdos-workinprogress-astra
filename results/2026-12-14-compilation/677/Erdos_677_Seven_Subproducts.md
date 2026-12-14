# Erdős #677 at length seven: every equal-count subproduct has full radical degree

**Theorem.** Assume the finite exclusion in [Julsgaard, Theorem 10.4](https://aixiv.online/pdf/2612.03214#page=24). Let \(X=n+4\), \(Y=m+4\) be the centers of a hypothetical equal-LCM pair with \(m\ge n+7\), \(n\ge0\). Choose **any** subsets \(A,B\subseteq\{-3,-2,\ldots,3\}\) with \(2\le|A|=|B|=h\le6\), not necessarily consecutive. Put \(P_A(U)=\prod_{i\in A}(U-i)\). Then
\[
 \left[\mathbf Q\left(\left(\frac{P_B(Y)}{P_A(X)}\right)^{1/h}\right):\mathbf Q\right]=h. \tag{1}
\]
The root is taken positive. In particular **none of the 1,715 ratios for an even number of entries is a rational square**, and no three- or six-entry ratio is a rational cube. This restriction concerns a single possible collision, not the separation between two collisions. It does not exclude the case in which all these degree constraints hold.

The whole seven-entry ratio already has degree seven in this sense by its small nonzero valuations. The number of proper equal-count selections covered by (1) is \(\sum_{h=2}^6\binom7h^2=3381\).

## 1. The grid forces small numerator and denominator after extracting a root

Write \(F(U)=\prod_{i=-3}^3(U-i)\). As in the companion **Erdos_677_Seven_ABC_Threshold.md**, we have
\[
 L=\log_2 X>2^{27},\qquad X<Y<2X,\qquad
 \frac{F(Y)}{F(X)}=r=\frac ba,\quad 1\le a<b\le60,\quad (a,b)=1,
\]
with \(a,b\) divisors of 60. In fact the companion's explicit estimate (1) applies uniformly to **every** pair of offsets:
\[
 \gcd(X-i,Y-j)>X^{0.1404}\qquad(-3\le i,j\le3). \tag{2}
\]
To check the extension beyond the four displayed cells there, replace the two chosen offsets in that proof by \(-i,-j\). Every nonzero root difference still has absolute value at most six and divides 60. The derivative ratio remains a signed ratio of binomial coefficients in row six, all at most 20, so the numerator and denominator bounds 1200 used there are unchanged. All analytic, integer coefficient, resultant and truncation estimates use only these bounds and the same degrees. Thus the same proof with \(N=2100\), \(s=295\) gives (2), with no change in threshold.

Let \(G=\gcd(P_A(X),P_B(Y))\). For each prime \(p\), at most one chosen term on each side can have valuation greater than \(v_p(60)\), since the difference between any two on that side divides 60. Thus all but at most one of the \(h^2\) cell minimum valuations are at most \(v_p(60)\), and the exceptional minimum is at most \(v_p(G)\). Consequently
\[
 G\ge 60^{-h^2}\prod_{i\in A,j\in B}\gcd(X-i,Y-j)
 > 60^{-h^2} X^{0.1404 h^2}.
\]
If (1) fails, some \(d>1\) dividing \(h\) has \(P_B(Y)/P_A(X)=(u/v)^d\) with coprime positive integers \(u,v\). Indeed taking norms of the positive \(h\)-th root shows that \(h\) divides its field degree times each valuation of the ratio, so if the degree is smaller than \(h\) those valuations have a common divisor greater than one with \(h\). Now
\[
 \max(u,v)\le ((3X)^h/G)^{1/d}
 <2^{114} X^{0.877}. \tag{3}
\]
Here \((h-0.1404 h^2)/d\le0.8768\) for the listed \(h,d\), worst at \(h=4,d=2\). The strict saving below exponent one is essential.

## 2. Polynomial parts must then agree exactly

Put \(s=h/d\le3\), \(M=d^s s!\le1296\), and define
\[
 H_A(z)=\prod_{i\in A}(1-iz)^{1/d},\qquad
 Q_A(U)=U^s\sum_{j=0}^{s}[z^j]H_A(z)\,U^{-j},
\]
with the branches equal to one at zero. Define \(H_B,Q_B\) similarly. Each coefficient of \(M Q_A\) or \(M Q_B\) is an integer by the binomial expansion: denominators through order \(j\) divide \(d^j j!\). On \(|z|=1/6\), the absolute values of the functions \(H\) are at most \(2^6\), so the coefficient of order \(j\) is at most \(64\cdot6^j\) in modulus. For \(U\ge12\) the tail gives
\[
 |P_A(U)^{1/d}-Q_A(U)|\le 128\cdot6^4/U<2^{18}/U,
\]
and likewise for \(B\). Since \(vP_B(Y)^{1/d}=uP_A(X)^{1/d}\), (3) yields
\[
 |M(vQ_B(Y)-uQ_A(X))|<2^{144}X^{-0.123}<1.
\]
This integer is zero. Raising to the power \(d\) and using the original ratio thus yields
\[
 \frac{N_A(X)}{P_A(X)}=\frac{N_B(Y)}{P_B(Y)},\qquad
 N_A=(M Q_A)^d-M^d P_A,\quad N_B=(M Q_B)^d-M^d P_B . \tag{4}
\]

## 3. The first nonzero terms contradict septic irrationality

Neither \(N\) vanishes identically because each \(P\) has distinct roots and \(d>1\). Their degrees are less than \(h\) by leading-term cancellation. Let \(\ell_A=h-\deg N_A\) and \(c_A\) the leading coefficient of \(N_A\), and use the same conventions for \(B\). Thus \(1\le\ell_A,\ell_B\le6\), and \(c_A,c_B\) are nonzero integers. By the coefficient bound above the sum of absolute coefficients of \(Q_A\) is less than \(2^{16}\); that of \(P_A\) is at most \(4^6\). Hence the coefficient sum norm of each \(N\) is below \(2^{164}\). For \(U\ge 2^{20}\) we obtain
\[
 \left|U^{\ell_A}\frac{N_A(U)}{P_A(U)}-c_A\right|<2^{180}/U
\]
by dividing numerator and denominator by their respective leading powers: the numerator differs from \(c_A\) by at most \(2^{164}/U\), and the denominator from one by at most \(2^{12}/U\). The same applies to \(B\).

If \(\ell_A\ne\ell_B\), the two sides of (4) cannot agree since \(X<Y<2X\) and \(X>2^{2^{27}}\). Indeed the side with smaller exponent has modulus at least \((2X)^{-\min(\ell_A,\ell_B)}/2\) and the other at most \(2^{165}X^{-1-\min(\ell_A,\ell_B)}\). If the exponents agree at \(\ell\), then
\[
 |c_A(Y/X)^\ell-c_B|<2^{188}/X .
\]
For \(\rho=r^{1/7}<2\), pairing the offsets in \(F\) gives \(1-14/U^2\le F(U)/U^7\le1\) for \(U\ge4\). Hence \(0<\rho-Y/X<2^{12}/X^2\) by taking seventh powers and using \(Y/X>1\). We conclude
\[
 |c_A\rho^\ell-c_B|<2^{200}/X.
\]
Yet \(\rho^\ell\) is irrational: at least one valuation of \(r\) is nonzero and prime to seven, and \(1\le\ell\le6\). Therefore \(c_A^7 r^\ell-c_B^7\) is a nonzero rational of denominator dividing \(a^\ell\le60^6\), so has modulus at least \(2^{-36}\). Factoring the difference of seventh powers, with each base of modulus below \(2^{170}\), gives
\[
 |c_A\rho^\ell-c_B|\ge 2^{-36}/(7\cdot2^{1020})>2^{-1060}.
\]
This contradiction proves (1).

**Scope.** The proof is independent of a conjectural abc estimate. It uses only the cited finite exclusion and the companion elementary grid estimate, not the later abc step in that note. The argument does not force one of the forbidden subproducts to occur.
