# Erdős #677, length seven: a first-point implication for explicit abc bounds

**Status: conditional exclusion, not a proof of the conjecture.** Assuming the finite exclusion in [Julsgaard, Theorem 10.4](https://aixiv.online/pdf/2612.03214#page=24), any length-seven counterexample yields coprime positive integers
\[
 A+B=C,\qquad C>2^{536870840},\qquad C>\operatorname{rad}(ABC)^{9/8}.
\]
Consequently *even the restricted assertion* \(C\le\operatorname{rad}(ABC)^{9/8}\) for the triples below in this height range would settle length seven. This is a numerical threshold, not the assertion that there exists an unspecified or much larger threshold. Neither qualitative abc nor an effective abc estimate whose threshold exceeds this one proves the required assertion. No priority claim is made.

## 1. Explicit control of four cross-gcds

For clarity the adjacent case \(m=n+7\) needs no external finite search. Every maximal prime power of the common LCM divides a positive difference at most 13, so the LCM divides \(\operatorname{lcm}(1,\ldots,13)=360360\). For \(n\ge8\) the later block alone has LCM at least \(16^7/6!>360360\), since the excess valuation of its product over the LCM is at most \(v_p(6!)\) at each prime by counting multiples of each prime power. For \(2\le n\le7\) the later block includes 16, impossible, and for \(n=0,1\) only the later block contains a multiple of 13.

As in [Julsgaard, §§10.1–10.3](https://aixiv.online/pdf/2612.03214#page=22), let \(X=n+4,\ Y=m+4,\ m\ge n+7\) be the two centers of blocks with equal least common multiple, and write
\[
 F(T)=\prod_{i=-3}^3(T+i),\qquad aF(Y)=bF(X),\qquad 1\le a<b\le60,\quad (a,b)=1.
\]
Indeed at primes \(2,3,5\) the difference of product valuations is at most \(2,1,1\), respectively, and at larger primes it is zero. Put \(L=\log_2 X>2^{27}\), using Julsgaard's finite exclusion. Also \(Y<2X\) because \(F(T)/T^7\) is increasing for \(T>3\) and \(b/a<2^7\).

We make the local branch argument from his Proposition 10.2 explicit at the above threshold. For each \(i,j\in\{-2,2\}\) we claim
\[
 \log_2\gcd(X+i,Y+j)>.1404L. \tag{1}
\]
Write \(z=X+i,\ w=Y+j,\ F_i(Z)=F(Z-i),\ F_j(W)=F(W-j)\), and \(P(Z,W)=aF_j(W)-bF_i(Z)\). Put \(u_i=F_i'(0)\), \(U_i(Z)=\prod_{h\ne i}(1+Z/(h-i))\), with \(h\) ranging from \(-3\) to 3. The equation
\[
 rU_j(r)=\lambda ZU_i(Z),\qquad \lambda=bu_i/(au_j)
\]
defines the formal branch \(W=r(Z)\) through zero, so \(P(Z,r(Z))=0\). Put \(\lambda=A_0/B_0\) in lowest terms, \(B_0>0\), and \(D=60B_0\). The ratios of the \(u_i\)'s are signed ratios of binomial coefficients in row 6; thus \(B_0,|\lambda|\le1200\), and \(D<2^{17}\). Substituting \(r(DZ)=60V(Z)\) gives \(VU_j(60V)=A_0 ZU_i(DZ)\), so \(V\in\mathbb Z[[Z]]\) by coefficient recursion. On \(|W|=1/56\), the modulus of \(WU_j(W)\) is at least \((55/56)^6/56>1/112\). For \(|Z|\le2^{-20}\), the other side has modulus at most \(1200\cdot2^{-20}(1+2^{-20})^6<1/112\). Rouché and the implicit function theorem give a simple analytic root \(|r|<1/56\) on the disk. For \(h\ge0\), Cauchy's bound gives \(|[Z^\ell]r^h|\le2^{20\ell}\), while its denominator divides \(D^\ell\).

Take \(N=2100,\ s=295\), and
\[
 Q(Z,W)=a\frac{F_j(W)-F_j(r(Z))}{W-r(Z)},\qquad
 H(Z,W)=D^N[g(Z)Q(Z,W)]_{Z^{<N}}.
\]
Each coefficient in \(D^N[Q]_{Z^{<N}}\) is integral and at most \(2^{38N}\) in modulus, by the divided difference expansion, the preceding bounds and \(a\|F_j\|_1\le60\cdot7^7<2^{26}\). Here the bracket truncates in \(Z\) and the norm sums absolute coefficients. For an integer polynomial \(g\) of degree \(<N\), imposing total degree \(\deg H\le N-s\) takes at most
\[
 R=\sum_{\ell=0}^6(s+\ell-1)=2079
\]
linear equations in \(N\) coefficients. Use the pigeonhole principle on vectors with entries \(0,\ldots,U\), \(U=2^{8000000}\). There are at most \((2NU2^{38N}+1)^R<(2^{38N+14}U)^R<U^N\) possible images, since \(R(38N+14)/(N-R)=7901586\). A nonzero difference gives \(\|g\|_\infty\le U\). Thus \(\|H\|_\infty<2^{8200000}\), and its leading \(W^6\) coefficient \(aD^Ng\) is nonzero.

The septic \(P\) is absolutely irreducible by [Rakaczki, Theorem 4](https://www.impan.pl/shop/en/publication/transaction/download/product/83210#page=4), or by the smoothness verified in Julsgaard's Proposition 10.1. Hence \(\operatorname{Res}_W(P,H)\ne0\). Its coefficient norm is at most
\[
 13!(2101\cdot2^{8200000})^{13}<2^{107000000}
\]
by the Sylvester determinant and the coefficient sum norm for each entry, including the much smaller coefficients of \(P\). By the Cauchy root bound, \(z>X/2\) cannot be its root, so \(H(z,w)\ne0\).

Let \(r_N=[r]_{Z^{<N}}\). Truncating the divided difference identity and clearing denominators gives
\[
 D^N\{(W-r_N(Z))H(Z,W)-D^Ng(Z)P(Z,W)\}\in Z^N\mathbb Z[Z,W].
\]
At a prime \(p\) let \(e=v_p(z),f=v_p(w),d=v_p(D)\). If \(e>d+f\), each term of \(r_N(z)\) has valuation at least \(e-d>f\), so \(v_p(H(z,w))\ge N(e-d)-f\ge N(e-f-d)\). Otherwise \(e-\min(e,f)\le d\). Thus
\[
 (z/\gcd(z,w))^N\mid D^N H(z,w).
\]
Using \(w<3z\), at most \(7N\) coefficients and \(\deg H\le N-s\), we obtain \(|H(z,w)|<2^{8204000} z^{N-s}\), and
\[
 \log_2\gcd(z,w)\ge \tfrac{295}{2100}(L-1)-17-8204000/2100>.1404L
\]
for \(L>2^{27}\). This proves (1).

## 2. The primitive triple

Let \(G=\gcd(X^2-4,Y^2-4)\) and \(p=(Y^2-4)/G,\ q=(X^2-4)/G\). The product of the four gcds in (1) divides \(G\) up to a factor at most 16: for each prime the sum of the four minimum valuations is at most the minimum of the row and column valuation sums plus twice \(v_p(4)\), because \(\gcd(Y-2,Y+2)\mid4\) and likewise for \(X\). Therefore
\[
 \log_2G>.5616L-4,\qquad \log_2 q<1.4384L+4. \tag{2}
\]
From [Julsgaard, Lemma 10.3](https://aixiv.online/pdf/2612.03214#page=23),
\[
 0<\beta-p/q<40/(X^2-4)^2,\qquad \beta=(b/a)^{2/7}<4.
\]
Indeed \(F(X)^2=z^7(1-42/z^2-44/z^3+465/z^4+900/z^5)\) for \(z=X^2-4\), giving this estimate by the mean value theorem. Set
\[
 T=b^2q^7-a^2p^7,\quad d_0=\gcd(a^2p^7,b^2q^7),\quad
 (A,B,C)=\frac1{d_0}(a^2p^7,T,b^2q^7).
\]
Then \(1\le T<2^{36} q^7/X^4\), since \(a^2\cdot7\cdot4^6\cdot160<2^{36}\). Also \(d_0\mid a^2b^2\) since \(\gcd(p,q)=1\). Thus \(C\ge q^7/a^2>2^{-48}X^4\), stronger than the claimed floor. Put \(R_0=\operatorname{rad}(ABC)\). We have
\[
 R_0\le abpqT<2^{50} q^9/X^4,\qquad
 \frac{C^8}{R_0^9}>2^{-546}X^{36}q^{-25}
 >2^{.04L-646}>1,
\]
using (2) in the final step. This proves the implication.

## 3. Additional restriction on the error term

The same polynomial identity with \(X^2-4=Gq,\ Y^2-4=Gp\) gives exactly
\[
 TG^5=42(b^2q^5-a^2p^5)G^3+44(b^2q^4-a^2p^4)G^2
      -465(b^2q^3-a^2p^3)G-900(b^2q^2-a^2p^2).
\]
In particular \(G\mid900(bq-ap)(bq+ap)\). The desired abc exclusion therefore needs only this constrained family, with \(Gq+4,\ Gp+4\) both squares and \(a,b\) among Julsgaard's 22 ratios. No unconditional radical estimate of the required strength for this family has been established here.
