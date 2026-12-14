# Erdős #677: the radical degrees of arbitrary subproducts

**Theorem.** Let \(k\ge3\), \(0\le n<m\), and suppose the blocks of length \(k\) have equal LCMs. Put \(L=\log(m+k)\) and \(P_I(X)=\prod_{i\in I}(X+i)\). For any \(I,J\subseteq\{1,\ldots,k\}\) with \(2\le|I|=|J|=h<k\) suppose
\[
   P_J(m)/P_I(n)=(u/v)^d,\quad (u,v)=1,\quad d\ge2,\quad d\mid h .
\]
There is an effective absolute \(C\) with
\[
 \begin{array}{ll}
 d>k-h &\Longrightarrow L\le C k^2\log(2k),\\[2pt]
 d>h(1-h/k)&\Longrightarrow L\le C k^4\log(2k).
 \end{array}
\]
In particular beyond the first threshold **every** ratio formed by deleting one term from each block has full \((k-1)\)-radical degree. Beyond the second threshold, for every proper equal-count selection as above,
\[
 \left[\mathbf Q\left((P_J(m)/P_I(n))^{1/h}\right):\mathbf Q\right]
 \ \ge\ \min\{h,\lceil k/(k-h)\rceil\}.
\]
Indeed the degree of a positive \(h\)-th root of a rational number is \(h/D\), where \(D\) is the gcd of \(h\) and all valuations of that number: the upper bound follows by extraction, the lower bound by taking norms. More precisely, if the degree is less than \(h\), then it must be at least \(k/(k-h)\) beyond the second threshold.

The statement concerns one hypothetical collision, without using two solutions. It does not prove that a prohibited ratio must occur. No explicit value of \(C\) is asserted here. For length seven the separate **Erdos_677_Seven_Subproducts.md** handles all heights by using a published finite calculation. This note needs no finite search.

## 1. A local bound on rectangular packet totals

Write \(P=P_{\{1,\ldots,k\}}\), \(P(m)/P(n)=b/a>1\) in lowest terms. The numerator and denominator divide \(D_k=\operatorname{lcm}(1,\ldots,k)\) by counting excess multiples of each prime power in the blocks; thus \(\log(ab)=O(k)\). Also \(m+1\le (b/a)^{1/k}(n+k)\), so when \(L\gg\log(2k)\) with large enough implied constant, \(n\asymp m\asymp e^L\).

Assign each maximal primary factor of the common LCM to any one pair \((i,j)\) whose entries are both divisible by it, and let \(W_{ij}\) be the product of the factors assigned to the pair. For \(1\le t\le k/2\), \(|A|=|B|=t\), we show
\[
 \sum_{i\in A,j\notin B}\log W_{ij}
 \le t(1-t/k)L+O\left(kt\sqrt{L\log(2k)}\right).\tag{2}
\]
The same holds on interchanging rows and columns. If \(L\le C_0 k^2\log(2k)\), the trivial bound \(tL\) suffices, since \(t\le k\). The proof below works whenever \(L\ge C_1 k^4\log(2k)/t^2\) for a sufficiently large absolute constant \(C_1\); below that threshold the trivial estimate still suffices because \(t^2L/k\le\sqrt{C_1}\,kt\sqrt{L\log(2k)}\).

Here is a localized use of the method of [Julsgaard, Proposition 10.2](https://aixiv.online/pdf/2612.03214#page=23). We give details because the factor \(t\) in (2) is useful for small rectangles. Let
\[
 \mathcal F(X,Y)=aP(Y)-bP(X).
\]
At a grid point \((-i,-j)\) set \(z=X+i,w=Y+j\). Use the formal branch \(w=r_{ij}(z)\), \(r_{ij}(0)=0\), and its divided difference
\[
 Q_{ij}(z,w)=a\frac{P(w-j)-P(r_{ij}(z)-j)}{w-r_{ij}(z)}.
\]
This is a polynomial in \(w\) of degree \(k-1\) over formal series, satisfying \((w-r_{ij})Q_{ij}=\mathcal F(z-i,w-j)\).

For completeness, \(D=D_k^3\) clears the coefficient of degree \(l\) in \(r_{ij}\) after raising \(D\) to \(l\). Write \(P(z-i)=P'(-i)zU_i(z)\), \(U_i(z)=\prod_{c\ne i}(1+z/(c-i))\). Then \(r_{ij}U_j(r_{ij})=\lambda z U_i(z)\), where \(\lambda=bP'(-i)/(aP'(-j))\). The derivative ratio is a signed ratio of binomial coefficients in row \(k-1\), each dividing \(D_k\) by Legendre's formula. Thus \(D_k^2\lambda\) is integral and \(|\lambda|\le\exp(O(k))\). Substituting \(z=D Z\), \(r_{ij}=D_k V\) gives
\[
 V U_j(D_kV)=D_k^2\lambda Z U_i(DZ)
\]
and integral coefficients for \(V\) by recursion. On \(|w|=1/(8k)\) one has \(|w U_j(w)|\ge1/(16k)\), whereas \(|\lambda z U_i(z)|<1/(16k)\) for \(|z|\le 1/(100k(1+|\lambda|))\). Rouché gives a simple analytic branch on this disk. Cauchy's estimate gives \(\exp(O(kl))\) as a bound on the coefficient of order \(l\ge1\). Consequently \(D^N[Q_{ij}]_{z^{<N}}\) is integral of coefficient log-height \(O(kN+k\log(2k))\), by expanding the divided difference and using the same disk to bound powers of the branch.

Take \(N\ge 4k^2/t^2\) to be chosen below and set
\[
 s=\lfloor t^2 N/k\rfloor-k,\qquad V_i(X)=\prod_{i'\in A\setminus\{i\}}(X+i')^N .
\]
Seek a polynomial
\[
 H(X,Y)=D^N \sum_{i\in A,j\in B} V_i(X)
      [g_{ij}(z)Q_{ij}(z,w)]_{z^{<N}}\big|_{z=X+i,w=Y+j},
 \quad \deg g_{ij}<N,
\]
with integral \(g_{ij}\), not all zero, and total degree \(\le tN-s\). This expression is injective in the \(g_{ij}\): at \((-i,-j)\) restrict to the branch and reduce modulo \(z^N\). Terms with another row vanish by \(V_{i'}\); terms with the same row and another column vanish because \(w'-r_{ij'}(z)\) has nonzero constant there and \(\mathcal F=0\). The surviving term is a unit times \(g_{ij}\) over \(\mathbf Q[[z]]/(z^N)\) since \(aP'(-j)V_i(-i)\ne0\).

In each \(Y\)-degree \(l<k\) the initial \(X\)-degree is at most \(tN-1\). The required top cancellations impose at most
\[
 R=k(s-1)+k(k-1)/2\le t^2 N-k^2/2
\]
integer equations in \(t^2N\) variables. Entries have log-height \(O(kN\log(2k))\), including the translations and products \(V_i\). A box pigeonhole argument yields a nonzero solution of log-height
\[
 O\left(\frac{t^2N}{k^2}\cdot kN\log(2k)\right)
 =O((t^2/k)N^2\log(2k)).
\]
Indeed compare \((U+1)^{t^2N}\) vectors of entries \(0,\ldots,U\) to at most \((2t^2N M U+1)^R\) images for maximum matrix entry \(M\), and subtract two with equal image. This bound also applies to the coefficient sum norm of \(H\) on a logarithmic scale.

The polynomial \(\mathcal F\) is absolutely irreducible by [Rakaczki, Theorem 4](https://www.impan.pl/shop/en/publication/transaction/download/product/83210#page=4), translating to equal falling factorials with positive ratio different from one and zero additive shift. Since \(H\ne0\) and \(\deg_Y H<k\), their resultant in \(Y\) is nonzero. Its log-height is \(O(t^2 N^2\log(2k))\) by the Sylvester determinant. Thus if \(H(n,m)=0\), Cauchy's root bound gives \(L\ll t^2N^2\log(2k)\). Choose
\[
 N=\left\lfloor c\sqrt{L/\log(2k)}/t\right\rfloor
\]
with \(c>0\) sufficiently small and then increase \(C_1\) to maintain \(N\ge4k^2/t^2\). This ensures \(H(n,m)\ne0\).

For a prime \(p\) assigned to \((i,j_0)\), \(i\in A, j_0\notin B\), let its exponent be \(e\). At the integer point each other row contributes a multiple of \(p^{Ne}\). For \(j\in B\), put \(w=m+j,z=n+i\) and \(r_N=[r_{ij}]_{z^{<N}}\). Write \(H_{ij}=D^N[g_{ij}Q_{ij}]_{z^{<N}}\). The divided difference identity gives
\[
 D^N\big((w-r_N)H_{ij}-D^N g_{ij}\mathcal F(z-i,w-j)\big)
      \in z^N\mathbf Z[z,w].
\]
If \(e>v_p(D)+v_p(D_k)\), then \(v_p(w)\le v_p(D_k)\) by subtracting \(m+j_0\), and \(v_p(r_N(z))\ge e-v_p(D)>v_p(w)\). Hence \(v_p(H_{ij}(z,w))\ge N(e-v_p(D)-v_p(D_k))\). The inequality is trivial otherwise. Thus
\[
 \prod_{i\in A,j\notin B} W_{ij}^N\ \mid\ (D D_k)^N H(n,m),
\]
using the disjoint prime assignments. Taking logs and dividing by \(N\) proves
\[
 \sum_{i\in A,j\notin B}\log W_{ij}
 \le(t-s/N)L+O(k+(t^2/k)N\log(2k)),
\]
which gives (2). Interchanging the role of the two coordinates just exchanges \(a,b\), harmless throughout.

## 2. Heights of the extracted numerator and denominator

Each block entry is the product of its assigned row or column packets times an integer. The products of these residual integers over either block divide \((k-1)!\): for each prime power at most \(\lfloor(k-1)/p^j\rfloor\) multiples beyond the first occur. Cancel the common \(I\times J\) rectangle in the ratio. The remaining packets have indices in \(I\times J^c\) or \(I^c\times J\). Setting \(t=\min(h,k-h)\), these are exactly the rectangles in (2) with transposition or complementation as needed. Therefore
\[
 d\log\max(u,v)\le h(1-h/k)L+O(kt\sqrt{L\log(2k)}+k\log(2k)).\tag{3}
\]
Independently, the ratio is \((b/a)P_{I^c}(n)/P_{J^c}(m)\), so
\[
 d\log\max(u,v)\le (k-h)L+O(k).\tag{4}
\]

## 3. Polynomial parts and the grid pole

Let \(s_0=h/d\), \(M=d^{s_0}s_0!\). Define \(Q_I(U)\) as the polynomial part at infinity of
\[
 P_I(U)^{1/d}=U^{s_0}\prod_{i\in I}(1+i/U)^{1/d},
\]
with branches positive at large positive \(U\); similarly define \(Q_J\). Binomial expansion gives \(M Q_I,M Q_J\in\mathbf Z[U]\). On the circle \(|z|=1/(2k)\), the product \(\prod_{i\in I}(1+iz)^{1/d}\) has modulus at most \((3/2)^{s_0}\). Cauchy's bound thus gives
\[
 \log\|M Q_I\|_1=O(s_0\log(2k)),\quad
 M|P_I(U)^{1/d}-Q_I(U)|\le\exp(O(s_0\log(2k)))/U
\]
for \(U\ge4k\), and similarly for \(J\).

If \(d>k-h\), (4) yields \(\log\max(u,v)\le(1-1/d)L+O(k/d)\). If \(d>h(1-h/k)\), then \(d\ge t/2\) and \(d-h(1-h/k)\ge d/k\) since \(h/d\) is an integer. Thus (3) yields
\[
 \log\max(u,v)\le(1-1/k)L+O(k\sqrt{L\log(2k)}+k\log(2k)).
\]
In either case, above the respective claimed thresholds with sufficiently large constants,
\[
 |M(v Q_J(m)-u Q_I(n))|
 \le \max(u,v)\exp(O(s_0\log(2k))-L)<1 .
\]
Here \(v P_J(m)^{1/d}=u P_I(n)^{1/d}\). Thus the displayed integer vanishes, forcing
\[
 N_I(n)P_J(m)-P_I(n)N_J(m)=0,\quad
 N_I=(M Q_I)^d-M^dP_I,
\]
with \(N_J\) defined the same way. Neither \(N\) vanishes identically because \(P_I,P_J\) have distinct roots and \(d>1\), while both \(N\)'s have degree less than \(h\) by leading cancellation. Hence some \(i\in I\) has \(N_I(-i)\ne0\). Choose \(j\notin J\). At \((-i,-j)\) the product equation \(\mathcal F=0\) holds but the new equation fails, because \(P_J(-j)\ne0\). So the latter polynomial is not divisible by \(\mathcal F\). Its resultant in \(Y\) with \(\mathcal F\) is nonzero by irreducibility. Both polynomials have coefficient sum norms of log-size \(O(k\log(2k))\) since \(ds_0=h\). The Sylvester determinant and Cauchy root bound therefore give \(L\ll k^2\log(2k)\), a contradiction.

This proof does not require the full-product slope to have degree \(k\). It relies only on the elementary LCM accounting, grid interpolation, absolute irreducibility of the product curve, and the indicated integer bounds.
