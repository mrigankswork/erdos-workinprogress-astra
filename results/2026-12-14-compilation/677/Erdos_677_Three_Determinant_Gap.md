# Erdős #677: a uniform power gap from three determinants

**Partial theorem.** Define \(P_k(n)=\prod_{j=1}^k(n+j)\), and use the doubled centers \(X_i=2n_i+k+1,\ Y_i=2m_i+k+1\). For any \(k\ge4\), suppose \(0\le n_1<n_2\), \(m_i>n_i\) are integers with
\[
 \frac{P_k(m_1)}{P_k(n_1)}=\frac{P_k(m_2)}{P_k(n_2)}=r,\qquad 1<r\le 8^k .
\]
Then, with an absolute implied constant,
\[
 \boxed{X_2\gg k^{-4}X_1^{3/2}} .
\]
This is a gap between solutions at a **fixed** ratio, not an upper height bound. In particular it cannot exclude a single solution or settle #677. It applies to LCM collisions even without disjointness: the valuation of the product divided by the LCM is the sum over prime powers of the excess of the number of multiples above one, truncated below at zero. It varies by at most one per power \(\le k\), so the numerator and denominator of the reduced ratio divide \(\operatorname{lcm}(1,\ldots,k)\le 8^k\). For this last bound iterate \(J_k\mid J_{\lceil k/2\rceil}\binom{k}{\lfloor k/2\rfloor}\), where \(J_k=\operatorname{lcm}(1,\ldots,k)\).

The proof is elementary apart from local analytic power series inversion. The companion script **verify_677_gap.py** checks the finite algebra over the rationals.

## 1. Coordinates at infinity

Set \(a_j=2j-k-1\), \(F(T)=(\prod_j(T+a_j))^{1/k}\), positive for \(T>k-1\). Its inverse near positive infinity has expansion
\[
 G(s)=s\left(1+\sum_{i\ge1} g_i s^{-2i}\right),\qquad
 g_i=-\frac1{2i-1}[x^i]\exp\!\left(-(2i-1)\sum_{j\ge1} A_j x^j\right),\quad
 A_j=\frac1{2jk}\sum_{\ell=1}^k a_\ell^{2j}.
\]
Indeed \(F(T)=T\exp(-\sum A_j T^{-2j})\); to extract \(g_i\), substitute \(s=F(T)\) in the Laurent coefficient integral of \(G(s)s^{2i-2}\,ds\) and integrate by parts. In particular \(g_1=A_1=A=(k^2-1)/6\) and \(|g_i|\le(Ck^2)^i\) with absolute \(C\), by Cauchy's estimate at \(|x|=1/(2k^2)\). The inverse exists locally at infinity because \(1/F(1/z)=z+O(z^3)\); the convergent series thus gives it for \(s\gg k\).

Suppose the asserted bound fails along a sequence, so \(k^4 X_2/X_1^{3/2}\to0\). Thus \(X_1/k^8\to\infty\). Put
\[
 s=F(X_1),\qquad v=r^{1/k},\qquad w=F(X_2)/s,\qquad z=s\sqrt{vw},\quad t=z^{-2}.
\]
Then \(1<v\le8,\ w>1,\ s\sim X_1,\ w\sim X_2/X_1\). The four centers are \(G(s),G(vs),G(ws),G(vws)\) in the order \(X_1,Y_1,X_2,Y_2\). Define
\[
 P=v+v^{-1},\quad R=w+w^{-1},\quad Z=PR,\quad U=Z^2,\quad V=P^2+R^2,
 \qquad H=(v-v^{-1})(w-w^{-1})>0 .
\]
Thus \(H^2=U-4V+16,\ U\ge16,\ Z\asymp w\), and
\[
 \tau=k^2 Zt\asymp k^2/X_1^2\to0,\qquad
 k^{14} H^2 U\tau\ll k^{16}w^4/X_1^2\to0. \tag{1}
\]

## 2. The rational determinants and their expansions

Use \(Q_1(T)=T,\ Q_2(T)=T^2-2A,\ Q_3(T)=T^3-3AT\). Write \(Q_j(G(s))=s^j\sum_{i\ge0} b_{ji}s^{-2i}\). In particular \(b_{j0}=1,\ b_{21}=b_{31}=0\), and
\[
 B=b_{22}=\frac{2(k^2-1)(k^2-4)}{45},\quad
 c=\frac{b_{32}}B=\frac{9(k^2-9)}{16(k^2-4)},\quad
 a=b_{33}-c b_{23}=\frac{5(k^2-9)(k^2-1)^2}{504}.
\]
Form
\[
 D_j=Q_j(Y_1)Q_j(X_2)-Q_j(X_1)Q_j(Y_2),\quad
 q=(X_1Y_2+Y_1X_2)/2,\qquad
 d=-D_1/A,\quad f=-D_2/B,\quad e=-(D_3-cqD_2)/a .
\]
Up to absolute integer factors, the denominators of \(d,f,e\) respectively divide \(k^2-1,\ (k^2-1)(k^2-4),\ (k^2-9)(k^2-1)^2(k^2-4)\).

Write \(W=U-V+1,\ N=U-2V+4,\ M=U-3V+9,\ K=U^2-3UV+V^2+7U-3V+1\). The needed expansions are
\[
\begin{aligned}
 d/H&=1+\alpha Z t + d_2 t^2+O(\tau^3),\\
 f/H&=Z+\beta W t+Z f_2 t^2+O(Z\tau^3),\\
 e/H&=e_0+Z e_1 t+e_2t^2+O(U\tau^3),\\
 \alpha&=g_2/A,\quad\beta=b_{23}/B,\quad
 d_2=(g_3/A)W+g_2,\quad f_2=(b_{24}/B)N,\\
 e_0&=W-21U/100,\\
 e_1&=(b_{34}-c b_{24}-b_{32}g_2/2)N/a-c b_{23}A W/(2a)-b_{32}A^2/a,\\
 a e_2&=(b_{35}-c b_{25})K+b_{32}b_{33}-cB b_{23}\\
 &\qquad -c\big(A b_{24}U N/2+(A^2+g_2 N/2)b_{23}W+B U(g_3 M+A g_2)/2\big).
\end{aligned} \tag{2}
\]

For clarity, let \(H_j=(v^j-v^{-j})(w^j-w^{-j})\), \(J_j=(v^j+v^{-j})(w^j+w^{-j})\). Grouping opposite terms in the absolutely convergent Laurent series gives
\[
 -D_j=\sum_{i<\ell} b_{ji} b_{j\ell}\, t^{i+\ell-j} H_{\ell-i},\qquad
 qt=\sum_{i\ge0}g_i^2 t^{2i}+\tfrac12\sum_{i<\ell}g_i g_\ell t^{i+\ell} J_{\ell-i},\quad g_0=1.
\]
Here \(H_j/H\) for \(j=1,\ldots,5\) is \(1,Z,W,ZN,K\); \(J_1,J_2,J_3\) equal \(Z,N,ZM\). These identities give (2); the leading pole in \(D_3-cqD_2\) cancels exactly. The remainders are uniform even as \(v,w\) approach one: \(H_j/H\le j^2(vw)^{j-1},\ J_j\le4(vw)^j\), and \(|b_{ji}|\le(C'k^2)^i\) for \(j=1,2,3\) by convolution. Thus higher terms are bounded by geometric tails in a constant times \(\tau\), after dividing out the indicated powers of \(H,Z\); for the corrected cubic expand \(qt\) and \(-D_2/H\) through degree three before cancellation.

## 3. Two forced identities

The rational expression
\[
 L=d e-\frac{27}{50}f^2+3d^2-\frac{d^4}4
\]
has denominator \(O(k^{14})\): one common multiple is an absolute constant times \((k^2-1)^4(k^2-4)^2(k^2-9)\). Its constant term after normalization by \(H^2\) is zero. From (2),
\[
 L/H^2=Z S(U,V)t+T(U,V)t^2+O(U\tau^3), \tag{3}
\]
where \(h=H^2=U-4V+16\) and
\[
\begin{aligned}
 S&=e_1+\alpha e_0-\tfrac{27}{25}\beta W+6\alpha-\alpha h\\
  &=\big((659k^2-70331)U-(2780k^2-201980)V+3200k^2-454400\big)/42000,\\
 T&=e_2+\alpha U e_1+d_2 e_0-\tfrac{27}{50}(2U f_2+\beta^2 W^2)
   +3(2d_2+\alpha^2 U)-h(d_2+\tfrac32\alpha^2 U).
\end{aligned}
\]
Since \(S=O(k^2 U)\) and \(T=O(k^4 U^2)\), (1) forces \(L=0\) eventually. Equation (3) then gives \(S=O(k^2 U\tau)\).

As \(d/H\to1\), put \(U'=(f/d)^2,\ V'=(U'+16-d^2)/4\). With \(B_1=\beta W-\alpha U\), (2) yields
\[
 U'=U+2ZB_1 t+O(U\tau^2),\qquad
 V'=V+\tfrac12 Z(B_1-\alpha h)t+O(U\tau^2).
\]
Now \(d^2 S(U',V')\) is rational of denominator \(O(k^{12})\): after clearing \(d\) in \(U'\), it is a linear combination of \(f^2,d^2,d^4\) with coefficients in \(\frac1C\mathbb Z[k^2]\) for an absolute integer \(C\), so a common denominator divides an absolute constant times \((k^2-1)^4(k^2-4)^2\). Its magnitude is \(O(H^2 k^2 U\tau)\), which alone with (1) forces it to vanish. Thus \(S(U',V')=0\) exactly. Substitute the expansions of \(U',V'\) back into (3), using linearity of \(S\) in \(U,V\), to get
\[
 T_*(U,V):=T-U\big(2 S_U B_1+S_V(B_1-\alpha h)/2\big)=O(k^4 U^2\tau). \tag{4}
\]

## 4. Incompatibility

Let \(V_0\) be defined by \(S(U,V_0)=0\); the coefficient of \(V\) never vanishes at integral \(k\ge4\) and is comparable in magnitude to \(k^2\). Thus \(V-V_0=O(U\tau)\). As \(T_*\) is quadratic with coefficients \(O(k^4)\), (4) implies
\[
 T_*(U,V_0)/(k^4 U^2)\to0. \tag{5}
\]
The following elimination is polynomial arithmetic, with a reproducible check in the companion script. Put \(b=k^2\). Then
\[
 T_*(U,V_0)=\frac{4(b-16)}{6875(139b-10099)^2}
 \left[\begin{aligned}
 &(2049b^3-1265811b^2-125530269b+13773017391)U^2\\
 &+(877930b^3-223450230b^2+15099607470b-278813483170)U\\
 &-2632000b^3+355392000b^2-17164968000b+259077808000
 \end{aligned}\right].
\]
If \(k\to\infty\), the left side of (5) differs by \(o(1)\), uniformly for \(U\ge16\), from
\[
 \frac4{132831875}\left(2049+\frac{877930}U-\frac{2632000}{U^2}\right),
\]
bounded away from zero.

Otherwise pass to a fixed \(k\). For \(4\le k\le10\), writing \(p=P^2-4,\ l=R^2-4\), we have
\[
 42000 S=(659b-70331)pl-144(b+551)(p+l)-8496b+36144 .
\]
All coefficients are strictly negative, contradicting \(S=o(U)\) since \(U=(p+4)(l+4)\). For fixed \(k\ge27\), the bracketed quadratic has positive leading and linear coefficients and remains positive at \(U=16\), as seen by expanding the three quantities in \(b-729\). This again contradicts (5), including the limit \(U\to\infty\).

For \(11\le k\le26\) the quadratic leading coefficient is nonzero. Equation (5) therefore forces \(U\) bounded. Now \(d,f\) are bounded rationals with bounded denominators, so after passage to a subsequence \(U'\) is a fixed rational and \(U\to U'\). But the quadratic has no rational root: its discriminant is
\[
 100(139b-10099)^2
 (410089 b^4-151883020 b^3+15649996542 b^2-548800678780 b+6222565899169).
\]
The final factor is negative for \(11\le k\le15\), and for \(16\le k\le26\) is strictly between consecutive squares, as checked by integer square roots. This contradiction proves the theorem.

**Scope.** The argument gives an absolute constant by contradiction, not an optimized numerical gap threshold. It neither bounds the first solution nor prevents a sparse sequence at growing heights.
