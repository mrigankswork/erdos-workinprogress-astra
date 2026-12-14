# Erdős #677: counting collisions without a height cutoff

**Partial theorem.** For integers \(k\ge3\) set \(P_k(n)=\prod_{i=1}^k(n+i)\), \(M_k(n)=\operatorname{lcm}(n+1,\ldots,n+k)\). Over **all** nonnegative integer starts \(n<m\), including overlaps, the number of pairs with \(M_k(n)=M_k(m)\) is at most
\[
 \exp\!\left((\log 3+o(1))\,k/\log k\right).
\]
For disjoint pairs \(m\ge n+k\), fixing the reduced product ratio \(r=P_k(m)/P_k(n)\) gives the stronger bound **\(O(\log k\log\log(3k))\) pairs per ratio**, with an absolute implied constant. The explicit but weaker bound (3) below does not require disjointness, compactness or a prime exponential sum estimate.

This is a count, **not** a height bound or a resolution. No priority claim is made. The argument does not assume abc.

## 1. Admissible ratios

At a prime \(p\), the valuation of \(P_k(n)/M_k(n)\) is the sum, over \(p^e\le k\), of the positive part of the number of block multiples of \(p^e\) minus one. The counts vary by at most one per power. Therefore in a collision \(r=b/a>1\) in lowest terms has \(a,b\mid J_k=\operatorname{lcm}(1,\ldots,k)\), and the number of possible ratios is at most
\[
 \prod_{p\le k}\big(2\lfloor\log_p k\rfloor+1\big)
 =\exp((\log 3+o(1))k/\log k). \tag{1}
\]
Indeed \(v_p(r)\) is a **difference** between two valuations, with absolute value at most \(\lfloor\log_p k\rfloor\); there are just three possible values for \(p>\sqrt{k}\). The remaining logarithmic contribution is \(O(\sqrt{k}\log\log(3k))\); use the prime number theorem.

One convenient elementary bound is \(J_k\le 8^k\). In fact \(J_k\mid J_{\lceil k/2\rceil}\binom{k}{\lfloor k/2\rfloor}\): each maximal prime power above the midpoint contributes a factor of its prime in the binomial, and its preceding power is at most the midpoint. Iterate, using \(\binom{k}{\lfloor k/2\rfloor}\le 2^k\) and \(\sum_{i=0}^{\lceil\log_2 k\rceil-1}\lceil k/2^i\rceil\le3k\).

Fix \(r\) henceforth and let \(\rho=r^{1/k}\) be positive. For absolute multiplicative Weil height \(H\),
\[
 1<\rho\le8,\qquad [\mathbb Q(\rho):\mathbb Q]\le k,\qquad H(\rho)=H(r)^{1/k}\le8.
\]
The height identity uses the power law, not an assumption that the degree is exactly \(k\).

## 2. Six linear forms

Set \(X=2n+k+1,\ Y=2m+k+1,\ a_i=2i-k-1\). The equation for a fixed ratio is \(\prod(Y+a_i)=r\prod(X+a_i)\). Pairing opposite offsets shows \(X<Y\le\rho X\), since \((\prod(T+a_i))^{1/k}/T\) is increasing for \(T>k-1\).

Write \(A=(k^2-1)/6,\ U=Y-\rho X,\ c=A(\rho^{-1}-\rho)\). For \(T\ge2k\), the positive \(k\)-th root \(F(T)=(\prod(T+a_i))^{1/k}\) satisfies
\[
 |F(T)-T+A/T|\le k^4/T^3,\qquad |F(T)-T|\le k^2/T.
\]
Indeed for \(t=k^2/T^2\le1/4\), \(\log(F(T)/T)=-\sum_{\ell\ge1}\mu_{2\ell,k}t^\ell/(2\ell)\) where \(\mu_{2\ell,k}=k^{-1}\sum_i(a_i/k)^{2\ell}\). Here \(\mu_{2,k}/2=A/k^2\); the logarithm has magnitude at most \(2t/3\) and tail after degree one at most \(t^2/3\). Exponentiating yields the claims. As \(F(Y)=\rho F(X)\), this gives
\[
 |U|\le9k^2/X,\qquad |XU-c|\le11k^4/X^2. \tag{2}
\]
For the second inequality, \(XU=A(X/Y-\rho)+O(9k^4/X^2)\) with the indicated error magnitude, and \(|X/Y-1/\rho|=|U|/(\rho Y)\).

We use [Evertse, *On the quantitative Subspace Theorem*, (2.3), (2.4), Theorem 2.1](https://arxiv.org/pdf/1008.2268#page=7), reporting the Evertse–Ferretti theorem. Here is the precise specialization needed (\(K=\mathbb Q,\ S=\{\infty\},\ C_\infty=1\)). Suppose \(d\ge2\) real algebraic linear forms in \(d\) variables have determinant of modulus one, and each coefficient has absolute multiplicative height \(\le H_0\) and degree \(\le D\). Take \(R=d\). Let \(\max_i e_i=1,\ \sum_i e_i\le-\delta,\ 0<\delta\le1\). All integer vectors \(\mathbf v\) with
\[
 T=\max(1,\|\mathbf v\|_\infty)>\max(H_0,d^{2d/\delta}),
 \qquad |L_i(\mathbf v)|\le T^{e_i}
\]
belong to a union of at most
\[
 B(d,D,\delta)=10^9\,2^{2d}d^{14}\delta^{-3}
 \log(3\delta^{-1}RD)\log\!\big(\delta^{-1}\log(3RD)\big)
\]
proper rational linear subspaces. See also [Evertse–Ferretti, Annals of Mathematics, formula (3.10)](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf#page=12).

Use the vector \((1,X,Y,X^2,XY,Y^2)\) with height \(T=Y^2\) and the forms with values
\[
 (1,X,X^2,U,U^2,XU-c).
\]
The determinant has modulus one: substitute \(Y\mapsto Y-\rho X\) on the monomial basis, then shear by the constant coordinate and permute. All coefficients lie in \(\mathbb Q(\rho)\) and have height at most \(128k^2\), since \(H(c)\le 2 H(A)H(\rho)^2\le128 k^2\) and the other nontrivial coefficients are \(-\rho,-2\rho,\rho^2\). For \(X\ge k^{40}\), (2) and \(Y\le8X\) give exponents
\[
  (0,1/2,1,-3/8,-3/4,-3/4)
\]
with sum \(-3/8\). Specifically \(9k^2/X\le(8X)^{-3/4}\) and \(11k^4/X^2\le(8X)^{-3/2}\). Also \(T\ge k^{80}>\max(128k^2,6^{48})\) for every \(k\ge3\). Thus \(B_k=B(6,k,1/4)=O(\log k\log\log(3k))\) subspaces suffice.

Each subspace is contained in a rational hyperplane, hence its points lie on a nonzero polynomial of degree at most two in \(X,Y\). Call such a zero locus a conic, including degeneracies. The fixed-ratio curve is absolutely irreducible by [Rakaczki, Theorem 4](https://www.impan.pl/shop/en/publication/transaction/download/product/83210#page=4) after linear changes to falling factorials (equal degrees, zero additive term and positive ratio different from one). Its degree is \(k\ge3\), so Bézout gives at most \(2k\) points per conic. For \(X<k^{40}\) there is at most one positive-branch \(Y\) for each \(X\). Thus at every \(k\ge3\) an explicit upper bound per ratio is
\[
 k^{40}+2k B_k. \tag{3}
\]
Together with (1), this proves the all-height total bound, including overlaps.

## 3. Removing the factor \(k\) from the conic intersection bound

We claim that, for all sufficiently large \(k\), any conic meets the positive branch with \(X\ge k^{40}\) in at most **eight** points, uniformly for \(1<\rho\le8\). We prove this by controlling a finite Taylor expansion at infinity, including when \(\rho\) tends to 1.

Put \(x=X/k,\ y=Y/k,\ z=1/x,\ u=\rho^{-2}\), and define
\[
 \Phi_k(t)=\exp\!\left(-\sum_{\ell\ge1}\mu_{2\ell,k}t^\ell/(2\ell)\right).
\]
These functions converge locally uniformly on \(|t|<1\) to \(\Phi_\infty\) obtained by replacing \(\mu_{2\ell,k}\) by \(1/(2\ell+1)\), by Riemann sums and a geometric majorant. Write \(y=\rho x v_k(z^2,u)\); the determining equation is
\[
 v_k(t,u)\Phi_k(ut/v_k(t,u)^2)=\Phi_k(t),\qquad v_k(0,u)=1.
\]
For \(|t|\) small enough, uniformly in \(k\) and \(|u|\le2\), Rouché's theorem on \(|v-1|=1/4\) against \(v-1\) gives one simple root inside. Indeed the perturbation is \(O(|t|)\) there by the convergent series. The root is holomorphic in \(t,u\) and converges locally uniformly to the analogous \(v_\infty\), for instance by the contour integral for the sum of the enclosed roots. By (2) the real branch under consideration is this root. Since \(v_k(t,1)=1\), the function
\[
 w_k(z,u)=\frac{v_k(z^2,u)-1}{z(A/k^2)(u-1)}
         =\frac{y-\rho x}{\rho(A/k^2)(u-1)}
\]
extends holomorphically through \(u=1,z=0\), with \(w_k=z+O(z^3)\); local uniform convergence, also of derivatives, persists by Cauchy's formula. Write \(w\) for the limit at a fixed \(u\in[0,1]\).

For fixed \(k,u<1\), \((X,Y)\mapsto(x,w_k)\) is an invertible linear change on the branch. Multiplying a conic equation in \(x,w_k\) by \(z^2\) gives a nontrivial linear combination of
\[
 1,\ z,\ z^2,\ z^2 w_k,\ zw_k,\ z^2 w_k^2.
\]
Normalize the maximum absolute coefficient to one. In the limit, put \(w=z(1+b z^2+c_1 z^4+d z^6+O(z^8))\). Direct expansion gives
\[
 b=(3u+13)/60,\quad c_1=(65u^2+254u+737)/7560,\quad
 d=(1967u^3+8467u^2+20941u+50801)/907200.
\]
For reproducibility, expand \(\Phi_\infty(t)=1-t/6-13t^2/360-737t^3/45360-50801t^4/5443200+O(t^5)\) and substitute \(v=1+(u-1)t(1+bt+c_1t^2+dt^3)/6\) in the determining equation.

No nontrivial limiting linear combination can vanish to order nine. The first four functions and the last have distinct leading orders \(0,1,2,3,4\); eliminating the terms of orders below five from \(zw\) gives
\[
 zw-z^2-bz^2w^2=(c_1-2b^2)z^6+(d-b^3-2bc_1)z^8+O(z^{10}).
\]
The order-six coefficient is \((17u^2-46u+17)/4725\); at a root the order-eight coefficient would be \(d-5b^3\). The remainder of \(d-5b^3\) modulo \(17u^2-46u+17\) is \(13u/14450-13/53550\); its rational root cannot be a root of that quadratic (discriminant 960).

If the claim failed for unbounded \(k\), extract a sequence with nine intersections each, along which \(u\) and the normalized coefficients converge. The corresponding nine distinct positive \(z\)'s tend to zero since \(z\le k^{-39}\), and each \(X\) gives a unique \(Y\). Repeated Rolle's theorem and convergence of the first eight derivatives imply that the limiting combination and its first eight derivatives vanish at zero. This contradicts the computation.

## 4. Small starts for disjoint blocks

For completeness we give the needed special case of the prime-separation argument: for any fixed \(C\), disjoint blocks with \(m\le C k^{40}\) cannot have equal prime support as \(k\to\infty\). This disposes of \(X<k^{40}\) because \(Y\le8X\).

For fixed \(1<a<b\), \(e(t)=\exp(2\pi i t)\), and \(|Q|/k\to\infty,\ |Q|\ll k^{40}\), we have
\[
 \sum_{ak<p\le bk} e(Q/p)=o(k/\log k).
\]
For \(|Q|\le k(\log k)^{30}\), partial summation from the prime number theorem with remainder \(O(k/(\log k)^{35})\) gives error \(O(k/(\log k)^5)\) and an integral of size \(O(k^2/(|Q|\log k))\) by integration by parts. Otherwise [Suzuki, Lemma 7](https://arxiv.org/pdf/1811.02556#page=14), with parameter 10 on finitely many pieces \(P<p\le P'\le2P,\ P\asymp k\), bounds each sum by
\[
 O((P(\log|Q|)^{-10}+P^{3/2}|Q|^{-1/2})(\log|Q|)^5).
\]
The hypothesis \(P\ge\exp(B(\log|Q|)^{2/3}(\log\log|Q|)^{1/3})\) holds eventually. Thus the empirical measure of \((p/k,\{Q/p\})\) with mass \(\log k/k\) per prime converges to product Lebesgue measure on \([a,b]\times\mathbb T\), by the prime number theorem, the fixed Fourier modes and step approximation in the first coordinate.

Pass to a subsequence on which both \(n/k\) and \((m-n)/k\) have limits, possibly infinite. If \(m/k\) stays bounded, the primes in \((m,m+k]\) distinguish by the prime number theorem. Otherwise \(m/k\to\infty\). If either limit is finite, take \(a\) larger than that limit plus one: a prime in \((ak,bk]\) hitting the later block cannot hit the earlier one (by size or by the bound on differences). Such hits exist by equidistribution since the exact test for a hit at start \(m\) is \(I(p/k,\{m/p\})\), where \(I(s,v)=\mathbf1_{[1-1/s,1)}(v)\).

If both limits are infinite, weight each prime \(2k<p\le3k\) by \(e(n/p)\log k/k\). The sum over hits of the early block tends to \(\int_2^3\int_{1-1/s}^1 e(v)\,dv\,ds\), of strictly positive real part. The sum over hits of the late block tends to zero: approximate \(I\) in \(L^1\) by a finite Fourier polynomial in \(v\) with continuous coefficients in \(s\). The absolute error is Riemann integrable and its prime average tends to its integral by equidistribution for \(m\). Each approximating mode has phase \((n+hm)/p\) with \(|n+hm|\ge\min(n,m-n)\) for integer \(h\), so has vanishing normalized sum by the cancellation just proved. This contradicts equality of supports and finishes the small-start argument.

For large \(k\), Sections 2–4 now give \(8B_k\) as the disjoint per-ratio count. The finitely many remaining \(k\) are covered by (3). Neither the quantitative Subspace Theorem nor the conic argument provides a last possible height for an exceptional solution.
