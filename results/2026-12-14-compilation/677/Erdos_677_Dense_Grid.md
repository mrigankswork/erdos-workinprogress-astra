# Erdős #677: the entire cross-gcd grid beyond quadratic log-height

**Partial theorem.** Suppose \(k\ge3,\ 0\le n<m\), and \(M_k(n)=M_k(m)=M\), where \(M_k(x)=\operatorname{lcm}(x+1,\ldots,x+k)\). Write \(L=\log(m+k)\), \(g_{ij}=\gcd(n+i,m+j)\). Then
\[
 \boxed{\displaystyle\sum_{1\le i,j\le k}
    \left|\log g_{ij}-\frac Lk\right|\ll k^2\sqrt L.}                 \tag{1}
\]
Moreover, assign each maximal primary factor \(p^{v_p(M)}\), \(p\mid M\), to **any one** cell \((i,j)\) where it divides both terms. Let \(W_{ij}\) be the product assigned there, or 1 if empty. Then (1) holds with \(W_{ij}\) instead of \(g_{ij}\).

Consequently, as \(L/k^2\to\infty\), all but \(o(k^2)\) of the cells carry primary factors of total log-size \((1+o(1))L/k\); \(\omega(M)\), the number of distinct primes of \(M\), is at least
\[
 k^2-O(k^3/\sqrt L).
\]
No disjointness is needed. This is a near-full-grid theorem, not an exclusion of all collisions. Compare the individual local-branch method of [Julsgaard, Proposition 10.2](https://aixiv.online/pdf/2612.03214#page=23) at length seven. We instead prescribe simultaneous, variable orders of contact on the whole grid and use a bounded-length binomial basis. No priority claim.

## 1. A common normalization at every cell

Write \(P_k(X)=\prod_{h=1}^k(X+h)\), \(J=\operatorname{lcm}(1,\ldots,k)\), \(r=P_k(m)/P_k(n)>1\). In lowest terms the numerator and denominator of \(r\) divide \(J\): for each prime power \(q\), the excess number of block multiples beyond the first, taken with positive part, changes by at most one and vanishes for \(q\ge k\). Sum over powers of each prime to compute its valuation in \(P_k/M_k\). The excess itself is at most \(\lfloor(k-1)/q\rfloor\), so \(P_k(m)/M\mid(k-1)!\). Thus, using \(m+h\ge(m+k)/k\),
\[
 kL-O(k\log k)\le \log M=\sum_{ij}\log W_{ij}\le kL.                  \tag{2}
\]
Also \(\log J=O(k)\) by Chebyshev.

Set
\[
 F(X,Y)=P_k(Y)-rP_k(X).
\]
It is absolutely irreducible by [Rakaczki, Theorem 4](https://www.impan.pl/shop/en/publication/transaction/download/product/83210#page=4), after translating to falling factorials: equal lengths, additive constant zero and a positive ratio different from one avoid all exceptions. Each \((-i,-j)\) is a smooth point, with both partial derivatives nonzero.

Write \(u_i=(-1)^{i-1}(i-1)!(k-i)!\), \(U_i(Z)=\prod_{h\ne i,\ 1\le h\le k}(1+Z/(h-i))\), and \(\lambda_{ij}=r u_i/u_j\). This last fraction has log-height \(O(k)\) and denominator dividing \(J^2\): \(u_i/u_j\) is a signed ratio of binomial coefficients of row \(k-1\), each dividing \(J\) by Legendre's formula (every power contributes at most one).

Put \(D=J^3\). At every cell the branch can be parametrized by
\[
 X=-i+Dt,\qquad Y=-j+J V_{ij}(t),\qquad
 V_{ij} U_j(J V_{ij})=J^2\lambda_{ij}\,t U_i(Dt).
\]
This equation has integer coefficients, and the left side has linear coefficient one. Thus the unique formal solution with zero constant belongs to \(t\mathbb Z[[t]]\). Its coefficient of order \(h\ge1\) has size at most \(\exp(O(kh))\), uniformly. Indeed write \(Z=Dt,\ W=J V_{ij}(t)\); on \(|W|=1/(8k)\) one has \(|WU_j(W)|\ge1/(16k)\), while \(|\lambda_{ij}ZU_i(Z)|\) is smaller when \(|Z|\le1/(100k(1+|\lambda_{ij}|))\). Rouché gives one simple root in the disk, hence Cauchy's estimate proves the coefficient bound after rescaling.

For a prime \(\ell\) with \(v_\ell(g_{ij})>v_\ell(D)\), the actual point lies on this local branch over \(\mathbb Z_\ell\): with \(t=(n+i)/D\in\ell\mathbb Z_\ell\), the value \((m+j)/J=V_{ij}(t)\) by convergence and uniqueness in \(\ell\mathbb Z_\ell\). For uniqueness, the difference of the two left sides factors as the difference of their arguments times a unit.

## 2. Integral jets with short denominators

Let \(T\ge8\) be an integer and \(H=kT\). Use the basis polynomials
\[
 E_u(X)=\binom Xk^{\lfloor u/k\rfloor}\binom X{u\bmod k},\qquad
 B_{uv}(X,Y)=E_u(X)\binom Yv,\qquad 0\le v<k,\quad 0\le u\le H-v .
\]
Here each binomial is the usual falling-factorial polynomial divided by its factorial. These are independent by their leading monomials and integer-valued on integer pairs. There are
\[
 N=k(H+1)-k(k-1)/2
\]
of them. Each has total degree at most \(H\) and degree in \(Y\) less than \(k\).

After substituting **any** of the local parametrizations, the jet (coefficient) at order \(h\ge0\) of each basis element is integral with absolute value \(\le\exp(O(k(T+h)))\). To see this, first expand \(\binom{-i+J x}b\) by Vandermonde, for \(b\le k\). The constants \(\binom{-i}{b-s}\) are integers of size \(\le 2^{2k}\); for \(1\le s\le b\),
\[
 \binom{Jx}s=(-1)^{s-1}(J/s)x\prod_{a=1}^{s-1}(1-Jx/a).
\]
Thus all coefficients are integers and the order-\(h\) coefficient is bounded by \(\exp(O(k(h+1)))\). The same estimates hold on substituting \(x=J^2t\) or \(x=V_{ij}(t)\) by the previous coefficient bound and counting compositions of each order. Multiplying at most \(T+2\) such factors gives the claimed estimate, since weak compositions of \(h\) into \(T+2\) parts number at most \(2^{h+T+1}\). Using a product of binomials of length at most \(k\), rather than one of length \(H\), is what keeps the common scaling independent of \(T\).

## 3. Simultaneous interpolation

Fix any subset \(S\) of the \(k^2\) cells and put \(\sigma=|S|/k^2\). Impose at each cell the vanishing of all jets of order below
\[
 t_{ij}=\left\lfloor T-2+\frac T2(\mathbf1_S(i,j)-\sigma)\right\rfloor .
\]
These are positive integers \(\le3T/2\), whose sum \(R\) is \(\le k^2(T-2)\). They give \(R\) homogeneous equations on the integer coefficients in the basis of Section 2. The matrix is integral with entries of absolute value \(\le A=\lceil\exp(C_0kT)\rceil\) for some absolute \(C_0\). Since \(N-R\ge 3k^2/2\), there is a nonzero solution with coefficients of log-size \(O(kT^2)\). Indeed vectors with entries between 0 and \(U\) give at most \((2NAU+1)^R\) images; taking \(U=\lceil(4NA)^{1+R/(N-R)}\rceil\) gives fewer images than vectors.

Let \(Q\) denote the resulting rational polynomial. It is nonzero and not divisible by \(F\) because \(\deg_Y Q<k\). At every cell its restricted series has a first nonzero term
\[
 Q(-i+Dt,-j+JV_{ij}(t))=c_{ij}\,t^{s_{ij}}+\cdots,\quad
 s_{ij}\ge t_{ij},\quad 0\ne c_{ij}\in\mathbb Z,\quad
 \log|c_{ij}|\ll kT^2+ks_{ij}.
\]
Indeed \(F\) is irreducible and the restriction order equals the local intersection multiplicity at that smooth point. The plane Bézout theorem therefore gives
\[
 \sum_{ij}s_{ij}\le kH=k^2T.                                         \tag{3}
\]

If \(Q(n,m)=0\), the local specialization in Section 1, divided by \(t^{s_{ij}}\), gives \(g_{ij}\mid D c_{ij}\) at every cell: for each \(\ell\) with \(v_\ell(g_{ij})>v_\ell(D)\), the remaining terms give \(v_\ell(c_{ij})\ge v_\ell(g_{ij})-v_\ell(D)\). In particular (2) and (3) imply
\[
 kL-O(k\log k)\le \sum_{ij}\log W_{ij}
 \le \sum_{ij}\log(D|c_{ij}|)\ll k^3T^2,
 \quad\text{so}\quad L\le C_1 k^2T^2                                  \tag{4}
\]
with absolute \(C_1\) independent of \(S\).

If \(Q(n,m)\ne0\), it is a nonzero **integer**. The specialization and the pairwise coprimality of the packets show
\[
 \prod_{ij}W_{ij}^{t_{ij}}\ \mid\ D^{\lceil3T/2\rceil}Q(n,m).
\]
In fact each prime is charged only at its assigned cell. Each binomial factor at \((n,m)\) is bounded by \((m+k)\) to the power of its degree, so
\[
 \sum_{ij}t_{ij}\log W_{ij}\le kTL+O(kT^2).
\]
Using \(t_{ij}\ge T-3+(T/2)(\mathbf1_S(i,j)-\sigma)\) and (2), we obtain
\[
 \sum_{(i,j)\in S}\log W_{ij}-\sigma\log M
 \ll kL/T+k\log k+kT.                                                 \tag{5}
\]

## 4. Concluding the bound

For \(L\) larger than a sufficiently large constant times \(k^2\), choose \(T=\lfloor c\sqrt L/k\rfloor\ge8\) with \(c>0\) sufficiently small so (4) is impossible. Then (5) is \(O(k^2\sqrt L)\) for **every** subset \(S\). Taking the cells with positive deviation from \((\log M)/k^2\) and using equality of total masses gives twice this bound for the sum of absolute deviations. Changing the mean to \(L/k\) costs \(O(k\log k)\) by (2). When \(L=O(k^2)\) the trivial bound \(2kL\) suffices.

Finally \(W_{ij}\mid g_{ij}\). Summed over all cells, the excess in replacing \(\log W_{ij}\) by \(\log g_{ij}\) is \(O(k^2)\): a prime power \(q=p^a>k\) dividing \(M\) occurs in exactly one cell, and for \(q\le k\) the number of cells containing it is at most \((2k/q)^2\). Sum against \(\log p\), using \(\sum_{p,a\ge1}(\log p)/p^{2a}<\infty\). This proves (1). Empty packets cost \(L/k\) each in the packet version of (1), and each nonempty packet uses a distinct prime. The near-full-grid assertion follows, for instance by marking deviations bigger than \((k/\sqrt L)^{1/2}L/k\).

