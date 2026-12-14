# Erdős #677: near-complete subproducts cannot have a power ratio at large height

**Partial theorem.** For an equal-LCM pair of length \(k\ge3\), put \(X=2n+k+1\), \(Y=2m+k+1\), \(n<m\). Let \(A,B\) be any sets of \(h\) offsets from \(\{1-k,3-k,\ldots,k-1\}\), where \(2\le h<k\), and write \(P_A(T)=\prod_{i\in A}(T-i)\). There is an effective absolute \(C\) such that if \(\log X>Ck^2\log(2k)\), the ratio \(P_B(Y)/P_A(X)\) is not a rational \(d\)-th power for any \(d\mid h\) with \(d>k-h\) and \(d\ge2\).

In particular, **every single-deletion ratio has full radical degree \(k-1\)** above that height, regardless of which one factor is deleted in each block. This is a restriction on one possible collision, not a proof that any forbidden ratio must occur or that collisions are impossible. It uses no cross-gcd asymptotic.

## Proof

Let \(F(T)=\prod_{i=1-k,3-k,\ldots,k-1}(T-i)\) and \(r=F(Y)/F(X)=b/a\) in lowest terms. As in the companion one-window note, \(a,b\mid J_k=\operatorname{lcm}(1,\ldots,k)\) by comparing excess powers in the two product-to-LCM quotients. Thus \(\log(ab)=O(k)\) and \(Y/X<r^{1/k}\ll1\) by monotonicity of \(F(T)/T^k\) on \(T>k-1\).

Suppose \(P_B(Y)/P_A(X)=(u/v)^d\) with \(u,v\) coprime positive integers, and \(d\mid h\). Since this ratio also equals \(rP_{A^c}(X)/P_{B^c}(Y)\), both unreduced numerator and denominator in this latter expression are at most \(\exp(O(k))X^{k-h}\). Hence
\[
 \max(u,v)\le \exp(O(k/d))X^{(k-h)/d}.                         \tag{1}
\]

Let \(s=h/d\), and let \(Q_A(T)\) be the polynomial part at infinity of the positive root \(P_A(T)^{1/d}\). Define \(Q_B\) similarly, and put \(M=d^s s!\). Expanding each factor by the binomial series shows \(MQ_A,MQ_B\) are integral: a degree-\(j\) coefficient is a sum of terms with denominator dividing \(d^j\prod_\nu j_\nu!\), \(\sum_\nu j_\nu=j\), hence dividing \(d^j j!\), for \(j\le s\).

On \(|z|=1/(2k)\) each \((1-iz)^{1/d}\) for \(i\in A\) is the analytic branch equal to one at zero and has modulus at most \((3/2)^{1/d}\). Thus the product has modulus at most \((3/2)^s\), and its \(j\)-th coefficient is bounded by \((3/2)^s(2k)^j\). For \(T\ge4k\), summing the tail beyond \(s\) gives
\[
 |P_A(T)^{1/d}-Q_A(T)|
 \le 2(3/2)^s(2k)^{s+1}/T.
\]
The same estimate holds for \(B\). It also follows that \(M\) and the coefficient sum norms of \(MQ_A,MQ_B\) have logarithms \(O((s+1)\log(2k))\).

The integer \(M(vQ_B(Y)-uQ_A(X))\) is bounded by the root remainder estimate and (1):
\[
 \log |M(vQ_B(Y)-uQ_A(X))|
 \le -\frac{d-(k-h)}{d}\log X+
             O\big((s+1)\log(2k)+k/d\big)
\]
whenever it is nonzero. Since \(d-(k-h)\ge1\), this upper bound is negative for \(\log X>C_1 k\log(2k)\), using \(ds=h\le k\) and \(d\le k\). The integer must vanish. Raising the resulting equality to the \(d\)-th power and using the proposed ratio gives
\[
 N_A(X)P_B(Y)-N_B(Y)P_A(X)=0,\qquad
 N_A=(MQ_A)^d-M^dP_A,\quad N_B=(MQ_B)^d-M^dP_B.               \tag{2}
\]
Each \(N\) is nonzero because \(P_A,P_B\) have distinct roots and cannot be exact polynomial \(d\)-th powers. Their degrees are strictly less than \(h\) by leading cancellation. The two-variable polynomial in (2) is therefore nonzero (its leading coefficient as a polynomial of degree \(h\) in \(Y\) is \(N_A(X)\)). It has coefficient sum log-norm \(O(k\log(2k))\), by the bounds on \(MQ\), \(d(s+1)\le2k\), and the elementary coefficient bound on \(P_A,P_B\).

The integral polynomial \(aF(Y)-bF(X)\) is absolutely irreducible by [Rakaczki, Theorem 4](https://www.impan.pl/shop/en/publication/transaction/download/product/83210#page=4): translate and scale to falling factorials of equal length, positive ratio different from one and zero additive shift. In particular it is irreducible over \(\mathbb Q(X)\) as a polynomial in \(Y\) of degree \(k\), since its leading coefficient in \(Y\) is a nonzero constant. The resultant in \(Y\) with (2) is nonzero, since (2) has \(Y\)-degree \(h<k\). The coefficient sum norm of the resultant has logarithm \(O(k^2\log(2k))\) by the determinant bound: its at most \(2k\) rows have polynomial coefficient sum norms of log-size \(O(k\log(2k))\). Since a putative \(X\) is a positive root of this nonzero integer polynomial, Cauchy's root bound gives \(\log X=O(k^2\log(2k))\), proving the stated effective exclusion.

For \(h=k-1\), every \(d>1\) dividing \(h\) satisfies \(d>k-h\). Finally a positive rational \(R\) has \([\mathbb Q(R^{1/h}):\mathbb Q]<h\) only if \(R\) is a rational \(d\)-th power for some \(d>1\) dividing \(h\): taking the norm shows \(h\mid [\mathbb Q(R^{1/h}):\mathbb Q]\,v_p(R)\) for every prime \(p\). This yields the full-degree assertion.

