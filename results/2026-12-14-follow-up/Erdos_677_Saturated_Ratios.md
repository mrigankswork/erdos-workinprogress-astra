# Erdős #677: a saturated lattice forced by one collision

**Partial theorem.** Let \(F(x)=\prod_{i=1}^k(x+i)\), \(k\ge3\), and let integers \(m>n\ge 1\) satisfy
\[
 F(m)=rF(n),\qquad r=b/a>1,\quad a,b\le 8^k
\]
with \(a,b\) coprime. This includes equal-LCM pairs: the valuation of the product divided by its LCM is the sum, over prime powers, of the positive part of the number of block multiples minus one. Each term varies by at most one and vanishes at powers above \(k\), so both \(a,b\) divide \(J_k=\mathrm{lcm}(1,\ldots,k)\le8^k\). For the last bound iterate \(J_k\mid J_{\lceil k/2\rceil}\binom{k}{\lfloor k/2\rfloor}\), checking prime powers above the midpoint.

Throughout \(\log=\log_2\). Put \(L=\log n\), \(t=2(k-1)\). Assume
\[
 L>10k^2\left(110t\log(t(L+4))+220\log k+650\right).                 \tag{1}
\]
In particular \(L>Ck^3\log(2k)\) suffices for an absolute effective constant. Then the \(t\) rational numbers
\[
 \left(\frac{n+i}{n+k}\right)_{1\le i<k},\qquad
 \left(\frac{m+j}{m+k}\right)_{1\le j<k}
\]
are a **basis of a saturated subgroup of the positive rationals**. Explicitly, for every integer \(d\ge2\), a product of integer powers of these numbers is a rational \(d\)-th power **if and only if every exponent is divisible by \(d\)**. In particular they are multiplicatively independent.

**Length seven, all heights.** Using [Julsgaard's Theorem 10.4](https://aixiv.online/pdf/2612.03214#page=24) for disjoint equal-LCM blocks, \(L>2^{27}\). Condition (1) holds: at \(k=7,L=2^{27}\) its right side is less than \(21,000,000\), and the ratio of the right side to \(L\) then decreases. This gives **12 simultaneously independent classes modulo every prime**, not merely a list of individual nonsquare ratios. For example, no nonempty choice of an even number of terms from each block (zero from one allowed) has square product: its exponents sum to zero modulo 2 in each block, and the two seven-term blocks have odd size.

**All lengths, stronger subproduct bound.** For any \(2\le h<k\), and any two \(h\)-element subproducts, one from each block, the positive \(h\)-th root of their ratio has degree exactly \(h\) once
\[
 L>10k^2(330\log k+650).
\]
Indeed for any prime \(p\mid h\) their signed indicator vectors have zero sums in each block modulo \(p\) and are nonzero. The prime-specific estimate (2) below applies. A smaller field degree would force the ratio to be a rational \(p\)-th power for some \(p\mid h\), by taking norms of the root and comparing all valuations. This strengthens the earlier grid-based subproduct argument: **all proper equal-sized selections now have full degree beyond the same quadratic-log threshold**.

None of these conditions rules out a collision satisfying them. The new step is to approximate the extra radical together with its derivative at infinity. The logarithmic derivative eliminates it without ever paying degree proportional to the large prime exponent.

## 1. Prime-specific estimate

Fix a prime \(p\), and put
\[
 S=k(110\log p+220\log k+650).
\]
We show independence modulo \(p\) provided
\[
 L>10k S.                                                            \tag{2}
\]
Assume (2) but independence fails. Then there are \(u_i,v_j\in\{0,\ldots,p-1\}\), not all zero, with
\(\sum u_i=pA,\sum v_j=pB\) and
\[
 M(n,m)=z^p,\qquad M(x,y)=\prod_i(x+i)^{u_i}\prod_j(y+j)^{v_j}.
\]
Indeed reduce the exponents in the proposed relation, including those on the two denominators. The positive root \(z\) is an integer since \(M(n,m)\) is integral. Write \(E=A+B\le2k-2\).

The curve \(P=aF(y)-bF(x)=0\) is absolutely irreducible by [Rakaczki, Theorem 4](https://www.impan.pl/shop/en/publication/transaction/download/product/83210#page=4), after translations to falling factorials. On this curve each grid point \((-i,-j)\) is smooth, with \(x+i,y+j\) both uniformizers. The order of \(M\) there is \(u_i+v_j\). If every such order is divisible by \(p\), then \(u_i=c\ne0\) and \(v_j=p-c\) throughout, forcing \(p\mid k\) and \(r^{p-c}\) a rational \(p\)-th power. Thus \(r\) itself is a rational \(p\)-th power. We handle that exceptional case separately in §3.

## 2. Low-height auxiliary function

Set \(D=10k\), \(T=13k\), \(R=128k^2\), \(\rho=r^{1/k}\) positive. With variable \(w=1/x\), the positive branch near infinity and the positive radical on it have expansions
\[
 y=\rho x C(w),\quad z(x)=\rho^B x^E W(w),\qquad
 \prod_i(C+i\rho^{-1}w)=\prod_i(1+iw),\quad C(0)=1,
\]
\[
 W=\prod_i(1+iw)^{u_i/p}\prod_j(C+j\rho^{-1}w)^{v_j/p}.
\]
All products use branches at 1. This is the actual point at \(x=n\), since the positive root \(y\) is unique there. The following bounds hold also on replacing \(\rho\) by any complex root of \(\rho^k=r\).

* On \(|w|\le1/R\), Rouché on \(|C-1|=1/(4k)\) against \(C^k-1\) gives a unique simple solution inside. Indeed \(|C^k-1|\ge 1/4-(e^{1/4}-1-1/4)>0.21\), whereas the perturbation is at most \(2e^{1/4}(e^{1/128}-1)<0.021\); the comparison polynomial has one root inside. All factors in \(W\) stay near 1 and \(|W|\le e^{1/4+2/128}<2\).
* With \(q=\rho^{-1}\) left indeterminate, the coefficient of \(w^\ell\) in \(C\) for \(\ell>0\) is a polynomial of degree at most \(\ell\) in \(q\), denominator dividing \(k^{2\ell-1}\). Indeed isolate \(k(C-1)\) in the equation; every other term with a factor \(C-1\) either has at least two such factors or also carries a power of \(w\). Induction gives both claims. In \(C^j W^s\) for \(s=0,1\), degree at most \(\ell\) still holds and the denominator divides \((kp)^{2\ell}\). For this use that \(\binom{u/p}{h}\) has denominator dividing \(p^{2h}\): the other prime powers cancel against \(h!\) by counting multiples in the progression \(u-pi\), and \(v_p(h!)\le h\).

Seek integer polynomials \(Q_0,Q_1\) with \(y\)-degrees below \(k\) and total degrees at most \(D,D-E\), respectively, such that the first \(T\) Taylor coefficients, starting at order zero, of
\[
 w^D H(1/w),\qquad H(x)=Q_0(x,y(x))+z(x)Q_1(x,y(x))
\]
vanish at zero. Reduction modulo \(\rho^k=r\) imposes at most \(13k^2\) homogeneous rational conditions, against
\(N=k(2D-E+3-k)\) unknowns, between \(17k^2\) and \(21k^2\). In a normalized monomial, all powers of \(\rho\) at each of these orders lie between \(-13k\) and \(2k-2\). Thus a common denominator is
\((kp)^{26k}a^2 b^{13}\). Before clearing denominators each coordinate in the basis of powers \(0,\ldots,k-1\) is bounded by \(2^{6k+2} R^{13k}\), by Cauchy's bound on the circle and Fourier inversion at the \(k\) roots (their common modulus is \(>1\)). This formal reduction works even if the binomial is reducible. The resulting integer matrix entries are bounded by
\[
 H_0=2^{\lceil k(26\log p+52\log k+144)\rceil}.
\]
Pigeonhole vectors with entries \(0,\ldots,U\), \(U=(4NH_0)^4\). The number of images is at most \((3NH_0U)^{13k^2}<(U+1)^N\), so their difference gives a nonzero vector. In particular the combined coefficient sum norm of \(Q_0,Q_1\) is at most \(NU\le 2^{S-2}\).

On \(|x-n|\le n/2\) the Taylor bound (or the maximum principle after division by \(w^T\)) now yields
\[
 |H(x)|\le 2^{S+6k+2} R^{13k}(n/2)^{-3k}=:B_0,\qquad
 |H'(n)|\le 2B_0/n.
\]
Since \(m\le8(n+k)\le9n\), condition (2) gives
\[
 B_0<1,\qquad pF(n)aF'(m)\,2B_0/n<1;
\]
for instance the extra product before \(2B_0/n\) is at most \(p8^k k(10n)^{2k-1}\).

## 3. Eliminating the radical without a high-degree resultant

We will repeatedly use the following observation. A nonzero integer polynomial \(G(x,y)\) of degree at most \(22k\), coefficient sum norm at most \(2^{3S}\), and not divisible by \(P\), cannot vanish at \((n,m)\). Indeed \(\mathrm{Res}_y(P,G)\) is nonzero with coefficient sum norm at most
\[
 (23k)!\,2^{3kS}\|P\|_1^{22k}<2^{5kS},
\]
by the Sylvester determinant, since \(\|P\|_1\le 2\cdot8^k(2k)^k\). A positive integer root divides the nonzero constant after removing powers of \(x\), contrary to (2).

If \(p\mid k\) and \(r=(u/v)^p\) in lowest terms, repeat §2 using only \(Q_0\) and reducing modulo \(\rho^{k/p}=u/v\). The denominator \((kp)^{26k}a^2 b^{13}\) still works since \(a=v^p,b=u^p\), and Fourier inversion uses the smaller set of roots of this binomial, all of the same modulus as before. There are at most \(13k^2/2\) conditions and at least \(9.5k^2\) unknowns, so the same coefficient bound works. Then \(H(n)=Q_0(n,m)\) is an integer of modulus below one, contradicting the observation because \(\deg_y Q_0<k\). This disposes of the exceptional case in §1.

We can now assume \(p\nmid u_i+v_j\) for some cell. Let
\[
 \mathcal D=aF'(y)\partial_x+bF'(x)\partial_y,
 \quad U(x)=\sum_i u_i F(x)/(x+i),\quad V(y)=\sum_j v_j F(y)/(y+j),
 \quad K=a(F'(y)U(x)+F'(x)V(y)).
\]
Along the curve \(\mathcal D\) is tangent, and \(pF(x)\mathcal D z=Kz\) since \(F(y)=rF(x)\). Both \(H(n)\) and \(pF(n)aF'(m)H'(n)\) are integers, the latter by this formula. The strict bounds in §2 force both to vanish. If either polynomial \(Q_i\) is identically zero the other contradicts the observation directly. Otherwise eliminate \(z\) between the two equations:
\[
 G=pF(x)(Q_1\mathcal D Q_0-Q_0\mathcal D Q_1)-KQ_0Q_1=0
 \quad\text{at }(n,m).
\]
This uses no division at the point. The degree is at most \(22k\), and \(\|G\|_1\le 2^{3S}\) by submultiplicativity, using \(\|F\|_1\le(2k)^k\), \(\|U\|_1,\|V\|_1\le kp(2k)^k\), and the derivative factors at most \(10k\) on the \(Q_i\).

If \(P\mid G\), then on the curve
\[
 d\log((Q_0/Q_1)^p)=d\log M
\]
as rational logarithmic differentials, since \(Q_i\) are nonzero in its function field and \(\mathcal D\) is nonzero there. Taking residues at the selected grid cell makes a multiple of \(p\) equal to \(u_i+v_j\), impossible. Thus the resultant observation contradicts this last vanishing. This proves (2).

## 4. From bounded primes to every exponent

The prime-valuation matrix of the \(t\) ratios in the theorem has finitely many nonzero rows and entries of absolute value at most \(L+4\). Under (1), applying (2) to \(p=2\) gives a nonzero \(t\)-rowed minor, whose determinant has absolute value at most \((t(L+4))^t\). Any prime giving dependence divides that same determinant, so its logarithm is at most \(t\log(t(L+4))\), and (1) again gives (2), a contradiction. This proves independence modulo every prime. For a composite exponent, successively divide all exponents by each prime factor, using positivity of the rationals. An ordinary multiplicative relation would have exponents divisible by every integer, hence all zero. This proves the theorem.

**Context.** The only finite search input is Julsgaard's stated length-seven result for the all-heights specialization. The general statements do not require it, abc, or estimates on the individual grid masses. No priority or full-resolution claim is made.
