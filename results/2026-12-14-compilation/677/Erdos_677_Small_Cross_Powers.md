# Erdős #677: every cross-gcd is subpower at superexponential height

**Partial theorem.** Let \(0\le n<m\), \(M_k(n)=M_k(m)\), where \(M_k(t)=\operatorname{lcm}(t+1,\ldots,t+k)\). Put \(L=\log(m+k)\). For sufficiently large \(k\), uniformly for \(1\le i,j\le k\) and integers \(2\le d\le k^{1/8}\),
\[
 \log\gcd(n+i,m+j)\le 4L/d+Ckd^2                                    \tag{1}
\]
with an absolute constant \(C\). In particular, as \(k\to\infty\) with \(L/k\to\infty\), **every prime power dividing any term in either block is at most \(m^{o(1)}\)**. More quantitatively, every cross-gcd and every such prime power \(q\) satisfies
\[
 \log q\ll k^{1/3}L^{2/3}+k^{-1/8}L.                                  \tag{2}
\]
Every term must then have \(\gg\min\{(L/k)^{1/3},k^{1/8}\}\) distinct prime factors. These bounds do not require disjointness. They do not exclude a pair with all terms sufficiently smooth.

Compare [Bianchetti, *Prime-Power Transport and a Three-Site Reduction*](https://ijmttjournal.org/index.php/archive/IJMTT-V72I9P101) on diagonal transport and [Julsgaard, Proposition 10.2](https://aixiv.online/pdf/2612.03214#page=23) on local branches at length seven. The key here is a uniform **upper** bound on contact order by rescaling at an auxiliary prime of size about \(k/d\). Research proof draft; no priority claim.

## 1. Local coordinates and the issue of exact zeros

Write \(K=k-1,\ J=\operatorname{lcm}(1,\ldots,k)\), \(P_k(X)=\prod_{h=1}^k(X+h)\), \(r=P_k(m)/P_k(n)>1\). In lowest terms the numerator and denominator of \(r\) divide \(J\): for each prime power \(q\), the excess number of block multiples beyond the first, taken with positive part, changes by at most one, and vanishes for \(q\ge k\). Summing over powers of each prime gives its valuation in \(P_k/M_k\). Thus \(\log J=O(k)\) by Chebyshev, and \(m+1\le J^{1/k}(n+k)\).

For \(a=i-1,\ b=j-1\), write
\[
 U_a(T)=\prod_{-a\le h\le K-a,\ h\ne0}(1+T/h),\quad f_a(T)=TU_a(T),
 \qquad u_a=(-1)^a a!(K-a)!.
\]
At \(z=n+i,\ w=m+j\) we have
\[
 f_b(w)=\lambda f_a(z),\qquad \lambda=r u_a/u_b=A/B,\quad (A,B)=1,\quad B>0.
\]
Here \(\max(|A|,B)\le J2^K\), since \(u_a/u_b\) is a signed ratio of binomial coefficients. Write \(R(Z)\) for the unique formal solution \(f_b(R(Z))=\lambda f_a(Z),\ R(0)=0\).

**Contact lemma.** For \(k\) sufficiently large, every nonzero polynomial \(Q\in\mathbb Q[Z,W]\) of total degree at most \(d\le k^{1/8}\), \(d\ge2\), satisfies
\[
 \operatorname{ord}_{Z=0}Q(Z,R(Z))\le40d^2.                           \tag{3}
\]

Assuming this for now, put \(D=BJ,\ V(X)=R(DX)/J\). The equation
\[
 V U_b(JV)= A X U_a(DX)
\]
has integer coefficients and linear coefficient one on the left. Thus \(V\in X\mathbb Z[[X]]\) by recursion. Its degree-\(h\) coefficient for \(h\ge1\) has size \(\le\exp(C_1kh)\). Indeed on \(|W|=1/(8k)\), \(|f_b(W)|\ge1/(16k)\); for \(|Z|\le1/(100k(1+|\lambda|))\) the other side has smaller modulus. Rouché gives a single simple root in the disk, and Cauchy's estimate followed by \(Z=DX\) gives the claim. The coefficients through order \(t\) of \((DX)^u(JV(X))^v\) for all \(u,v\ge0\) have size \(\le\exp(C_2kt)\) for \(t\ge1\): use compositions of each order; terms with \(u+v>t\) vanish there.

Set \(N=\binom{d+2}2,\ t=\lfloor N/2\rfloor\ge d^2/4\). There is a nonzero integer polynomial \(Q\) of degree at most \(d\) and log-height \(O(kd^2)\) such that the first \(t\) coefficients of \(Q(DX,JV(X))\) vanish. Indeed these are \(t\) homogeneous equations with coefficient size \(\le H=\lceil\exp(C_2kt)\rceil\) in \(N\) unknowns. Vectors with entries between \(0\) and \(U=4NH+1\) have at most \((2NUH+1)^t<(U+1)^N\) images. Subtract two giving the same image. By (3),
\[
 Q(DX,JV(X))=c_s X^s+\cdots,\qquad t\le s\le40d^2,\qquad 1\le|c_s|\le \exp(O(kd^2)).
\]

Put \(g=\gcd(z,w)\). For every prime \(\ell\) with \(v_\ell(g)>v_\ell(D)\), the value \(x=z/D\) belongs to \(\ell\mathbb Z_\ell\), and \(w/J=V(x)\). Indeed the series converges and both sides solve the displayed equation for \(V\) in \(\ell\mathbb Z_\ell\); the difference of the left sides factors as the difference of the arguments times a unit.

* If \(Q(z,w)\ne0\), then \(g^s\mid D^s Q(z,w)\), by evaluating the series at these primes. Thus \(\log g\le(d/s)L+O(k)\).
* If \(Q(z,w)=0\), divide the evaluated series by \(x^s\). Then \(v_\ell(c_s)\ge v_\ell(g)-v_\ell(D)\), so \(g\mid D c_s\), giving \(\log g=O(kd^2)\). We have not assumed the auxiliary polynomial avoids the integer point.

These prove (1). For (2) take \(d\) of order \(\min\{(L/k)^{1/3},k^{1/8}\}\) when this is at least two; otherwise the trivial bound suffices. Each term's prime powers divide some cross-gcd by equality of the LCMs; both blocks' terms have log-size \(L+O(1)\) when \(L/k\to\infty\). This proves the consequences.

## 2. A finite-field fact about short consecutive products

Write \(F_s(T)=\prod_{h=0}^{s-1}(T-h)\). For each \(s\ge8\) there is a nonzero integer \(E_s\) with \(\log|E_s|=O(s^3\log(2s))\) such that over \(\overline{\mathbb F}_p\), for \(p>2s\) not dividing \(E_s\), every irreducible component of
\[
 F_s(Y)=cF_s(X),\qquad c\ne0,
\]
having degree \(\le s/2\) is a line coming from \(Y=X\) or \(Y=s-1-X\).

In characteristic zero, the \(s-1\) critical points are simple, one strictly between each pair of roots. The absolute values of extrema increase strictly moving away from the center on either side: on translating one step to the right use
\[
 |F_s(t+1)/F_s(t)|=|(t+1)/(t-s+1)|>1\quad ((s-2)/2<t<s-1).
\]
For the even central interval its extremum is at \((s-1)/2\). Reflection gives \(F_s(s-1-t)=(-1)^s F_s(t)\). Thus for odd \(s\) all critical values are distinct; for even \(s\) there is one single value \(u\) at the center and a set \(V\) of \((s-2)/2\) doubled values. Both \(\sum_{v\in V}v\) and \(u+\sum_{v\in V}v\) are nonzero, by alternating signs and strictly increasing absolute values ordered outward. None of the critical values is zero.

Simplicity, multiplicities, nonvanishing and the nonzero sums persist excluding primes dividing an integer of the claimed size. Exclude primes dividing the discriminant of \(F_s'\). The resultant \(\Delta(T)=\operatorname{Res}_X(F_s(X)-T,F_s'(X))\) has log-height \(O(s^2\log(2s))\) by the Sylvester determinant. For odd \(s\) use \(G\) its primitive part; for even \(s\), \(u=F_s((s-1)/2)\) is rational of log-height \(O(s\log(2s))\) and take \(G\) the primitive integer polynomial with roots the doubled values, so \(\Delta\) is proportional to \((T-u)G(T)^2\). This \(G\) is defined over the rationals by Galois invariance. Its log-height is \(O(s^2\log(2s))\): its leading coefficient divides that of \(\Delta\) by Gauss's lemma, and its roots have absolute value at most \(s^s\). Exclude divisors of the leading coefficients of \(G,\Delta\), the constant coefficient and discriminant of \(G\), and in the even case the numerators and denominators of \(u,G(u)\) and the two nonzero sums (computed from the leading two coefficients of \(G\)). The product of these nonzero integers and the first discriminant, in absolute value, works as \(E_s\); the discriminant determinant costs \(O(s^3\log(2s))\) in logarithm. These exclusions preserve the factorization of \(\Delta\) up to a nonzero scalar, and hence the critical-value properties.

The leading form \(Y^s-cX^s\) has distinct linear factors, so there are no repeated components or singularities at infinity. Finite singularities are ordinary nodes: they occur at pairs of critical points with matched values, and the nonzero second derivatives give distinct tangent lines. Thus a component of degree \(e\) and the residual curve meet at \(e(s-e)\) distinct nodes by Bézout. A line can only be one of the stated lines: an affine map preserving \(\{0,\ldots,s-1\}\) preserves its mean and has slope of square one by summing squared deviations, whose sum \(s(s^2-1)/12\) is nonzero. Vertical and horizontal lines are impossible.

For odd \(s\) there are at most \(s-1\) nodes, too few for \(2\le e\le s/2\). For even \(s\) the multiplicity function of critical values is \(w=2\mathbf1_V+\mathbf1_{\{u\}}\). The node count is the scalar product of \(w\) and its dilation by \(c\), **as integer-valued functions on the field**, bounded by \(\sum w^2=2s-3\). If \(c\ne1\) it is at most \(2s-5\): a loss at most one would mean squared distance at most two. The functions would then be equal or differ only by exchanging weights 0 and 1 or weights 1 and 2 at two positions (their multisets of values agree). This would preserve either \(V\) or \(V\cup\{u\}\), impossible by their nonzero field sums. Thus again there are too few nodes for \(2\le e\le s/2\). For \(c=1\) the two symmetry lines meet once and together meet the remaining degree-\(s-2\) curve in \(2(s-2)\) further nodes; there are no triple points. This exhausts all \(2s-3\) nodes, so the residual curve is irreducible by Bézout.

For two **consecutive degrees** \(s,s+1\) the corresponding separated equation is absolutely irreducible in every characteristic: assign weights \(s,s+1\) to the variables of degrees \(s+1,s\), respectively. The top weighted form is a binomial of coprime exponents, irreducible by the primitive exponent vector in the Laurent polynomial ring (and with no monomial factor). No nonconstant factorization is possible.

## 3. Choosing the auxiliary prime

Reflection, using \(f_a(-T)=-f_{K-a}(T)\), and swapping variables let us assume \(0\le a\le b\le K/2\) in proving (3). These operations preserve contact order because both local coordinates are parameters at the origin with nonzero derivative. The coefficient \(\lambda\) may change to its negative or reciprocal or both. If the resulting offsets are equal, its absolute value is \(r\) or \(1/r\), not one: the original factorial coefficients have equal absolute values.

Write \(S_h=\sum_{-h\le t\le K-h,\,t\ne0}1/t=H_{K-h}-H_h\), with \(H_j=\sum_{t=1}^j1/t\). This is strictly decreasing in \(h\). For distinct \(h,h'\), the reduced numerator of \(S_h-S_{h'}\) has log-size \(O(|h-h'|\log k)\) since the difference uses at most \(2|h-h'|\) unit fractions.

Set \(N_0=4d\). Choose a prime \(p\) with
\[
 k/(3N_0)< p< k/N_0,\qquad p\nmid\prod_{s=8}^{4N_0}E_s.
\]
The latter product has log-size \(O(d^4\log(2d))=O(k^{1/2}\log k)\). We impose the following additional choices, writing \(h=b-a,\ h'=K-a-b\).

1. If \(h\ge k^{0.73}\), take \(p\) in \(((K-a-k^{0.73}/2)/N_0,(K-a)/N_0]\). Thus \(\lfloor(K-a)/p\rfloor>\lfloor(K-b)/p\rfloor\), also larger than \(\lfloor b/p\rfloor\).
2. If \(h<k^{0.73}\) but \(h'\ge k^{0.86}\), take the same interval with \(0.86\) instead of \(0.73\), giving \(\lfloor(K-a)/p\rfloor>\lfloor b/p\rfloor\). If \(a\ne b\), also avoid prime divisors of the numerator of \(S_a-S_b\).
3. Otherwise use the whole allowed band, avoiding prime divisors of the numerators of \(S_a-S_b\) and \(S_a-S_{K-b}\) whenever nonzero.

These choices are possible uniformly for large \(k\). For the narrow intervals with left endpoint \(x\asymp k/d\), the length is \(\gg k^{0.73}/d\gg x^{2/3}\) and at most \(x^{0.99}\) eventually. By the prime number theorem for short intervals (e.g. [Guth–Maynard, Corollary 1.3](https://arxiv.org/pdf/2405.20552#page=2)), the sum of logs of primes there is asymptotic to the interval length. This is \(\gg k^{0.605}\) in case 1 and \(\gg k^{0.735}\) in case 2, enough even after excluding the extra numerator of log-size \(O(k^{0.73}\log k)\) in case 2. In case 3 the ordinary prime number theorem gives \(\gg k^{0.875}\), dominating the extra \(O(k^{0.86}\log k)\). Both narrow intervals lie in the stated band for sufficiently large \(k\). Also \(p^2>k\).

## 4. Reduction and blow-up: proof of (3)

Write
\[
 f_c(pT)/p=G_c(T)V_c(T),\qquad
 G_c(T)=T\!\!\prod_{-\lfloor c/p\rfloor\le t\le\lfloor(K-c)/p\rfloor,\ t\ne0}(1+T/t),
 \qquad V_c(T)=\prod_{-c\le t\le K-c,\ p\nmid t}(1+pT/t).
\]
These polynomials are \(p\)-integral, \(V_c\equiv1\pmod p\), and the degrees of \(G_c\) are either \(\lfloor K/p\rfloor\) or \(\lfloor K/p\rfloor+1\), hence between \(N_0\) and \(3N_0+1\) since \(N_0p\le K\). Thus Section 2 applies.

In each change below the transformed implicit equation is integral over \(\mathbb Z_p\), vanishes at the origin and has unit derivative there in the dependent variable. Its formal local solution is integral coefficientwise and reduces to the local solution of the reduced equation. Transform \(Q\) by the same invertible linear substitution, and multiply by a scalar so its coefficients are integral with at least one unit. Its reduction is nonzero of degree at most \(d\). The contact order in characteristic zero is unchanged by the substitution and can only increase upon reduction. Consequently, if the reduced local branch belongs to a component of degree \(>d\) in a reduced equation of degree \(\le40d\), Bézout bounds the original order by \(40d^2\): the branch is smooth there and its component cannot divide the reduced auxiliary polynomial. Reduction is used only after the indicated normalizations.

If \(v_p(\lambda)>0\), take \(Z=pX,\ W=\lambda pY\) and divide by \(\lambda p\). The equation reduces to \(Y=G_a(X)\) since \(p^2>k\), a graph of degree \(>d\). For negative valuation exchange variables first. If \(\lambda\) is a unit, take \(Z=pX,\ W=pY\) and divide by \(p\). The reduction is
\[
 G_b(Y)=\bar\lambda G_a(X).
\]
These are translated, scaled consecutive products, and Section 2 applies unless the component through the origin is a symmetry line. Such a line is \(Y=X\) or \(Y=-X\), since it passes through the origin. The two truncated offset counts must then agree in the same or reversed order, respectively (all offsets are much smaller than \(p/2\)). The prime choices rule out both in case 1 and the reversed order in case 2.

For the negative line reflect the second variable again, replacing \(b\) by \(K-b\) and \(\lambda\) by \(-\lambda\). We are left with \(G_a=G_b=G\) as rational polynomials and \(\lambda\equiv1\pmod p\) by the tangent. If \(a\ne b\), the prime choice ensures \(S_a-S_b\) is a \(p\)-unit: the terms with denominators divisible by \(p\) cancel exactly. Write \(e=1\) in this case. If \(a=b\), take \(e=v_p(\lambda-1)\ge1\), finite since \(|\lambda|\ne1\).

Substitute \(Y=X+p^e T\) into the **unreduced** equation
\[
 G(Y)V_b(Y)-\lambda G(X)V_a(X)=0
\]
and divide by \(p^e\). When \(a=b\), reduction gives
\(G'(X)T=G(X)\,\overline{(\lambda-1)/p^e}\).
When \(a\ne b\), reducing the first-order expansion gives
\[
 G'(X)T=G(X)\left(\overline{(\lambda-1)/p}+\overline{S_a-S_b}\,X\right).
\]
Indeed \(V_c(X)\equiv1+pX\sum_{p\nmid t}1/t\pmod{p^2}\) over the indicated offsets. In either case the right side is \(G\) times a nonzero polynomial of degree at most one. Since \(G\) has simple roots, the common factor with \(G'\) has degree at most one and is nonvanishing at zero since \(G'(0)=1\). After cancellation, the graph is irreducible, of degree at least \(\deg G-1>d\) and at most \(3N_0+2\le40d\). The derivative in \(T\) at the origin is a unit. The Bézout argument proves (3) and completes the proof.

## 5. Elementary all-length fallback, including exact tangencies

For disjoint blocks with \(k\ge2\), one may avoid the auxiliary prime for a weaker explicit estimate. With the notation of Section 1, let \(z=gu,w=gv\) and \(R_0=J2^K\). The normalized identity implies
\[
 g\mid J(Bv-Au),
\]
since for \(v_\ell(g)>v_\ell(J)\) the two \(U\)-values are each 1 modulo \(\ell^{v_\ell(g)-v_\ell(J)}\). Unless \(Bv=Au\), this gives \(g^2\le2JR_0(m+k)\).

In the exact case \(u=B,v=A\), so \(v>u\). The integer polynomial \(U_b(JvT)-U_a(JuT)\) has root \(g/J\). Its first nonzero coefficient occurs in degree one or two: otherwise, with \(T_a=\sum_{-a\le h\le K-a,\ h\ne0}h^{-2}\), comparing the first two coefficients of the formal logarithms forces \(vS_b=uS_a\) and \(v^2T_b=u^2T_a\). The first identity with \(v>u\) either puts both offsets at the center or places \(b\) strictly closer to the center than \(a\), since \(S_a\) is strictly decreasing and antisymmetric. But \(T_a\) strictly increases toward the center by direct differencing, contradicting the second identity. Factoring off the initial power of \(T\), the rational-root test gives \(g\le2k^2J^3R_0^2\) from the first coefficient bound. This fallback gives \(g\le\exp(O(k))\sqrt{m+k}\); unlike (1), it does not force subpower cross-gcds as \(L/k\to\infty\).

