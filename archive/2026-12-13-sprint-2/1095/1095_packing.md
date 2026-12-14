# A four-block Fourier sieve for Erdős–Selfridge #1095

**Status:** unconditional proof candidate, not externally reviewed. This strengthens the accompanying low-degree sieve. It is not a resolution of the conjectural order of growth, and no priority claim is made.

For integers \(k\ge2\), put
\[
 A_k=\{n\ge k:\gcd(\binom nk,k!)=1\},\qquad
 g(k)=\min\{n>k+1:n\in A_k\},\qquad
 \Delta_k=\prod_{p\le k}\prod_{j=0}^{\lfloor\log_p k\rfloor}
 \left(1-\frac{\lfloor k/p^j\rfloor\bmod p}{p}\right).
\]
Throughout, \(p\) ranges over primes, logarithms are natural, and \(\gamma\) is Euler's constant. Define
\[
 S(q)=\sum_{j\ge1}(j+q)^{-2},\quad
 \beta=1-\gamma+\log(4/\pi),\quad
 C=\beta-\int_{0.27}^{0.87}\!S(q)\big(\min(1,2q)-3/4\big)\,dq .
\]

**Theorem.** One has \(C<0.587\). For every fixed \(\varepsilon>0\) and sufficiently large \(k\), every interval \(I\) of \(H\) consecutive integers at least \(k\), with \(\log H\ge(C+\varepsilon)k\), satisfies
\[
 |I\cap A_k|=H\Delta_k(1+O((\log k)^{-1/2})).
\]
In particular \(\limsup_{k\to\infty}\log g(k)/k\le C<0.587\).

The new step is the four-way Hölder estimate in §3. The exact rational certificate in §5 bounds the exponent by 0.586936; a numerical evaluation of the integral suggests about 0.586908. No numerical estimate is needed as a hypothesis.

## 1. Splitting the primes and projecting the soft conditions

Write \(q_p=\{k/p\}\), the fractional part. Let \(\mathcal H\) consist of the primes
\[
 k/\sqrt{\log k}<p\le k,\qquad 0.27\le q_p\le 0.87,
\]
returning at most three primes to the complement so that \(m=|\mathcal H|\) is divisible by four. These are called hard primes; the other primes up to \(k\) are soft. In particular \(m\asymp k/\log k\) by the prime number theorem, since already \(\lfloor k/p\rfloor=1\) supplies a fixed positive proportion. The full model is uniform on residues modulo
\(L=\prod_{p\le k}p^{1+\lfloor\log_p k\rfloor}\); its base-\(p\) digits are independent by CRT. Write \(\mathbb E_0\) for this expectation. By Lucas's criterion all relevant digits of \(n\) must be at least those of \(k\). Thus the model density is exactly \(\Delta_k\).

Here are the necessary low-degree facts, with hard primes entirely omitted. Put \(y=k^{2/3}\). Impose exactly all digits for soft \(p\le y\) and the units digit when soft \(p>y\) and \(q_p=\{k/p\}\ge1/2\). Their conjunction has indicator \(E\) and period \(M\) the product of the indicated small-prime powers and large single primes. Remaining soft failures \(b_i\), \(1\le i\le r\le2k\), have probabilities \(u_i\) and log-period costs \(w_i\): \((q_p,\log p)\) for the units place, \((\lfloor k/p\rfloor/p,2\log p)\) for the next place. These are independent of each other and of \(E\) in the model. Put
\[
 F=\prod_i(1-b_i),\quad Z=\sum_i b_i,\quad
 D=\prod_i(1-u_i),\quad d=\sum_i u_iw_i+\sqrt k\log^2 k,
\]
\[
 P=\sum_{S:\sum_{i\in S}w_i\le d}
 \prod_{i\in S}(u_i-b_i)\prod_{i\notin S}(1-u_i),\qquad B=EP.
\]
Orthogonality of the centered products gives \(\mathbb E_0(F-P)^2=D\tau\),
\(\mathbb E_0 P^2=D(1-\tau)\), where
\(\tau=\Pr_0(\sum_i w_i b_i>d)\le\exp(-\log^2 k/4)\) by Hoeffding (\(\sum_i w_i^2\le8k\log^2 k\)). Indeed the squared norm of each summand is \(D\prod_{i\in S}u_i\prod_{i\notin S}(1-u_i)\). Thus
\[
 U:=\mathbb E_0 |B|^2=\mathbb E_0(E)D(1-\tau)>0,\qquad
 \mathbb E_0 Z|B|^2\le r\,\mathbb E_0(E)D\tau=o(U)
\]
since \(ZP^2=Z(P-F)^2\).

Expand \(B(n)=\sum_{\alpha\in\mathcal A}c_\alpha e(\alpha n)\), where \(e(t)=e^{2\pi i t}\), frequencies are distinct modulo one, and \(\sum|c_\alpha|^2=U\). Every frequency comes from some retained summand whose period divides \(M\) times a product of coordinate moduli of size at most \(e^d\). Consequently **any difference** of two frequencies in \(\mathcal A\) has denominator at most
\(J=M e^{2d}\), with no hard prime factor. The factor \(M\) appears only once by taking the least common multiple.

At the zero failure vector \(P=1-\tau\), by direct substitution, so
\[
 (1-Z)|B|^2\le EF\le |B|^2/(1-\tau)^2.
\]

## 2. Exact local weights and their fourth moments

For hard \(p\), define the normalized units indicator
\[
 \psi_p(n)=\frac{1_{n\bmod p\ge k\bmod p}}{1-q_p},\qquad
 w_p(h)=|\widehat\psi_p(h)|\quad(h\in\mathbb Z/p),
\]
using normalized Fourier coefficients. Then \(w_p(0)=1\), \(0\le w_p\le1\), and
\[
 A_p:=\sum_{h\ne0}w_p(h)^4=A(q_p)+O(p^{-2}),\qquad
 A(q)=
 \begin{cases}
 q^3(2/3-q)/(1-q)^4,&q\le1/2,\\
 2/(3(1-q))-1,&q\ge1/2 .
 \end{cases}
\]
Indeed let \(l=p\min(q_p,1-q_p)\). The shorter of the interval and its complement has length \(l\le p/2\), and off zero the two unnormalized indicator transforms agree in magnitude. The number of ordered additive quadruples (two equal pair sums modulo \(p\)) in an interval of length \(l\) is \((2l^3+l)/3\), from summing squares of the triangular pair counts without wrap after translation. Orthogonality therefore gives
\[
 A_p=\frac{(2l^3+l)/(3p^3)-(l/p)^4}{(1-q_p)^4}.
\]
The error term is uniform on the indicated range. Put \(\Psi_{\mathcal T}=\prod_{p\in\mathcal T}\psi_p\), for \(\mathcal T=\mathcal H\) or \(\mathcal H\) minus one prime.

## 3. Resonance packing without an expansion penalty

Put
\[
 R=\lceil J k^4 k^{3m/4}\rceil,
 \qquad V=\sum_{j=1}^{k^2}V_j,
\]
where the independent \(V_j\) are uniform on \(0,\dots,8R-1\). Here \(J=M e^{2d}\) was defined in §1. Write \(\mathbb E^{[a]}\) for expectation at \(n=a+V\) for any integer \(a\). If the denominator of \(\lambda\) divides \(L\), is at most \(k^2\), and is coprime to all \(p\in\mathcal T\), then uniformly
\[
 \left|(\mathbb E^{[a]}-\mathbb E_0)
 \left[e(\lambda n)\Psi_{\mathcal T}(n)|B(n)|^2\right]\right|
 \le O(e^{-c m})U. \tag{*}
\]
Here \(c>0\) is absolute, allowed to decrease.

Expand the quadratic form using frequencies \(\alpha,\alpha'\in\mathcal A\) and the hard kernel using vectors \(h=(h_p)_{p\in\mathcal T}\). A term has frequency
\[
 \xi=\alpha-\alpha'+\lambda+\sum_{p\in\mathcal T} h_p/p
\]
and kernel coefficient of magnitude \(w(h)=\prod_p w_p(h_p)\). Exact resonances \(\xi\equiv0\pmod1\) drop out of the difference of expectations. For \(\|\xi\|>1/(4R)\), where \(\|\cdot\|\) is distance to the nearest integer, the finite geometric sum bounds the one-step average by \(1/(16R\|\xi\|)\le1/4\). The full average is at most \(4^{-k^2}\) in absolute value. The absolute row and column sums from these terms are at most \(L k^m4^{-k^2}\), negligible since \(L\le k^{2k}\).

For the remaining terms \(0<\|\xi\|\le1/(4R)\) fix a row \(\alpha\) and the shift \(\lambda\). Three facts follow directly from rational spacing.

1. Each such vector has more than \(3m/4\) nonzero coordinates. Otherwise \(\xi\) has denominator at most \(J k^2 k^{3m/4}\le R\), forcing nonzero distance at least \(1/R\).
2. For each \(h\) at most one column is possible. Two would give a nonzero soft difference of denominator at most \(J\) within \(1/(2R)\) of zero.
3. Distinct candidate vectors differ in more than \(3m/4\) coordinates. Subtract their frequencies: the row and the shift cancel, leaving a soft difference and the differing hard residues divided by their primes. The result cannot be integral: multiply by the soft denominator and all differing primes and reduce modulo one differing prime. If the vectors differed in at most \(3m/4\) positions, the denominator would be at most \(J k^{3m/4}\le R\), impossible.

The same facts hold with row and column interchanged. For a fixed row write \(\mathcal C\) for its candidate vectors, padding by a fixed zero if one hard prime was removed. Partition the \(m\) coordinates into four equal blocks \(D_1,\dots,D_4\). By fact 3 the projection onto **each** block is injective on \(\mathcal C\). Thus by fact 1, then Hölder, then injectivity,
\[
 \begin{aligned}
 \sum_{h\in\mathcal C}w(h)
 &\le 12^{-3m/16}
 \sum_{h\in\mathcal C}\prod_{p\in\mathcal T}
   \big(12^{1_{h_p\ne0}}w_p(h_p)^4\big)^{1/4}\\
 &\le 12^{-3m/16}\prod_{i=1}^{4}
 \left(\sum_{h\in\mathcal C}\prod_{p\in D_i\cap\mathcal T}
 12^{1_{h_p\ne0}}w_p(h_p)^4\right)^{1/4}\\
 &\le \left(12^{-3m/4}\prod_{p\in\mathcal H}(1+12A_p)\right)^{1/4}.
 \end{aligned}
\]
A missing factor can only enlarge the last upper bound when restored. Section 5 proves this is \(O(e^{-cm})\). By fact 2 this bounds absolute matrix row sums for near resonances; the column bound is the same. Finally
\(2|c_\alpha c_{\alpha'}|\le |c_\alpha|^2+|c_{\alpha'}|^2\) bounds the quadratic form by the common row/column bound times \(\sum|c_\alpha|^2=U\). This proves (*).

## 4. Restoring the missing digits and counting

Write \(z_p=1_{\lfloor n/p\rfloor\bmod p<\lfloor k/p\rfloor}\) for failure of the next digit at a hard prime, and \(Z_H=\sum_{p\in\mathcal H} z_p\). The model expectation of this sum satisfies
\[
 s_H=\sum_{p\in\mathcal H}\frac{\lfloor k/p\rfloor}{p}
 \le\sum_{p>k/\sqrt{\log k}}\frac{k}{p^2}
 \ll(\log k)^{-1/2}
\]
by partial summation from \(\pi(x)\ll x/\log x\). Higher digits impose no conditions at hard primes. Put \(D_H=\prod_{p\in\mathcal H}(1-q_p)\). The periodic digit indicator \(f\) of all conditions agrees with \(1_{A_k}\) for \(n\ge k\), and satisfies pointwise
\[
 (1-Z-Z_H)\Psi_{\mathcal H}|B|^2\le f/D_H
 \le \Psi_{\mathcal H}|B|^2/(1-\tau)^2 .
\]
Indeed if any hard units condition or exact soft condition fails both outer terms vanish. Otherwise the lower side is nonpositive whenever another failure occurs, while in the absence of failures \(P=1-\tau\). The two model expectations are \(U(1+O((\log k)^{-1/2}))\) by §1 and independence, since hard units have mean-one kernels independent of the next digits. Also
\[
 \Delta_k=D_H\,\mathbb E_0(E)D
 \prod_{p\in\mathcal H}(1-\lfloor k/p\rfloor/p)
 =D_H U(1+O((\log k)^{-1/2})).
\]

Apply (*) at shift zero, and for each soft \(b_i\) expand it into at most \(k^2\) characters with coefficients of magnitude at most one and apply (*) with \(\mathcal T=\mathcal H\) termwise. For hard \(z_p\), **merge** \(\psi_p z_p\) into one function modulo \(p^2\), taking \(\mathcal T=\mathcal H\setminus\{p\}\). Each of its at most \(p^2\le k^2\) Fourier coefficients is bounded by the mean \(\lfloor k/p\rfloor/p\le1\) by nonnegativity; its denominators are coprime to the remaining hard primes. This handles the shared-prime issue. Summing the polynomially many errors yields
\[
 \mathbb E^{[a]} f=\Delta_k(1+O((\log k)^{-1/2}))
\]
uniformly for integral shifts, including negative ones by periodic extension.

Since \(0\le V\le T:=8k^2R\), for \(I=[a_0,b]\) with \(H>T\) the sum of the last expectations over \(a\in[a_0,b-T]\) is at most the count in \(I\); the sum over \(a\in[a_0-T,b]\) is at least the count. For each fixed \(V\) this follows by interval inclusion. The relative error is consequently \(O((\log k)^{-1/2}+T/H)\), with no loss of a reciprocal-density factor.

## 5. Exponential rates and numerical inequalities

For bounded piecewise continuous \(v\) on \([0.27,0.87]\) the prime number theorem gives
\[
 \frac{\log k}{k}\sum_{p\in\mathcal H}v(q_p)
 \longrightarrow\int_{0.27}^{0.87}S(q)v(q)\,dq .
\]
First restrict to \(p>\eta k\) for fixed \(\eta>0\), split by the finitely many possible \(j=\lfloor k/p\rfloor\), and substitute \(p/k=1/(j+q)\). The remaining mass is \(O(\eta)\) in the limit by the prime number theorem; let \(\eta\downarrow0\). The same limit holds with weight \((\log p)/k\). Deleting at most three primes is immaterial.

Thus the logarithm of the parenthesized product in §3 divided by \(k/\log k\) tends to
\[
 I_*:=\int_{0.27}^{0.87} S(q)
 \left[\log(1+12A(q))-\tfrac34\log12\right]dq<-0.007 .
\]
This gives the claimed exponential bound. The rate calculation for \(J\) is
\[
 \log J=\sum_{p\le k}(\log p)\min(1,2q_p)
       -\sum_{p\in\mathcal H}(\log p)\min(1,2q_p)+o(k).
\]
Indeed small primes cost \(O(k^{2/3}\log k)\), the remaining next digits cost \(O(k^{1/3}\log k)\), and the projection margin is \(o(k)\). The first sum divided by \(k\) tends to \(\int_0^1\min(1,2\{1/x\})dx=\beta\); its complement is \(\sum_{j\ge1}(1/j-2\log(1+1/(2j)))=\gamma+\log(\pi/4)\) by the gamma product and Stirling. Including the \((3m/4)\log k\) cost in \(R\), this proves \(\log T=(C+o(1))k\). The theorem follows from §4, using an interval starting at \(k+2\) for the first hit.

**Reproducible rational inequalities.** The accompanying standard-library script `verify1095_packing.py` checks
\[
 \beta<0.664350,\qquad
 \int_{0.27}^{0.87}S(q)(\min(1,2q)-3/4)\,dq>0.077350,\qquad
 I_*<-0.007
\]
using integers and fractions only. More precisely it bounds \(C\) above by 0.586936. Its elementary interval certificate is as follows:

* Subdivide into cells \([a,b]\) of length \(10^{-4}\). On each cell the two bracketed integrands multiplying \(S(q)\) are increasing (differentiate \(A(q)\) on both pieces). Use the left endpoint for the saving lower bound and the right endpoint for the packing upper bound, taking account of signs.
* The integral of \(S\) on one cell is \(\sum_{j\ge1}(b-a)/((j+a)(j+b))\). Take the first 128 terms with directed integer rounding; the remaining tail lies between \((b-a)/(129+b)\) and \((b-a)/(128+a)\) by the integral test.
* Reduce logarithms to \([1,2]\) by powers of two. For \(z=(x-1)/(x+1)\) the sum \(2\sum_{i=0}^{11}z^{2i+1}/(2i+1)\) is a lower bound for \(\log x\), and adding \(2z^{25}/(25(1-z^2))\) gives an upper bound.
* For \(\beta\) truncate the saving series after 1000 terms. Each term is \(\int_0^{1/2}(1-2t)/(j+t)^2\,dt\ge1/(4(j+1/2)^2)\); the remaining sum is at least \(1/(4\cdot1000+6)\).

The finite fourth-moment and CRT projection tests in the checker are supplemental diagnostics, not assumptions in the proof.
