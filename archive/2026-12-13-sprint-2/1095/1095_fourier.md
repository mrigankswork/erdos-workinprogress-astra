# A Fourier packing refinement for Erdős–Selfridge #1095

**Status:** unconditional proof candidate, not externally reviewed. This is a refinement of the accompanying low-degree argument, not an assertion of priority or a resolution of the asymptotic conjecture.

Put \(g(k)=\min\{n>k+1:\gcd(\binom nk,k!)=1\}\),
\(\beta=1-\gamma+\log(4/\pi)\), where logs are natural.

**Theorem.** Every interval of consecutive integers \(n\ge k\) of length at least
\[
  \exp\big((\beta-1/5250+\varepsilon)k\big)
\]
contains an admissible \(n\), for any fixed \(\varepsilon>0\) and sufficiently large \(k\). In particular
\[
 \limsup_{k\to\infty}\frac{\log g(k)}{k}
 \le \beta-1/5250=0.66415833417848\ldots .
\]
This statement concerns existence; unlike the accompanying low-degree theorem, it does not assert a relative asymptotic for the unweighted count at the improved length.

## 1. Removing a block of primes

Call \(\mathcal H=\{p:4k/7<p\le2k/3\}\) the hard primes, \(m=|\mathcal H|\sim(2/21)k/\log k\). All other primes \(p\le k\) are soft. The full model is uniform on residues modulo
\(L=\prod_{p\le k}p^{1+\lfloor\log_p k\rfloor}\); its base-\(p\) digits are independent by CRT. Write \(\mathbb E_0\) for this expectation. By Lucas's criterion all relevant digits of \(n\) must be at least those of \(k\).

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

## 2. Positive local kernels

For \(p\in\mathcal H\) the digits of \(k\) are \((k-p,1)\), units first. Let \(\ell_p=\lfloor p/32\rfloor\). Define \(\psi_p(x)\) on residues modulo \(p\) to be \(p\) times the probability that
\(k-p+X_1+\dots+X_8\equiv x\pmod p\) for independent uniforms \(X_j\) on \(\{0,\dots,\ell_p-1\}\). It has mean one and is supported on allowed units: \(8(\ell_p-1)<p/4\le 2p-k\). Write \(w_p(h)=|\widehat\psi_p(h)|\) using normalized Fourier coefficients, with representatives \(|h|\le(p-1)/2\). Then \(w_p(0)=1\) and, for \(h\ne0\),
\[
 w_p(h)=\left|\frac{\sin(\pi\ell_p h/p)}{\ell_p\sin(\pi h/p)}\right|^8
 \le\min(1,(17/|h|)^8)
\]
for large \(k\), by \(\sin(\pi |h|/p)\ge2|h|/p\). Uniformly \(w_p(h)\le\rho<1\) off zero: this follows from the displayed estimate for \(|h|\ge18\), and from convergence to \(|\sin(\pi h/32)/(\pi h/32)|^8<1\) for each remaining nonzero \(h\). By comparing eighth powers with squares and using Parseval on one uniform step,
\[
 \sum_h w_p(h)\le p/\ell_p\le33,\qquad
 \sum_{|h|>64}w_p(h)\le\frac{2\cdot17^8}{7\cdot64^7}<0.00046.
\]
Let \(\Psi_{\mathcal T}=\prod_{p\in\mathcal T}\psi_p\), for \(\mathcal T=\mathcal H\) or \(\mathcal H\) minus one prime. Put \(t=|\mathcal T|\).

## 3. A near-resonance estimate

Set
\[
 R=\lceil J k^4 k^{0.998m}\rceil,
 \qquad V=\sum_{j=1}^{k^2} V_j,
\]
where the independent \(V_j\) are uniform on \(0,\dots,8R-1\). Write \(\mathbb E^{[a]}\) for expectation at \(n=a+V\) for any integer \(a\). If \(\lambda\) has denominator dividing \(L\), at most \(k^2\), and coprime to all \(p\in\mathcal T\), then uniformly
\[
 \left|(\mathbb E^{[a]}-\mathbb E_0)\,
   e(\lambda n)\Psi_{\mathcal T}(n)|B(n)|^2\right|
 \le O(e^{-c m})U. \tag{*}
\]
Here and below \(c>0\) is an absolute constant, allowed to decrease. All bounds hold for sufficiently large \(k\).

To see this, expand the quadratic form in frequencies \(\alpha,\alpha'\in\mathcal A\) and the hard kernel in vectors \(h=(h_p)_{p\in\mathcal T}\). A term has frequency
\[
 \xi=\alpha-\alpha'+\lambda+\sum_{p\in\mathcal T} h_p/p
\]
and kernel coefficient of absolute value \(w(h)=\prod_p w_p(h_p)\). Exact resonances \(\xi=0\bmod1\) make no contribution to the difference of expectations. For \(\|\xi\|>1/(4R)\), the finite geometric sum bounds the one-step average by \(1/(16R\|\xi\|)\le1/4\), hence the full average by \(4^{-k^2}\). The absolute row and column sums from these terms are at most \(L\,33^t4^{-k^2}\), negligible since \(L\le k^{2k}\).

For the remaining terms \(0<\|\xi\|\le1/(4R)\) fix a row \(\alpha\) and the shift \(\lambda\). Three facts follow directly from rational spacing.

1. Each such vector has more than \(0.998m\) nonzero coordinates. Otherwise \(\xi\) has denominator at most \(J k^2 k^{0.998m}\le R\), so its nonzero distance is at least \(1/R\).
2. For each \(h\) at most one column is possible. Two would give a nonzero soft difference of denominator at most \(J\) within \(1/(2R)\) of zero.
3. Distinct candidate vectors differ in more than \(0.998 m\) coordinates. Indeed subtract their frequencies: the row and the shift cancel, leaving a soft difference and the differing hard symbols divided by their primes. The result cannot be integral: multiplying by the soft denominator and all differing primes and reducing modulo one differing prime gives a nonzero residue. If they differed in at most \(0.998 m\) positions, the denominator would be at most \(J k^{0.998m}\le R\), again impossible.

The same facts hold for a fixed column and varying rows. Call a vector typical if at most \(0.4t\) symbols have \(|h_p|>64\). If \(N>0\) typical vectors occur in a row, choose two independently and uniformly from them. Counting each coordinate's 129 small symbols, Cauchy–Schwarz shows their expected number of agreements is at least \((0.6t)^2/(129t)\). By fact 3 it is at most \(t/N+0.002t\), as \(m\ge t\). Thus \(N\le(0.36/129-0.002)^{-1}\). By fact 1 each has weight at most \(\rho^{0.998m}\). The total weight of **all** atypical vectors is at most
\[
 2^t 33^{0.6t}(0.00046)^{0.4t}<0.76^t
\]
by summing over the sets of large symbols. Fact 2 makes both weight bounds valid for matrix row sums, and likewise for column sums. Finally the quadratic form is bounded by the common row/column bound times \(\sum|c_\alpha|^2=U\), using \(2|c_\alpha c_{\alpha'}|\le |c_\alpha|^2+|c_{\alpha'}|^2\). This proves (*), without any unsigned expansion cost from the projection.

## 4. Restoring the missing digits

Let \(z_p\) denote failure of the next digit at a hard prime: \(\lfloor n/p\rfloor\equiv0\pmod p\). Write \(Z_H=\sum_{p\in\mathcal H}z_p\). Consider
\[
 W=(1-Z-Z_H)\Psi_{\mathcal H}|B|^2 .
\]
If \(W(n)>0\) and \(n\ge k\), then \(E(n)=1\), all remaining soft and hard failures vanish, and every hard units digit is allowed. Thus \(n\) is admissible. Independence in the full model gives
\[
 \mathbb E_0 W=U-\mathbb E_0 Z|B|^2-U\sum_{p\in\mathcal H}1/p
 =U(1-o(1)).
\]
Indeed \(m=O(k/\log k)\), and the hard units kernel has mean one independently of the next digit.

Use (*) first at shift zero. For each soft \(b_i\), expand it into at most \(k^2\) characters with coefficients of magnitude at most one and apply (*) termwise with \(\mathcal T=\mathcal H\). For hard \(z_p\), **merge** \(\psi_p z_p\) into a single function modulo \(p^2\), and take \(\mathcal T=\mathcal H\setminus\{p\}\). The merged function has at most \(p^2\le k^2\) Fourier coefficients, each bounded by its mean \(1/p\) by nonnegativity. Its frequencies have denominators coprime to the remaining hard primes, precisely as required. This handles the shared-prime issue. Summing the polynomially many errors gives \(\mathbb E^{[a]} W=U(1-o(1))>0\) uniformly, so a witness exists in \([a,a+8k^2R]\) whenever \(a\ge k\).

## 5. Rate

For the soft block the same cost evaluation as in the accompanying low-degree proof gives
\[
 \log J=\sum_{p\le k}(\log p)\min(1,2\{k/p\})
       -\sum_{p\in\mathcal H}\log p+o(k)
       =(\beta-2/21+o(1))k.
\]
In detail, the small primes cost \(O(k^{2/3}\log k)\), the remaining next digits cost \(O(k^{1/3}\log k)\), and the hard primes all have \(q_p\ge1/2\). The prime number theorem gives the indicated first sum divided by \(k\) tending to \(\int_0^1\min(1,2\{1/x\})dx\); its complement is \(\sum_{j\ge1}(1/j-2\log(1+1/(2j)))=\gamma+\log(\pi/4)\) by the gamma product and Stirling. Hence
\[
 \log(8k^2R+1)=(\beta-(1-0.998)2/21+o(1))k
 =(\beta-1/5250+o(1))k .
\]
Taking \(a=k+2\) proves the asserted first-hit bound.
