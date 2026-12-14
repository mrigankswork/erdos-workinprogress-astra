# Erdős #1056: simultaneous orders of shifted factorials and a midpoint dichotomy

**Status.** Two partial results, not an all-\(k\) solution. We do not assert priority. Count factorial cut indices \(1,\ldots,p-1\) for the strict version, and \(0,\ldots,p-1\) for the literal version in the [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1056.lean). Any consecutive chain of nonempty adjacent intervals of product \(1\bmod p\) lies between multiples of \(p\), so after translation it is equivalent to increasing cut indices with the same factorial residue. Distinct positive cut indices with the same residue have gaps at least two, since the only consecutive equal factorials are at 0 and 1. Thus \(k\) strict intervals require \(k+1\) positive cut indices. The two versions are equivalent for unbounded \(k\).

## 1. Simultaneous matching

**Theorem 1.** Fix integers \(A,D\ge1\) and a constant \(C>1\). For every sufficiently large \(N\) there is an assignment of *mutually distinct* primes \(p>CN\) to all but \(o_{A,D,C}(N)\) of the labelled triples
\[
 1\le n<N,\qquad 1\le a\le A,\qquad 1\le d\le D,
\]
such that each assigned prime divides the homogeneous cyclotomic value \(\Phi_d(n!,a)\), and the multiplicative order of \(n!/a\bmod p\) equals \(d\). The little-oh statement is with each of \(A,D,C\) fixed.

The proof builds on the phase isolation and counting argument in the [December 12 shifted-factorials preprint](https://github.com/convarianceco-create/erdos-1056-shifted-factorials). Two additions matter: actual-size separation for overlapping factorial powers, and simultaneous isolation at multiple prime exponents for different shifts. For \(A=1,D=2\) only a single prime exponent is needed. This removes the earlier restriction \(2n>N\) in the two-sign extension.

**Consequence for #1056.** Among primes \(4N<p\le N!\), there are at least \((3/2-o(1))N\) with three adjacent intervals under the singleton-allowed wording. Within that collection at least \((1/2-o(1))N\) have four literal intervals, or three strict ones. A further disjoint \((1/2-o(1))N\) primes have three distinct positive factorials all congruent to \(-1\). Indeed use \(A=1,D=2,C=4\). We have \(n!\equiv1\) or \(-1\) respectively and \(n!+1\le N!\) for \(n<N\). Ignore \(n\le2\). Wilson gives \(n!(p-1-n)!\equiv(-1)^{n+1}\). Use cuts

| Order and parity | Equal cut indices | Common residue |
|---|---|---|
| 1, odd | \(0,1,n,p-1-n,p-2\) | \(1\) |
| 1, even | \(0,1,n,p-2\) | \(1\) |
| 2, even | \(0,1,p-1-n,p-2\) | \(1\) |
| 2, odd | \(n,p-1-n,p-1\) | \(-1\) |

This improves the previous literal coefficient \(5/4\) to \(3/2\), not the strict coefficient \(1/2\) from the preprint. For a real prime ceiling \(x\), take \(N\) largest with \(N!\le x\), so \(N\sim\log x/\log\log x\).

**Other consequence.** For each fixed \(D\) and \(a=1\), choose only \(2\le n\le\lfloor N/\varphi(d)\rfloor-1\). Because \(\lvert\Phi_d(n!)\rvert\le(n!+1)^{\varphi(d)}\le((n+1)!)^{\varphi(d)}\le N!\), there are at least \((\sum_{d\le D}1/\varphi(d)-o_D(1))N\) distinct primes up to \(N!\) giving one of these bounded orders, with \(p>CN\). The sum of constants diverges with \(D\), so one may let \(D\) tend to infinity sufficiently slowly by diagonalization. These are *not* all primes giving tetrads.

### 1.1 Actual-size separation

Fix \(0<\epsilon<1/10\), \(K\ge1\) an integer, \(L=\log N\). Write \(\lambda=rn\) for a nominal level, \(1\le r\le D\), and \(F_{n,r}=(n!)^r\) for its actual size. We work on \(\epsilon N\le n<N\) and delete entire \(n\)'s if any associated \((n,r)\) must go.

For some \(c=c(D,\epsilon)>0\) one can discard at most \(\epsilon N+o(N)\) indices and ensure
\[
 |\log F_{n,r}-\log F_{m,s}|\ge cL
 \quad\text{for all distinct remaining pairs}.                         \tag{1}
\]
For \(r=s\) this follows directly for large \(N\) and \(c<1/2\). For \(r\ne s\) take \(u=r/s\) and \(f(t)=(t+\tfrac12)\log t-t\). Define \(y(x)\) by \(f(y)=u f(x)\) on the increasing branch \(y>1\). Uniformly on \(x\in[\epsilon N,N]\), \(y(x)=ux(1+O_{D,\epsilon}(1/L))\), by direct substitution and the mean-value theorem. Hence
\[
 y'(x)-u=u\left(\frac{f'(x)}{f'(y(x))}-1\right)
        =-\frac{u\log u}{L}+O_{D,\epsilon}(L^{-2}).
\]
In particular the difference \(y(x)-ux\) is monotone with derivative magnitude between \(c_1/L\) and \(c_2/L\) for fixed positive constants. Stirling's formula \(\log n!=f(n)+O(1)\) implies a violation of (1) requires \(\|y(n)\|_{\mathbb R/\mathbb Z}\le C_{D,\epsilon}(c+1/L)\). On each residue class of \(n\bmod s\), \(un\bmod1\) is constant. Thus \(y(x)-ux\) traverses \(O_{D,\epsilon}(1+N/L)\) candidate unit periods; in each, the possible \(n\)'s lie in an interval of length \(O_{D,\epsilon}(cL+1)\). This gives \(O_{D,\epsilon}(cN+N/L)\) bad indices for each ordered pair of exponents. Taking \(c\) sufficiently small proves (1).

### 1.2 Zero-free short multiplicative relations

We will exclude every nonzero relation of height at most \(N^K\) in the normalized cyclotomic values
\[
 X_{n,a,d}=\frac{\Phi_d(n!,a)}{(n!)^{\varphi(d)}}
      =\prod_{r\mid d}\left(1-\frac{a^r}{F_{n,r}}\right)^{\mu(d/r)}
\]
on almost all indices. By triangularity in \(d\), it is enough to exclude nonzero relations in the factors on the right with integer coefficients \(|e_{n,r,a}|\le DN^K\). All bases are positive for large \(N\). Taking real logs, a putative relation would give
\[
 \sum_{n,r,a} e_{n,r,a}\sum_{j\ge1}\frac{a^{rj}}{jF_{n,r}^{\,j}}=0.      \tag{2}
\]

Choose \(A\) distinct increasing primes \(q_i\) with \(cq_1>K+3\), successive ratios \(q_{i+1}/q_i>4D/\epsilon\), and \(q_1^2> H=\lceil4Dq_A/\epsilon\rceil\). This is possible by taking each prime in a separate interval \([B^iT,2B^iT]\) for \(B>8D/\epsilon\) fixed and \(T\) sufficiently large, using Bertrand's postulate. All these parameters are fixed before \(N\to\infty\).

There exist constants \(\tau>0,\eta>0\) with
\[
 \eta<\{\tau\log(q_i/j)\}<\epsilon/2
 \quad(1\le j\le H,\ j\notin\{q_1,\ldots,q_A\},\ 1\le i\le A).
\]
Indeed on primes \(\ell\le H\) prescribe phases \(-\delta\log\ell\) at unselected primes and \(\epsilon/4\) at the selected ones, with \(\delta=\epsilon/(20\log(2H))\). Every \(j\le H\) contains at most one selected prime, to the first power. If none, the phase difference is \(\epsilon/4+\delta\log j\); if \(j=q_h b\), \(b>1\), it is \(\delta\log b\). All are strictly in the desired interval. Approximate these finitely many phases by a common real flow \((\tau\log\ell\bmod1)_{\ell\le H}\); it is dense by rational linear independence of prime logarithms and Kronecker's theorem. Shrink the positive lower margin if needed.

By averaging \(\theta\bmod1\), delete at most \(D\epsilon N\) indices so every remaining level \(\lambda=rn\) has
\[
 \phi(\lambda)=\{\tau\log(\lambda/N)+\theta\}\le1-\epsilon .
\]
Choose \(c_0>0\) small enough that whenever \(j\ge1\), \(\lambda,\nu\in[\epsilon N,DN]\), and \(|j\lambda-q_i\nu|\le c_0N\), we have \(j\le H\), \(j\ne q_h\) for \(h\ne i\), and \(\lvert\tau\log(j\lambda/(q_i\nu))\rvert<\eta/2\). This uses the separation of selected primes and \(\epsilon N\le\lambda,\nu\le DN\). Partition \([0,DN]\) into a fixed number of equal cells of width below \(c_0N/(3q_A)\). Delete levels within \(w=N/\sqrt L\) of any cell boundary at cost \(o_{A,D,K,\epsilon}(N)\).

If (2) is nonzero, choose a supported level \(\nu\) maximizing \(\phi\), and let \((l,h)\) be its cell. In any band \([q_i(l-w),q_i(h+w)]\) only \(j=q_i\) can contribute from supported terms. Indeed proximity implies the previous conditions, and otherwise
\[
 \phi(\lambda)\equiv\phi(\nu)+\tau\log(q_i/j)+\tau\log(j\lambda/(q_i\nu))\pmod1.
\]
The increment has representative in \((0,\epsilon)\), so there is no wrap and maximality fails. In particular neither boundary \(q_i l,q_i h\) has any supported term within distance \(q_i w\).

For either cutoff \(v=q_i l,q_i h\), sum the terms with \(jrn\le v\) in (2). Their common denominator divides \(\lfloor v\rfloor!\operatorname{lcm}(1,\ldots,H)\), by multinomial integrality, with logarithm at most \(vL+O(N)\). Uniformly \(\log(F_{n,r}/a^r)=rnL+O(N)\); the first omitted power has \(j\le H+1\) and \(jrn\ge v+q_i w\). Subsequent powers decay at least geometrically. Even after summing all coefficients, the omitted tail has absolute value at most \(\exp(-(v+q_i w)L+O(N))\). Consequently the retained sum times its common denominator is an integer of absolute value below one, hence zero.

Subtract the two identities and multiply by \(q_i\). For every \(i\),
\[
 \sum_{\substack{n,r\\l<rn<h}}
 \frac{\sum_{a=1}^A e_{n,r,a}a^{rq_i}}{F_{n,r}^{q_i}}=0.                \tag{3}
\]
Choose the smallest actual \(F_{n,r}\) among supported pairs in this cell. Multiply (3) by its \(q_i\)-th power. By (1), all larger supported pairs together contribute \(O_{A,D,K,\epsilon}(N^{K+1-cq_i})=o(1)\). The leading numerator is an integer, so it must vanish for every \(i\). The matrix \((a^{rq_i})_{i,a}\) is invertible: a nonzero polynomial with at most \(A\) monomials has at most \(A-1\) distinct positive roots by Descartes' rule, so a left kernel vector is impossible. This contradicts support of the chosen pair and proves the desired independence.

### 1.3 Counting and matching

Let \(S\) be any subset of the surviving labelled triples and \(s=|S|\). Exponents \(0,\ldots,N^K\) on the \(X\)'s yield at least \(N^{Ks}\) distinct rational products. Small-prime signed valuations at primes \(\le CN\) have size \(O_{A,D,K}(N^{K+2}\log N)\) each, so their joint coding cost in natural logarithms is \(O_{A,D,K,C}(N)\) by the prime number theorem. All larger valuations are nonnegative because denominators are \(N\)-smooth. They sum to \(O_{A,D,K,C}(N^{K+2})\) by the elementary size bound on numerator products. Let \(b\) be the number of different such larger primes dividing the selected numerators. For \(b\le ADN\), stars and bars bounds their coding cost by
\[
 \log\binom{\lfloor C' N^{K+2}\rfloor+b}{b}
       \le (K+1)b\log N+O_{A,D,K,C}(N),
\]
using \(b\log(N/b)=O(N)\), with zero cost for \(b=0\). Thus \(s-b\le ADN/(K+1)+O_{A,D,K,C}(N/\log N)\) uniformly. If \(b>ADN\) there is no deficit. Restoring deleted rows adds at most \(O_{A,D}(\epsilon N)+o_{A,D,K,\epsilon}(N)\) to the worst deficit. Adjoin that many universal dummy neighbors and apply Hall's theorem, then discard the dummy matches. First let \(N\to\infty\), then take \(K\) arbitrarily large and \(\epsilon\) arbitrarily small. The unmatched number is \(o(N)\). For \(p>CN\) we have \(p>d,a,n\) eventually, so reduction of the cyclotomic identity and separability of \(t^d-1\bmod p\) give exact order \(d\). This proves Theorem 1.

## 2. A different strict-chain dichotomy at the midpoint

**Theorem 2.** Either infinitely many primes admit **four strict intervals**, or for \(N\to\infty\) there are at least \((1/4-o(1))N\) distinct primes \(p\le N!\) with all the following properties:
\[
 p\equiv3\bmod4,\qquad h=(p-1)/2,\qquad
 (h-j)!\equiv h!\equiv(h+j)!\equiv(p-1)!\equiv-1\pmod p
\]
for some even \(j\ge2\) with \(h-j\ge3\). In particular one obtains two consecutive equal-length product-one intervals with midpoint cut \(h\), followed by a third strict interval. In the second alternative one may require \(p>CN\) for any fixed \(C\) at no change to the main term.

**Proof.** For \(j\equiv2\bmod4\) sufficiently large put \(D_j=(2j-1)!!-2^j\). This positive integer is \(3\bmod4\), since exactly \(j/2\) odd factors are \(3\bmod4\). Choose a prime divisor \(p\equiv3\bmod4\). Every odd prime \(\le2j-1\) divides the first term but not \(2^j\); hence \(p\ge2j+1\). Equality is impossible since \(j\) is even. Discard \(j\)'s with \(2j+3\) prime, costing \(O(N/\log N)\) for \(j\le N\). Hence \(h-j\ge3\). Modulo this prime,
\[
 \frac{(h+j)!}{h!}=\prod_{i=1}^j(i-\tfrac12)
 =\frac{(2j-1)!!}{2^j}=1,\qquad
 \frac{h!}{(h-j)!}=(-1)^j\frac{(2j-1)!!}{2^j}=1.
\]
Wilson gives \(h!^2=1\). If \(h!=1\bmod p\), the five cuts \(1,h-j,h,h+j,p-2\) give four strict intervals. If \(h!=-1\bmod p\), the four cuts in the theorem give three strict intervals. If a prime occurs at two different \(j\)'s, we have five equal positive factorials just from \(h\) and the two symmetric pairs, giving at least four strict intervals regardless of sign.

Suppose only finitely many primes admit four strict intervals. Because \(p>2j\), after discarding finitely many \(j\)'s every chosen prime must give the negative sign and no prime repeats. Take \(j\le (1-2/\log N)N\). Then \(D_j\le2^j j!\le N!\) for sufficiently large \(N\), since \(\log(N!/j!)\ge(N-j)\log(j+1)\) and the inequality is weakest at the largest \(j\). There are \((1/4-o(1))N\) surviving \(j\)'s; \(\pi(CN)=o(N)\) permits removing the small primes. This proves the assertion.

**Limit.** Distinct-prime matching does not force many labels at one prime. The midpoint dichotomy does not rule out the second alternative. Neither argument proves the unrestricted conjecture.


## 3. Simultaneous rational anchors: a further unconditional conclusion

The matching in Theorem 1 can be enlarged without losing any of its asymptotic counts. Let \(\mathcal Z\) be any fixed finite nonempty set of rational numbers \(0<z\le1\). Define
\[
 B_n(z)=\prod_{i=0}^{n-1}(i+z).
\]
For all but \(o(N)\) of the labels \((z,n,a,d)\), \(z\in\mathcal Z,\ 1\le n<N,\ 1\le a\le A,\ 1\le d\le D\), one can choose mutually distinct primes \(p>CN\) with
\[
                    \operatorname{ord}_p(B_n(z)/a)=d
\]
dividing the numerator of \(\Phi_d(B_n(z),a)\). In fact the chosen primes exceed \(C'N\) for any prescribed constant \(C'>C\). This includes Theorem 1 using \(z=1\).

**Proof.** Write \(z=b/t\) in lowest terms and take \(C'\) greater than \(C,4\) and all the fixed denominators \(t\). In Sections 1.1 and 1.2 keep nominal levels \(\lambda=rn\) and replace the actual sizes by \(F_{z,n,r}=B_n(z)^r\). The deletion arguments cost only a fixed factor depending on \(\mathcal Z\). By Stirling for \(\Gamma(n+z)/\Gamma(z)\),
\[
 \log B_n(z)=f_z(n)+O_{\mathcal Z}(1),\qquad
 f_z(t)=(t+z-\tfrac12)\log t-t.
\]
For unequal \(r,s\), the inverse function argument with \(f_{z'}(y)=u f_z(x)\), \(u=r/s\), has the identical derivative estimate. For equal exponents, a violation of (1) first forces \(m-n=O_{\mathcal Z}(1)\) by the mean-value theorem since \(f_z(n)-f_{z'}(n)=O(L)\). For such \(m,n\) the log difference divided by \(r\) is
\[
 (n-m+z-z')L+O_{\mathcal Z,\epsilon}(1).
\]
For distinct labels \((z,n)\ne(z',m)\) the coefficient is bounded away from zero since the anchors are distinct modulo one. This proves (1) after reducing \(c\). The leading block of equal actual sizes still consists only of different \(a\)'s.

Only the common-denominator estimate at the two truncation cutoffs needs further care. For \(jrn\le v\), the denominator of \(B_n(b/t)^{-rj}\) divides
\(\big(\prod_{i=0}^{n-1}(ti+b)\big)^{rj}\). For primes \(\ell\mid t\) there is no contribution. Otherwise, at every prime power \(\ell^k\le C'N\), the count of multiples among those factors is at most \(n/\ell^k+1\). Multiplying by \(rj\le DH\) and comparing with \(\lfloor v/\ell^k\rfloor\) loses at most \(DH+1\). Therefore all denominators, across *all* anchors and terms at the cutoff, divide
\[
 \lfloor v\rfloor!\ \operatorname{lcm}(1,\ldots,H)\
 \operatorname{lcm}(1,\ldots,\lfloor C'N\rfloor)^{DH+1},
\]
whose logarithm is still at most \(vL+O(N)\) by Chebyshev's estimate. All other isolation and Vandermonde steps are unchanged. The normalized rational cyclotomic rows have both numerator and denominator of logarithmic size \(O(N\log N)\); only primes \(\le C'N\) occur in their denominators. Thus Section 1.3 works with \(C'\), proving the assertion.

**Distinct prime families for equal-length intervals.** Include \(1/2,1\) in \(\mathcal Z\) and take \(A=1,D=2\). In addition to all the prime families in the table, one can simultaneously choose a *disjoint* further collection of at least \((1/2-o(1))N\) primes \(4N<p\le N!\) for which three equal factorials occur at equally spaced positive cuts
\[
                     h-j,\quad h,\quad h+j,\qquad h=(p-1)/2 .
\]
Indeed use \(z=1/2,\ d=1,\ n=j\) even, \(2\le j\le(1-2/\log N)N\). The chosen prime divides \((2j-1)!!-2^j\) and the two factorial ratios agree with one by the midpoint calculation in Section 2, which here does not need \(p\equiv3\bmod4\). This gives two consecutive product-one intervals of the same prescribed length \(j\), for almost every even \(j<N\), at distinct primes. The common residue need not be \(1\) or \(-1\) when \(p\equiv1\bmod4\).

Counting all disjoint families in the table and this additional one, at least \((5/2-o(1))N\) different primes below \(N!\) have two strict intervals, with the specific cut patterns shown above. The bare existence or abundance of primes with two intervals is not claimed new; it is the simultaneous control of locations, labels and non-reuse of primes that the argument supplies.


## 4. A quantitative alternative to the full conjecture for strict chains

Let \(T_3(x)\) be the number of primes \(p\le x\), \(p\equiv3\bmod4\), admitting three **strict** consecutive intervals each of product one. The following is a dichotomy, not an unconditional improvement to the strict counting constant.

**Theorem 3.** At least one of the following holds:

* Erdős #1056 is true, with arbitrarily many strict intervals even along primes \(3\bmod4\).
* \(\displaystyle \limsup_{x\to\infty}\frac{T_3(x)\log\log x}{\log x}\ge\frac34.\)

More precisely, if the first assertion fails and the displayed limsup is finite, then
\[
        T_3(x)\ge(3/4-o(1))\frac{\log x}{\log\log x}
\]
for all large \(x\). In this case the counted primes may be required to come from either the odd factorial or midpoint constructions, and the two families are asymptotically disjoint in the proof.

The argument adds to the prior symmetric-partition approach (see the [December 1 claims indexed under #1056](https://aixiv.online/problems/erdos-1056)) a second family of necessarily \(3\bmod4\) primes and a height compression for repeats. No conjectural distribution of the sign of the half-factorial is used.

### 4.1 Repeated prime divisors have a smaller height scale

Fix \(0<\epsilon<1/10\). Consider the rational labels
\[
 \mathcal L_N=
 \{n!:\epsilon N\le n<N,\ n\text{ odd}\}
 \ \cup\
 \{W_j=(2j-1)!!/2^j:\epsilon N\le j<N,\ j\equiv2\bmod4\}.
\]
A prime \(p>4N\) at which two different labels reduce to 1 satisfies
\[
                         \log p\ll_\epsilon N\sqrt{\log N}.             \tag{4}
\]
To prove this, associate length \(v=n\) or \(v=j\) to each label \(U_v\). For every odd prime \(\ell\le2N\),
\[
 v_\ell(U_v)=\frac{v}{\ell-1}
     +O\left(1+\frac{\log(2N)}{\log\ell}\right).
\]
For factorials this follows by counting multiples of powers. For odd double factorials, every odd prime power sees one residue class among the indices \(i\) of \(2i-1\), with the same main term and rounding loss; the omitted geometric tails of the valuation formula are bounded. The dyadic valuation of either label has absolute value at most \(N\), and no larger prime than \(2N\) occurs in a numerator or denominator.

Given different labels \(U_v,V_w\), Dirichlet approximation to \(v/w\) provides positive integers \(a,b\ll_\epsilon\sqrt{\log N}\) such that
\[
                    |av-bw|\ll N/\sqrt{\log N}.
\]
Indeed take \(1\le a\le\lfloor\sqrt{\log N}\rfloor\) with \(av/w\) within \(1/\lfloor\sqrt{\log N}\rfloor\) of \(b\); \(v/w\in[\epsilon,1/\epsilon]\) ensures positivity eventually. The rational number \(H=U_v^a/V_w^b\) is not 1. In the mixed case the dyadic valuations have opposite signs. Two different factorials cannot have equal positive powers: for the larger index \(n\) a prime between \(n/2\) and \(n\) inclusive exists by Bertrand, so its valuation is exactly one at the larger index and at most one at the smaller. Equality would force equal exponents and then equal indices. For two midpoint labels \(W_j,W_k\), the dyadic valuation would give \(aj=bk\), while \(W_j^{1/j}\) increases strictly in \(j\) as the geometric mean of an initial segment of the strictly increasing numbers \(i-1/2\). This is again impossible.

Writing \(H=P/Q\) in positive lowest terms, the prime valuations give
\[
\begin{aligned}
 \log\max(P,Q)
 &\le \sum_{\ell\le2N}|v_\ell(H)|\log\ell\\
 &\ll |av-bw|\sum_{\ell\le2N}\frac{\log\ell}{\ell-1}
       +(a+b)(N+\pi(2N)\log(2N))
 \ll_\epsilon N\sqrt{\log N}.
\end{aligned}
\]
The sum is over primes and the last estimate follows from Chebyshev's bound and partial summation. For a shared prime \(p>4N\) we have \(p\mid P-Q\ne0\), proving (4).

### 4.2 Counting under the two negations

Suppose no unbounded strict chain exists among primes \(3\bmod4\), and suppose \(T_3(x)\ll\log x/\log\log x\). There is then a fixed integer \(K\) bounding every positive factorial multiplicity at those primes. Take all the odd \(n\)'s above, and all \(j\)'s as in Section 2, restricting \(j\le(1-2/\log N)N\). Delete the \(O(N/\log N)\) cases with \(2j+3\) prime. For each \(n\), \(n!-1\equiv3\bmod4\) gives a prime \(p\equiv3\bmod4\) above \(n\); select one. For each \(j\), select the prime in Section 2, above \(2j\). All selected primes are at most \(N!\).

Each prime is selected by at most \(2K\) labels. Indeed the ordinary indices are positive with \(n!\equiv1\), and \(h+j\) are distinct positive indices with \((h+j)!\equiv h!\) for midpoint labels. The latter assertion only needs \(p>2j\). Thus discarding primes \(\le4N\) loses \(O_K(N/\log N)\) labels. Every remaining prime contributes to \(T_3\), by the odd case in the Section 1 table or the calculation of Section 2.

If selected more than once, a prime is at most \(y=\exp(C_\epsilon N\sqrt{\log N})\) by (4). Thus all repeated primes together cost at most
\[
           2K T_3(y)\ll_{\epsilon,K} N/\sqrt{\log N}=o(N)
\]
labels. The other labels now have mutually distinct primes, giving
\(T_3(N!)\ge(3(1-\epsilon)/4-o_\epsilon(1))N\). Let \(\epsilon\downarrow0\) and use the largest \(N\) with \(N!\le x\). This proves Theorem 3.

The quantitative alternative uses bounded multiplicity **and** a finite normalized limsup to estimate lost labels. The proof does not imply that the second alternative of Theorem 3 is impossible; hence it is not a proof of #1056.

