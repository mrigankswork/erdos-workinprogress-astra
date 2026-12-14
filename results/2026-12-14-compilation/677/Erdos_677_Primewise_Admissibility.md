# Erdős #677: every admissible ratio passes all separate prime-power tests

**Local limitation, not a proof or counterexample.** Let \(k\ge2\), \(P(T)=\prod_{i=1}^k(T+i)\), \(J_k=\operatorname{lcm}(1,\ldots,k)\), and take coprime \(b>a>0\) with \(a,b\mid J_k/k\). For every prime \(p\), and every sufficiently large integer \(S\), there are \(n_p,m_p\in\mathbb Z_p\) with
\[
 aP(m_p)=bP(n_p),\qquad
 \max_i v_p(n_p+i)=\max_j v_p(m_p+j)=S .
\]
Consequently any finite set of separate prime-power tests of the product equation and LCM valuations can be met simultaneously by positive ordinary starts with disjoint blocks, in the sense of congruence for the product equation. The construction does not give equality of ordinary LCMs or products and does not rule out a global reciprocity obstruction.

## Intermediate derivative levels

Put \(e_p=v_p(J_k/k)\). The valuations of \(\binom{k-1}{j}\) attain all integers from 0 to \(e_p\). In the digits \(d_i\) of \(k-1\), the subtraction of \(j\) is described by a string of borrows with initial and final zero. A transition \(0\to1\) is possible iff \(d_i\le p-2\), \(1\to0\) iff \(d_i\ge1\), and either equal-state transition is always possible. These conditions are sufficient by selecting an appropriate digit of \(j\), and the binomial valuation is the number of borrows by Kummer's theorem.

If \(k\) is a power of \(p\), all digits of \(k-1\) are \(p-1\); no borrow can start and \(e_p=0\). Otherwise let \(L=\lfloor\log_p k\rfloor\) be the top digit index of \(k-1\) and \(t=v_p(k)\). The first \(t\) digits equal \(p-1\), the next is smaller, and the top digit is nonzero. Hence the longest feasible borrow string has ones at \(t,\ldots,L-1\), of length \(L-t=e_p\).

Any run of ones can be shortened by one. A singleton can be removed. For \([i,j]\) of length at least two remove \(i\) if \(d_{i+1}<p-1\), or \(j\) if \(d_j>0\). If neither applies, \(d_{i+1}=p-1\) and \(d_j=0\); at the first departure from \(p-1\) there is \(s\in[i+1,j-1]\) with \(d_s>0\), \(d_{s+1}<p-1\). Removing position \(s\) breaks the run with both new transitions allowed. Iterating gives every count.

It follows from
\[
 P'(-i)=(-1)^{i-1}(i-1)!(k-i)!
       =(-1)^{i-1}(k-1)!/\binom{k-1}{i-1}
\]
that the derivative valuations fill a consecutive interval of length \(e_p\). Choose \(i,j\) with \(v_p(P'(-j))-v_p(P'(-i))=v_p(b/a)\).

## Unit lift

Write \(P(-i+z)=P'(-i)zU_i(z)\), where \(U_i(z)=\prod_{c\ne i}(1+z/(c-i))\), and define \(U_j\) likewise. Choose \(S>\max_{1\le\ell<k}v_p(\ell)\), and put \(n_p=-i+p^S\). The condition for \(m_p=-j+p^S w\) becomes
\[
 wU_j(p^S w)=\lambda U_i(p^S),\qquad
 \lambda=(b/a)P'(-i)/P'(-j)\in\mathbb Z_p^\times .
\]
The scaled \(U\)-polynomials are integral and congruent to 1 modulo \(p\). The reduced equation is \(w=\lambda\) with derivative 1, so Hensel gives a unit solution. Each aligned entry has valuation \(S\); every other entry has the valuation of its offset from that entry, strictly less than \(S\).

At finitely many primes specify enough digits of these local starts to enforce the desired product congruence moduli and preserve the attained valuations. The Chinese remainder theorem gives ordinary starts in those classes; independent positive period shifts make the blocks disjoint. Thus some coupling across primes, rather than increasingly deep individual prime tests, is necessary to rule out the ratio.

