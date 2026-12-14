# Erdős #404: deterministic sparse roots and long zero runs

**Partial result.** An ordinary positive integer root still has not been proved. This note gives a deterministic approximation to such a root at the fixed prime \(p=17\). It also gives a family of ordinary starts with bounded initial-triple valuation and growing additional precision. All digit positions start at zero.

Write \(f(a,p)\) for the supremum of the valuations of nonempty finite sums of distinct factorials whose first term is \(a!\). Let
\[
T=1+17+17^2+17^3+17^4+17^5=1{,}508{,}598.
\]
The following statements hold.

1. There is \(x\in17^7+17^8\mathbb Z_{17}\) such that \(a=x-2\) solves the normalized identity
\[
 1+\sum_{j\ge1}\epsilon_j(a+1)\cdots(a+j)=0,\qquad
 \epsilon_j\in\{0,1\},\qquad \epsilon_1=\epsilon_2=1.
\]
Apart from the digit at position 7, all nonzero digits of \(x\) occur in explicitly described windows, with exactly \(T-1\) forced zero digits between consecutive windows. The number of nonzero digits among the first \(N\) digits of \(x\), and likewise of \(a\), is at most \(17^{-5}N+O(\log(N+2))\).
2. There are arbitrarily large **positive integer** starts \(a\) with \(v_{17}(a+2)=7\) and
\[
 f(a,17)-v_{17}(a!)\ \ge\ \lfloor\log_{17}(a+2)\rfloor+T.
\]
The corresponding sums may start with all three factorials \(a!,(a+1)!,(a+2)!\). Those three alone give normalized valuation exactly 14; this is not the trivial construction \(a+2=17^k\) with \(k\to\infty\).

## The coding

Set \(p=17\), \(P_j(x)=\prod_{i=1}^j(x+i)\) and restrict \(x\) to \(p\mathbb Z_p\). After forcing the initial three factorials and permitting only further indices \(a+2+j\) with \(j\ge7p\), the normalized expression becomes \(xF(x)\), where
\[
 F(x)=x+(x-1)\sum_{j\ge7p}e_jP_j(x),\qquad e_j\in\{0,1\}.
\]
The correction \(F(x)-x\) is a strict contraction on this ball, since every telescoped product difference retains at least one factor from the indices \(p,2p\), besides \(x-y\). The series converges uniformly since \(v_p(P_j(x))\ge\lfloor j/p\rfloor\). Consequently each bit string, finite or infinite, gives a unique root of \(F\), and \(F\) is an isometry. No such root equals \(-i\), \(i\ge1\): then \(a=-i-2\), the original series terminates and as an ordinary integer is \(1\bmod i+1\), not zero.

Proceed in blocks \(mp\le j<(m+1)p\) from \(m=7\), initially with zero root. At a stage take \(y\) the root for the previously chosen prefix, with remaining bits zero, and put
\[
 D_m=v_p(P_{mp}(y)).
\]
All later roots agree with \(y\bmod p^{D_m}\) by the isometry applied to an extended function at \(y\). Every individual old factor has valuation strictly below \(D_m\) since there are at least two indices divisible by \(p\). Hence \(D_m\) agrees with its value for the final root \(x\). In particular all roots are divisible by \(p^7\).

Group the last two blocks preceding each boundary \(m+r\) divisible by \(p^3\); take every other block singly. The width \(r\) of a stage is thus 1 or 2. Put
\[
 n=y+(m+r)p,\qquad u=\min(5,v_p(n)),\quad d=r-1.
\]
For a single stage \(u\le3\). For a double stage \(u=4\) or 5. Relative to \(P_{mp}(y)\), the allowed terms in that stage are
\[
 w_j=\prod_{i=1}^{j}(n-rp+i),\qquad 0\le j<rp.
\]
Their subset sums cover all residues modulo \(p^{d+u}\). For a single stage this follows by projection from the test with \(n=0\bmod p^3\), since \(n\equiv0\bmod p^u\). For a double stage \(n\bmod p^{d+u}\) has the form \(t p^u\) with \(0\le t<p\), excluding zero if \(u=4\). Here is a complete exact check (also contained in the earlier tree note):

~~~python
def cover(r, n, q):
    mask = (1 << q) - 1
    w = S = 1
    for j in range(17*r):
        S |= ((S << w) & mask) | (S >> (q-w))
        if S == mask:
            return True
        w = w * (n-17*r+j+1) % q
    return False

assert cover(1, 0, 17**3)
for u in (4, 5):
    for t in range(17):
        if u == 5 or t:
            assert cover(2, t*17**u, 17**(1+u))
~~~

At each stage, choosing one subset per residue realizes *every* digit string on the interval \([D_m,D_m+d+u)\) for the root. Indeed all child roots are congruent to \(y\bmod p^{D_m}\), hence all relative coefficients are fixed modulo \(p^{d+u}\), as \(D_m\ge7>d+u\). Evaluating two child functions at one of their roots shows their difference is nonzero modulo \(p^{D_m+d+u}\), by the distinct choice of residues and the unit \(x-1\). The isometry then gives distinct child roots to this precision. Since
\[
 D_{m+r}=D_m+d+v_p(x+(m+r)p),
\]
all later digits below this new depth are fixed. This identity follows because all offsets \(1,\ldots,rp-1\) from the boundary have smaller valuation than the boundary in a double stage; in a single stage those offsets are units. Thus each stage fixes its prescribed digits, followed only by an uncontrolled suffix of length \((v_p(x+(m+r)p)-5)_+\). The root limits exist since \(D_m\ge m\).

Choose digit 1 at position 7 in the first stage (\(D_7=7\)), and thereafter zero at every prescribed position. The root \(x\) is nonzero.

## Exact positions of the uncontrolled digits

Since \(x\in p^7\mathbb Z_p\), the only uncontrolled windows occur at boundaries \(\ell p^6\) in the product index, \(\ell\ge1\). Write
\[
 z=x/p^6,\qquad V_\ell=v_p\prod_{i=1}^{\ell}(z+i),\qquad V_0=0.
\]
Counting indices divisible after translation by \(x\) by each of \(p,p^2,\ldots,p^6\) gives precisely
\[
 E_\ell:=v_p(P_{\ell p^6}(x))=\ell T+V_\ell.
\]
The uncontrolled window ending there has length \(1+v_p(z+\ell)\), so it is
\[
 [\ell T-1+V_{\ell-1},\ \ell T+V_\ell).
\]
There are exactly \(T-1\) prescribed zeros between consecutive windows. The lengths of the uncontrolled windows are not assumed bounded.

## Deterministic exclusion of large valuation spikes

For a large positive integer \(i\), let \(R=\lceil\log_p(i+1)\rceil\) and \(N=v_p(x+i)\). If \(N>R\), all digits of \(x\) at positions in \([R,N)\) equal \(p-1\) since \(x\equiv-i\bmod p^N\). They must be contained in one uncontrolled window. Its beginning is at most \(R\), so its product index \(j=\ell p^6\) satisfies \(j=O_p(R)<i\). Its length is \(v_p(x+j)-5\), and therefore \(N\le R+v_p(x+j)\). But \(x+j\equiv j-i\bmod p^N\) and \(0<i-j<p^R\), so \(v_p(x+j)<R\). This proves \(N\le2R\), and applying that bound at \(j=O_p(R)\) even gives \(N\le R+O_p(\log(R+2))\), absorbing fixed small \(j\) since \(x\ne-j\).

In particular the maximum valuation encountered up to \(\ell p^6\) is \(O_p(\log(\ell+2))\). Counting multiples of each power of \(p\) now yields \(V_\ell=\ell/(p-1)+O_p(\log(\ell+2))\). The total window width up to \(E_\ell\) is \(\ell+V_\ell\), whose ratio to \(E_\ell\) is \(p^{-5}+O_p(\log(\ell+2)/\ell)\). Intermediate precisions cost at most one more window of logarithmic length. This proves the digit bound, which also holds after subtracting 2 because only finitely many low digits change.

## Ordinary integer starts and the unresolved step

For each large \(\ell\), repeat the coding, prescribing one further digit 1 at the final controlled position immediately before the \(\ell\)-th uncontrolled window, i.e. \(E_\ell-(1+v_p(z+\ell))-1\). This choice is available: the capped width is known at the stage in question, and the last prescribed position is given by \(D_m+d+u-1\) independently of later digits. Set all later controlled digits to zero. For this branch take \(b\) to be the least nonnegative residue of \(x\bmod p^{E_\ell}\). Then \(b\) grows without bound as \(\ell\) increases, \(v_p(b)=7\), and
\[
 b\equiv x\bmod p^{E_\ell+T-1}
\]
by the forced zeros after the window. Consequently \(a=b-2>0\) admits the normalized identity to precision \(E_\ell+T-1\), by polynomiality and uniform tail truncation. Since \(\lfloor\log_p b\rfloor\le E_\ell-1\), this proves the second assertion.

For the first, fixed branch, if all but finitely many uncontrolled windows were zero, \(x\) would be an ordinary positive integer and \(x-2>0\) would solve the infinite-sequence question: finite nonempty factorial sums cannot be zero in \(\mathbb Z_p\), so infinitely many terms would occur. Conversely, a positive integer root on a branch with all later controlled digits zero must have only finitely many nonzero uncontrolled windows. The present argument does not force that condition. Choosing among multiple bit subsets for one prescribed residue may affect later windows, but no simultaneous choice annihilating all sufficiently late skips has been proved.
