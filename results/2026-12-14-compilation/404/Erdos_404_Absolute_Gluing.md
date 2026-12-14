# #404: ordinary-start gluing and its exact ceiling at power gates

**Partial result, not a proof or disproof.** Let \(p\) be an odd prime.
This concerns full binary tail coverage, a sufficient but not necessary
condition for the original zero target. All starts below are positive
ordinary integers, and no shift is a p-adic noninteger.

## 1. An exact first-failure exclusion at the fixed start p

For any multiple \(a\) of \(p\) define a tail at \(a\) using the
binary terms \(i!/a!\), \(i\ge a\). Full coverage at every finite
precision for \(a=p\) would solve #404 with first selected factorial
\(1!\): use \(1!+(p-1)!\), then cover its normalized negative by
Wilson's theorem and compactness.

Suppose instead that this normalized tail at \(p\) has a first failed
full-coverage precision \(K\). For **every** positive multiple \(H\)
of \(p\), put \(s=v_p(H)\) and \(w=v_p((H+p)!/p!)\). Then
\[
             K\notin\{w+1,\ldots,w+s\}.                              \tag{1}
\]
In fact if \(w<K\le w+s\) the prefix through \(H+p-1\) covers all
residues modulo \(p^w\), by minimality. The remaining terms, divided
by \((H+p)!/p!\), coincide modulo \(p^{K-w}\) with the normalized
tail starting at \(p\), since each is an integer polynomial in the
start and \(H+p\equiv p\bmod p^s\). That shorter precision is already
solved since \(w\ge1\). The prefix can be chosen first and the tail
then supplies the remaining digits, a contradiction.

The same gluing works for a finite nonempty set of normalized starts
\(B\subset p\mathbb Z_{>0}\). Let \(K_*\) be the earliest **absolute**
failed precision among the tails starting at \(b\in B\), so the
relative precision in that tail is \(K_*-v_p(b!)\). Pick a failing
\(b_0\). For every \(b\in B\) and positive multiple \(H\) of \(p\)
with \(H+b>b_0\),
\[
 K_*\notin\{v_p((H+b)!)+1,\ldots,v_p((H+b)!)+v_p(H)\}.
\]
Indeed the prefix from \(b_0\) through \(H+b-1\) has already covered
through absolute precision \(v_p((H+b)!)\); the shorter comparison
tail begins at \(b\) and uses absolute precision strictly below
\(K_*\). This conditional propagation involves fixed ordinary starts
only. It does not bridge widely separated high jumps, in particular
the power endpoints considered next.

## 2. Exact ceiling of all such translated windows

Write \(W(a)=v_p(a!)\). Fix \(r\ge1\), take \(B\subseteq
\{p,2p,\ldots,p^r\}\), and consider the gap immediately before
\(n=p^h\), where \(h>r\). Its digits have absolute precisions
\[
 K_g=W(n-1)+g,\qquad 1\le g\le h.
\]
The union of **all** comparison windows from Section 1, even ignoring
the requirement \(H+b>b_0\), contains **none** of these digits with
\(g>r\). If \(B\) is the entire indicated interval of multiples, the
union contains **exactly** the digits \(1\le g\le r\) in this gap.
This second assertion describes the windows geometrically; it does
not assert simultaneous coverage at the comparison starts.

To see this, suppose \(W(H+b)<K_g\le W(H+b)+s\) for
\(s=v_p(H)\). Then \(H+b<n\), so \(s<h\), and
\(n-H\ge p^s\) because \(p^s\mid n-H\). Thus
\[
 s\ \ge\ g+W(n-1)-W(H+b)
 \ \ge\ g+\left\lfloor\frac{n-1-H-b}{p}\right\rfloor.
\]
For \(s\le r\) this already implies \(g\le r\). For \(s>r\) the
floor is at least \(p^{s-1}-p^{r-1}-1\ge s-r\):
at \(s=r+1\) the expression is \((p-1)p^{r-1}-1\ge1\),
and its increment per step is at least one. Thus \(g\le r\)
in every case.

For sharpness, if \(r\ge2\), choose \(b=p^r-p\) and
\(H=n-p^r\); if \(r=1\), take \(b=p\) and \(H=n-2p\).
Both give \(H+b=n-p\), \(s=r\), and \(W(n-p)=W(n-1)\).
Moreover \(n-p>p^r\), so the comparison cut is after every
eligible \(b_0\). These windows reach all the asserted digits.

In particular the single fixed start \(p\) shadows **only the first
digit** at every power gate \(p^h,\ h>1\). Even allowing *all*
positive comparison starts below \(n\), the last digit \(K_h\)
cannot lie in a window: \(H<n\) implies \(v_p(H)<h\), whereas
\(K_h-W(H+b)\ge h\). A proof using only congruent translation of
previously solved initial segments cannot pay for that last digit.
This is not an obstruction to other forms of gluing, such as modifying
old bits jointly with the new digits.

The [Davis collection's fixed-start and typical-start results](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/)
are partial results. No novelty or full-solution claim is made here.
