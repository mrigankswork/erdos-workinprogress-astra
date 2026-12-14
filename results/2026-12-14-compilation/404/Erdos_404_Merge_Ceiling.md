# Erdős #404: a depth ceiling for disjoint bounded-digit merge trees

**Architecture-specific obstruction.** This applies to the finite generalized-birthday bridge used in *An explicit fixed-prime binary bridge*. It does not rule out unrestricted correlations or full binary coverage.

Let \(n\) be a positive multiple of \(p\), \(h=v_p(n)\) and \(V=v_p((n-1)!)\). Assign nonempty, pairwise disjoint subsets of \(1,\ldots,n-1\) to the leaves of a tree. A leaf \(L\) starts with integer grade \(a_L=\min_{m\in L}v_p(m!)\); this means the raw list is normalized to that many low zero digits, not that every entry has exactly that valuation. An internal node \(u\) with at least two children merges their lists and declares a new grade \(a_u\). Allow arbitrary filters and correlations, subject only to
\[
 a_u\le r+\min_{w\text{ child of }u} a_w
 \tag{1}
\]
for a fixed \(r>0\). Counting a larger gain as just one digit because most digits were skipped would violate (1). Leaves already achieving extra cancellations must likewise be charged for them. The model permits unions of alternative filters on the same tree; the grade is the common guarantee for the output.

If each leaf consumes at least \(b\) coordinates, the root satisfies
\[
 a_{\rm root}-V\le r\log_2\left(\frac{p}{b(1-2^{-1/r})}\right).
 \tag{2}
\]
If all leaves are in the last row and use at most \(N\) positions altogether, the right side improves to \(r\log_2(N/b)\). In particular the 960-position final tree in the spare bridge uses 15 coordinates at each leaf and \(r=2\). For a tree of this form delivering the last two digits of a height-\(h\) jump, the required grade is \(V+h-2\), hence **\(h\le14\)** in one row. The verified tree reaches 13, even with the earlier two alphabets retained.

**Proof.** The potential \(2^{(a_u-V)/r}\) is at most twice the smallest child potential, hence at most their sum. Each leaf potential is at most \(1/b\) times the sum of \(2^{(v_p(m!)-V)/r}\) over its coordinates. When these contributions are summed, each valuation \(V-d\) occurs at most \(p\) times because each interval of \(p\) consecutive factors contains a multiple of \(p\). The geometric series gives (2). For a single row, all coordinates have the same valuation. This also shows that for *fixed* \(p\), a tree reaching the last fixed number of digits of an unbounded jump must have some step with gain at least \((1-o(1))h/\log_2 h\): otherwise (2), using \((1-2^{-1/r})^{-1}=O(1+r)\), contradicts the required grade.

There is an averaged refinement for binary trees. Follow a path from the root by choosing each child fairly. Write \(P_L=2^{-d_L}\) for its leaf probabilities, \(d_L\) the leaf depth, and \(R_u=a_u-\min_{w\text{ child of }u}a_w\) the actual gain at each node. For every fixed \(r>0\), **without** assuming (1),
\[
 \mathbb E\sum_{u\text{ internal on path}}(R_u-r)
 \ge a_{\rm root}-V-r\log_2\left(\frac{p}{b(1-2^{-1/r})}\right).
\]
Indeed along each path the sum of gains is at least \(a_{\rm root}-a_L\), and
\[
 \mathbb E[(a_L-V)/r+d_L]
 =\sum_L P_L\log_2\left(\frac{2^{(a_L-V)/r}}{P_L}\right)
 \le\log_2\sum_L 2^{(a_L-V)/r}
\]
by concavity. Apply the same leaf estimate. Thus rare larger merges cannot suffice if their expected excess gain on a fair path stays bounded. The argument makes no assertion about the computational difficulty of an unbounded-gain merge, or of a method without this tree representation.
