# Optional corollary and extra check: $36\le c_3(13)\le38$

This is **not** an exact solution for thirteen balls, nor a claim of priority. The twelve-point result alone gives $11m\le13\cdot33$ by counting each of $m$ contacts in the twelve-point deletions. Thus $m\le39$. The following extra argument excludes equality. The familiar lower bound 36 comes from the origin and all signed permutations of $(1,1,0)/\sqrt2$.

If $m=39$, deleting any point leaves at most 33 contacts, so every degree is at least six. The degree sum is 78, forcing a 6-regular graph. In particular *every* contact is an edge. Apply the [twelve-point graph procedure](Proof_12.md) with the sole degree sequence $(6,\ldots,6)$ on thirteen vertices. Only the vertex-array limit changes in the C++ source. The pair and triple constraints, order restrictions, tetrahedron tests and lexicographic argument apply without change.

The generator visits 1,939,058 row nodes, with 79,694 completed branches and 717 surviving arrays. No relabeling or deduplication is used here. Of these, 715 are excluded at the root by the same exact ring and interval-rank procedure as for twelve points; every nonedge has a common neighbor because $6+6>11$.

For the other two arrays, **every nonedge has at least three common neighbors**. As in the [ring lemma](Proof_11.md), this bounds the squared diameter by $8/3$. Jung's inequality puts all points in a closed ball of radius at most one. Indeed, a smallest enclosing ball has center in the convex hull of its boundary points, since otherwise one can move the center slightly toward a strictly separating plane and shrink the radius. Express the center as a convex combination of at most four boundary points $x_i$ with weights $\lambda_i$ by Carathéodory's theorem. The squared radius is then
$$
\sum_{i<j}\lambda_i\lambda_j\|x_i-x_j\|^2
\le \tfrac43\bigl(1-\sum_i\lambda_i^2\bigr)\le1.
$$

No point of the packing can coincide with that center: separation would force that point to touch all twelve others, not six. Radially project all thirteen onto the unit sphere around the center. For original radii $0<s\le r\le1$, an angle less than $60^\circ$ would have given squared distance less than $r^2+s^2-rs\le r^2\le1$. Thus thirteen projected unit vectors are pairwise separated by angles of at least $60^\circ$, contradicting the classical [three-dimensional kissing-number theorem](https://arxiv.org/abs/math/0410324).

To check, run **python3 -B verify_12.py** and then **python3 -B verify_13.py**. The extra check aborts on any unexcluded branch. It does not decide 37 or 38 contacts.
