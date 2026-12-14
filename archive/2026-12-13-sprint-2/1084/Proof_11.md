STATUS: PARTIAL for Erdős #1084. **Exact finite-case proof candidate** (unrefereed): $f_3(11)=29$.

# Eleven congruent balls: an exact interval and rank certificate

This extends the ten-point argument in **Proof_1084.md**. Run **python3 verify_1084.py** and then **python3 verify_11.py** from the same directory with Python 3.10+. Both use integer arithmetic and only the standard library. The eleven-point run may take around a minute. The previously observed 29 in [Holmes-Cerfon, Table of contact counts](https://arxiv.org/pdf/1407.3285) is not new. The claim here concerns the unrestricted **upper bound**, independently of any catalogue completeness hypothesis. This is not a proof for all sizes and no priority claim is made.

## Lower bound

Let $u,v$ be unit vectors in the horizontal plane with $u\cdot v=1/2$, and let $w$ be a unit normal. Use integer coordinates $(a,b,h)$ meaning $(a u+b v)/3+h\sqrt{2/3}\,w$. The middle layer consists of $(3i,3j,0)$ for
$$(i,j)\in\{(0,0),(1,0),(0,1),(1,1),(2,0)\}.$$
The outer layers consist of $(3i+1,3j+1,\pm1)$ for $(i,j)=(0,0),(1,0),(0,1)$. Nine times squared distance is the form $a^2+ab+b^2+6h^2$ on differences. Its histogram is $9:29,18:6,24:3,27:10,33:6,36:1$. Adding the sixth middle site $(0,6,0)$ gives 33 contacts for twelve balls. See **Proof_12.md** for that upper bound.

## Graph reduction

Assume at least thirty contacts and keep any thirty. Deleting one point leaves at most 25 by the ten-point argument, so minimum degree is at least five. Reuse the graph-generation, cycle, circle and tetrahedron tests from the companion. For the tetrahedron test, the three centers $b,c,g$ defining the reflection are noncollinear: the line through $b,c$ already intersects the sphere around $a$ at those two points only. The run reports:

- 88,486 branches after generation; 59,495 pass the cycle test, 27,281 pass circle ordering.
- H2 eliminates 26,451, H3 eliminates 528. The remaining 302 branches reduce to 26 adjacency arrays. The function **canon** only reorders vertices, recursively choosing the next vertex and refining the remaining groups by adjacency. It need not be a perfect canonical-labeling routine: equality of its complete relabeled adjacency arrays is sufficient for safe deduplication.
- The next tests eliminate all 26 arrays, with branch-node counts $1$ on 22 arrays, $8$ on two, $31$ on one, $87$ on one. Every nonedge is permitted to have distance one. There is no inference from numerical nonconvergence.

## Ring constraints and exact interval cover

Write $d_{ij}$ for **squared** distance. An edge has $d_{ij}=1$. Any nonedge has at least one common neighbor by minimum degree, so $1\le d_{ij}\le4$. Two or more give $d_{ij}\le3$ since the common-neighbor circle has diameter at least one. Three give $d_{ij}\le8/3$ and four or more give $d_{ij}\le2$: some two successive points subtend angle at most $120^\circ$ or $90^\circ$ respectively. For pairs with at least two common neighbors, subdivide $[1,3]$ into closed bins of width $1/R$ with $R=8$, retaining any needed boundary. Single-common-neighbor pairs are left in $[1,4]$ and never enter a ring equation.

For every pair of poles with squared distance $a$ and **each** triple of common neighbors with squared side lengths $x,y,z$, the triple's circumradius squared equals $1-a/4$. The area formula gives the necessary condition
$$F=(4-a)H-4xyz=0,\qquad H=4xy-(x+y-z)^2.$$
Every choice in $[1,3]^3$ gives a nondegenerate triangle, so $H>0$. Also $a+\max(x,y,z)\le4$ by the diameter. All four variables in an equation have at least two common neighbors or are contacts.

The function **tab** builds a conservative table of allowed quadruples. Measures now use integer units of $1/R$: replace $4-a$ in the first factor by $4R-a$. For a box $a\in[a_-,a_+]$, the minimum in $a$ occurs at $a_+$, the maximum at $a_-$. At fixed $a$, multilinear interpolation of the eight vertex values in $x,y,z$ underestimates $F$ by exactly
$$(4R-a)\sum_{t\in\{x,y,z\}}(t-t_-)(t_+-t),$$
where the sum runs over the three variable positions, counting repeats. This follows because only the terms $-(4R-a)t^2$ are not multilinear. Each non-point interval has width one in integer units. Consequently a positive minimum corner at $a_+$ excludes a box, as does a negative maximum corner at $a_-$ after adding $(4R-a_-)$/4 times the number of non-point intervals. Thus the table uses only necessary conditions. Contacts are point intervals, indexed separately from the first nonedge bin.

For every ring equation, intersect its tuple bitset with those supported by the current bin domains at all four coordinates. Discard bins absent from all surviving tuples and iterate to stability. Empty domains or tuple sets exclude that branch. If needed, branch over every remaining bin of one variable; a surviving realization would always follow at least one branch.

## Exact Euclidean-dimension obstruction

For the whole vertex set or any tested subset, let $D$ be the true squared-distance matrix scaled by $2R$. Let $M$ be the analogous matrix of interval midpoints, and $W$ the array of half-widths at that scale, so both are integral. Union domains are enclosed by their interval hulls. Put $E=\operatorname{diag}(\sum_j W_{ij})$. Then
$$M-E\ \preceq\ D\ \preceq\ M+E$$
as quadratic forms, by $2|s_i s_j|\le s_i^2+s_j^2$. On the subspace $\sum_i s_i=0$,
$$s^TDs=-4R\left\|\sum_i s_i P_i\right\|^2,$$
where $P_i\in\mathbb R^3$ are the proposed points. So $M-E$ has no positive direction on that subspace and $M+E$ cannot be negative definite on any four-dimensional subspace of it. Test these necessary conditions using the basis $e_i-e_{\rm last}$. The code checks the full set first and then selected smaller sets (dropping the largest row uncertainty each time); thoroughness of the subset heuristic is not needed for soundness.

**inertia** uses exact symmetric elimination. After moving a nonzero diagonal pivot $v$ to the front, count its sign and take the Schur complement multiplied by $|v|$, optionally dividing by a positive common divisor. If the diagonal vanishes but some off-diagonal does not, adding the corresponding other row and column creates a nonzero pivot by congruence. A zero matrix contributes no signs. Sylvester's law justifies each step. The driver raises an error rather than succeeding on any branch that survives all tests. Together with the lower witness this gives exactly 29.

