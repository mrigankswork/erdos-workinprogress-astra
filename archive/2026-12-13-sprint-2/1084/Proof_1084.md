STATUS: PARTIAL for Erdős #1084. **Exact finite-case proof candidate** (unrefereed): $f_3(10)=25$.

# Ten unit-diameter balls in three-space

The new part under test is an exact upper-bound certificate for **arbitrary** packings, not the 25-contact configuration and not a solution for every $n,d$. No novelty or priority is asserted. This proof does not assume rigidity, numerical completeness, or general position.

**Literature.** [Problem](https://erdosproblems.ai/problems/1084). [Holmes-Cerfon's catalogue](https://personal.math.ubc.ca/~holmescerfon/packings.html) and [paper](https://arxiv.org/pdf/1407.3285) already give 25 as the observed maximum. That paper explicitly does not claim global completeness of its own method; p. 9 describes earlier Arkus et al. work as complete through ten under its enumeration conventions. [Strachan, arXiv:2609.31331](https://arxiv.org/pdf/2609.31331), pp. 3–4, treats earlier computations as lower bounds and proves the unrestricted result up to nine. The approach below builds on his graph method, especially Lemmas 3–4; the proofs and exact checks below are self-contained. See [Bezdek–Khan](https://arxiv.org/abs/1601.00145) for background.

## Reproduction and scope

Run **python3 verify_1084.py** using Python 3.10+ (standard library, integers only). It should report depth 6 for the tetrahedral check, then the following counts. These are branch representatives, **not** counts of isomorphism classes. Nonedges need not be strictly longer than one except at the last step, where this is proved.

| n | target edges | generated | cycle pass | circle pass | H2 | H3 | exceptions |
|---|---:|---:|---:|---:|---:|---:|---|
|6|13|0|0|0|0|0|0|
|7|16|1|0|0|0|0|0|
|8|19|13|11|11|7|4|0|
|9|22|1263|939|807|775|22|R9a ×1, R9b ×9|
|10|26|869|604|428|392|34|R10a ×2|

**Lower bound.** In coordinates $(x/2,y/\sqrt{2},z/2)$ take integer triples $(0,0,\pm1)$, $(s,\pm1,0)$ and $(2s,0,\pm1)$ for $s=\pm1$. They form two reflected octahedra sharing an edge. The histogram of four times squared distances is $4:25,8:6,12:10,16:2,20:2$.

## Why the search is exhaustive

If an $n$-point packing has at least $m$ contacts, keep any $m$ of them as graph edges. If every $(n-1)$-point packing has at most $b$ contacts, each vertex now has degree at least $m-b$. Start with $b=9$ for five vertices (the Gram matrix of four unit displacements with mutual inner product $1/2$ has rank four). For $n=6,\ldots,9$ exclude $m=3n-5$, thus proving $b=3n-6$ as an upper bound. At ten exclude 26. In fact if there were at least 27 contacts at ten, deletion of each vertex would lose at least six, impossible for 27 edges; more generally $8m\le 10\cdot21$ by summing contacts after all deletions. Thus any 26-contact example has **all** its contacts in the graph.

The function **gen** lists nonincreasing degree sequences with the required sum and minimum. In **graphs**, after fixing the first $i$ rows of the adjacency matrix, later vertices having the same target degree and earlier neighbors can still be permuted freely. Hence row $i$ need only join an initial segment of each such group, in every possible combination whose size gives its residual degree. A later row needing zero remaining neighbors cannot be joined; one needing every remaining neighbor must be joined. A completed pair of rows with over five common neighbors or completed triple with three common neighbors is pruned. Each early exit is necessary by the geometry below. Exceptional graphs are tested by exact relabeling, matching each new vertex's degree and adjacency to every previous vertex. The program raises an error on any unaccounted graph.

**Circles.** Distinct points $u,v$ have common unit neighbors on a circle of radius $r=\sqrt{1-|u-v|^2/4}\le\sqrt3/2$ (at most one if degenerate). The chord for angle $\alpha=2\arcsin(1/(2r))$ has length one. When the ring contains at least three points, each gap is at least $\alpha\ge\arccos(1/3)>60^\circ$, so at most five fit. A unit chord connects consecutive ring points. Three distinct centers cannot have three common unit neighbors: a line cuts a sphere at most twice, and three noncollinear centers give at most two by perpendicular bisectors. This forbids $K_{3,3}$. A cycle of unit chords fills the entire ring with equal gaps; hence a triangle or square excludes any further ring point. If $|u-v|=1$, $\alpha=\arccos(1/3)<72^\circ$ and no cycle of at most five is possible. This explains **valid**.

**Additional order obstruction (circ).** Any two ring points $x,y$ that have a common unit neighbor $w$ outside the ring and distinct from the two poles must also be consecutive. Project $w$ orthogonally onto the ring plane. If its projection is the center, its distance one to $x$ forces it to be a pole. Otherwise the line $xy$ bounds a side on which every ring point is closer to $w$ than $x$ is: squared distance on the circle is a constant minus a nonconstant linear functional. If $x,y$ are not consecutive, both open sides contain ring points. This is a contradiction. The code tries all cyclic orders of the known ring points.

## Two tetrahedron exclusions

For a unit tetrahedron and two *different* outside vertices touching opposite edges respectively, these vertices cannot coincide, be adjacent (H1), or have a common neighbor outside the tetrahedron (H2). To see this, put the edge endpoints at $(0,0,\pm1/2)$ and $(1/\sqrt2,\pm1/2,0)$. The outside points are
$$E=(-u/\sqrt2,y,0),\qquad F=((1+v)/\sqrt2,0,w),$$
where $y^2=3/4-u^2/2$, $w^2=3/4-v^2/2$. Separation gives $|y|\le u+1/2$, hence $1/3\le u\le\sqrt{3/2}$ and likewise for $v$. Write $t=u+v$. Then $D^2=|E-F|^2=2+t+uv\ge25/9$. If $D>2$ we are done. A further point touching both is at distance $\sqrt{4-D^2}/2$ from their midpoint. Its distance from the nearest of the four cross-edge midpoints is at most
$$\frac12\left(\sqrt{4-D^2}+\sqrt B\right),\quad
B=(u-v)^2/2+(|y|-1/2)^2+(|w|-1/2)^2.$$
For $t\le1$, $B\le5/18$ and $4-D^2\le11/9$. For $1\le t\le4/3$, $B\le4/9$ and $4-D^2\le8/9$. These follow from $|u-v|\le t-2/3$ and $1/2\le |y|,|w|\le5/6$ in these two ranges. For $t\ge4/3$, $B\le1$ and $4-D^2\le1/3$ using $|u-v|<1$, $uv\ge(t-1/3)/3$. In each case the two square roots sum to less than $\sqrt3$. The parallelogram identity now puts the proposed point at distance less than one from an endpoint of that cross-edge, impossible.

**H3.** For a unit tetrahedron $a,b,c,d$, distinct outside points $e,f$ touching $b,c$ and $c,d$ respectively cannot have another outside point $g$ touching $a,e,f$. Scale lengths by $\sqrt2$ and use $a=0,b=(1,1,0),c=(1,0,1),d=(0,1,1)$. Write $g=(x,y,z)$. Then $|g|^2=2$, $x+y,y+z,x+z\le1$. The points $b,c,g$ are noncollinear: the line through $b,c$ meets the sphere around $a$ only at those two points. Since $a,e$ both touch $b,c,g$, $e$ is the reflection of $a$ through their plane. For
$$N=(b-c)\times(g-c)=(y+z-1,1-x,1-x),$$
we have $e=2(c\cdot N)N/|N|^2$. Thus $|e|\ge\sqrt2$ and $|e-d|\ge\sqrt2$ force
$$2(y+z-x)^2\ge (y+z-1)^2+2(1-x)^2,\quad (y+z-x)(y+z+x-2)\ge0.$$
The same holds exchanging $x,z$ by symmetry for $f$. The function **check_h3** covers $[-2,2]^3$ with eight cubes of radius one in the sup norm, halving each side recursively. All centers are integer triples divided by $D$, with coordinate uncertainty $1/D$. Bounds for each linear form use the sum of absolute coefficients, square bounds use the smallest/largest possible absolute value, and the product upper bound takes the largest endpoint product. Only strict contradictions prune. All cubes are eliminated within six subdivisions; reaching the depth cap would raise an exception.

## Remaining graphs

Vertex labels are the zero-based indices in **exceptional**. Below, a path of unit chords on a ring follows the cyclic order, with one consistent angular increment. For a ring on poles distance $s$, a three-step chord has length
$$F(s)=3-\frac4{4-s^2}$$
when four points fit ($1\le s\le\sqrt2$), by the triple-angle formula. In that range the squared-distance map $G(X)=F(\sqrt X)^2$ has derivative $-8(8-3X)/(4-X)^3$, whose magnitude increases from $40/27$ to $2$.

**R9a.** On poles 0,1 (unit apart) the ring contains the path 2–4–6–5–3. Its end distance squared is $3\sin^2(2\arccos(1/3))=32/27$. But the ring on 2,3 contains the unit square 0–1–8–7–0, forcing pole distance squared two.

**R9b.** Poles 2,3 have ring path 4–0–1–5; poles 4,5 have path 2–6–7–3. Thus $x=|2-3|^2$, $y=|4-5|^2$ obey $x=G(y)$ and $y=G(x)$. The derivative bound forces $x=y$. Their common distance $s=\sqrt{x}$ satisfies $s=F(s)$, so $s>1.28$ by direct substitution and monotonicity. The axes 23 and 45 are perpendicular, and the segment between their midpoints is normal to both, of length $h=\sqrt{1-s^2/2}$. The axes 01 and 67 are respectively parallel to 45 and 23. Indeed on each ring the end chord of a three-step path and its middle edge are parallel, with midpoints on opposite sides of the center because $3\alpha/2>90^\circ$. The midpoints of 01 and 67 are therefore on the common normal, separated by $h+2w$ where $w=\sqrt{3-s^2}/2$. This lies strictly between zero and $0.43+2(0.59)<\sqrt3$. But vertex 8 touches 0,1,6,7, so lies on that same normal, at distance $\sqrt3/2$ from both midpoints. This is impossible.

**R10a.** Poles 0,1 have ring edges 2–3,4–5. Pairs 2,5 and 3,4 are also consecutive in the ring, by the outside-neighbor rule applied to 6 and 7. Poles 2,5 have ring path 0–6–8–1, and poles 3,4 have path 0–7–9–1. Thus $|0-1|=F(|2-5|)=F(|3-4|)$, so $|2-5|=|3-4|$ by strict monotonicity. The cyclic quadrilateral 2–3–4–5 has equal opposite sides, hence is a rectangle. Writing $t=|0-1|\in[1,\sqrt2]$, its diagonal squared is $4-t^2$, so $|2-5|^2=3-t^2$. Substituting gives $t=3-4/(1+t^2)$, equivalently $(t-1)(t^2-2t-1)=0$. Only $t=1$ is possible. But 0 and 1 are a nonedge in the full contact graph, a contradiction.

All cases are excluded, leaving at most 25 contacts, as claimed.

