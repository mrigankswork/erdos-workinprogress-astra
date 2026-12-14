# The maximum number of touching pairs among twelve congruent balls in three dimensions

**Result under review.** The following computer-assisted argument gives $c_3(12)=33$ for arbitrary packings of congruent balls with disjoint interiors. This is a finite case of [Erdős #1084](https://erdosproblems.ai/problems/1084), not a solution for all $n,d$. The configuration and value 33 are familiar from numerical catalogues. The claim for review is the *unrestricted upper bound*. The proof assumes neither rigidity nor completeness of a catalogue. No priority or independent peer review is claimed.

**Reproduction.** Run `python3 -B verify_12.py` with Python 3.10+ and g++ supporting C++17. The command compiles the graph generator in a temporary directory, runs the 10- and 11-point checks, and then rules out 34 selected edges on 12 vertices. The mathematical dependencies are [Proof_1084.md](Proof_1084.md) (including the three residual graph arguments) and [Proof_11.md](Proof_11.md) (the ring and inertia lemmas). The executable checks complement rather than replace those arguments. No network, third-party packages, stored graph list or floating-point solver are required.

## Lower bound

Normalize the diameter to one. Use unit vectors $u,v$ with $u\cdot v=1/2$ in a plane and a unit normal $w$. Write $(a,b,h)$ for $(a u+b v)/3+h\sqrt{2/3}\,w$. Take the following points with nonnegative integers $i,j$:

* $(3i,3j,0)$ for $i+j\le2$;
* $(3i+1,3j+1,\pm1)$ for $i+j\le1$.

On coordinate differences the form $a^2+ab+b^2+6h^2$ gives nine times the squared distance. Its histogram over all 66 pairs is $9:33,\ 18:6,\ 24:3,\ 27:15,\ 33:6,\ 36:3$. Thus there is no overlap, and exactly 33 pairs touch.

## An exhaustive graph reduction

Suppose there are at least 34 contacts and retain any 34 as edges. Nonedges may still be contacts. Removing any vertex leaves at most 29 contacts by the eleven-point result, so each degree is at least five. The degree sum is 68. The generator `gen12.cpp` lists every nonincreasing degree sequence between 5 and 11 of that sum. There are 20, also checked by a separate Python routine.

For each sequence, label vertices in degree order. Of the labelings within tied degree classes, choose one maximizing the upper-triangular adjacency word in row order, with 1 preferred to 0. Such a labeling always exists. We generate a superset of these maximizers:

1. At vertex $i$, fill entries $(i,j)$ for increasing $j>i$ in both possible ways subject to remaining degrees. If a later vertex $j$ requires $t$ edges before the decision, it has $n-i-1$ possible neighbors still available, including $i$. Hence $0\le t\le n-i-1$, with a nonedge forced at zero and an edge forced at the upper endpoint. The residual degree of $i$ must lie between zero and the number of entries still to be filled.
2. If consecutive later vertices $j-1,j$ have the same degree and identical adjacency to vertices before $i$, the pattern $0,1$ at row $i$ contradicts maximality by swapping these two vertices. In the code, the two current masks are equal exactly when their earlier parts agree and $j-1$ has **not** already been joined to $i$.
3. Once row $i$ is complete, compare it with each earlier row $j<i$ of the same degree, ignoring columns $j,i$. At their first differing column $h$, row $j$ must have a 1. Otherwise transposing $i,j$ increases the adjacency word: if $h<j$ the first changed entry is $(h,j)$, and if $h>j$ it is $(j,h)$. The entry $(j,i)$ itself is unchanged. Thus these tests cannot discard every labeling of any graph.

After completing each row, reject a pair with more than five common neighbors or a triple with three or more. Apply the tetrahedral exclusions H1–H3 after zero-based rows 5 and 8 and at completion. These exclusions use only required edges, so additional edges cannot reverse them. At completion apply the circle-order test: on each common-neighbor ring of size at least three, edges and shared outside neighbors distinct from the poles force consecutive positions. We try every cyclic order fixing one ring vertex. For adjacent poles, the number of ring edges must be strictly less than the ring size, as a full cycle is impossible. The geometric proofs are in [Proof_1084.md](Proof_1084.md). The Python checker revalidates every output against the earlier filters and requires exact agreement between the two generators' relabeled eleven-vertex sets.

The standard twelve-point run has 6,631,989 calls to `row` and 115,434 completed branches before the final tetrahedron and circle filters. Of these, 4,353 survive. Reordering vertices and retaining only distinct full adjacency arrays leaves **559 arrays**. Perfect canonical labeling is unnecessary: equal relabeled arrays certify an explicit isomorphism, and duplicates left unmerged would only increase work.

## Exclusion of the remaining arrays

Use the integer interval and dimension argument in [Proof_11.md](Proof_11.md) with $R=8$. The only change is that two nonadjacent vertices can now lack a common neighbor. For these pairs the code explicitly checks a path of length three before using the closed squared-distance interval $[1,9]$; failure would abort, not discard a case. In fact such a pair has two disjoint sets of five neighbors partitioning the other ten vertices. If there were no edge between these sets, minimum degree five would force two complete six-vertex graphs, impossible. With exactly one common neighbor use $[1,4]$. Neither type can enter a ring equation: the poles in an equation have at least three common neighbors, and each pair of the three ring points has both poles as common neighbors. Only pairs with at least two common neighbors need the bin domains in $[1,3]$.

For every admissible pole pair and triple on its ring, the circumradius equation from the eleven-point proof gives a necessary relation among four squared distances. The program prunes unsupported bins and rejects interval boxes when a squared-distance matrix cannot have the required sign and rank on the zero-sum subspace. It branches on all remaining choices of a selected variable. The lower endpoint 1 is always permitted for nonedges. A single unresolved branch would stop the verification with an error.

The 559 arrays use 2,461 search nodes in total. Here are the node counts per array in the form `nodes: number of arrays`:

    1:533   5:1   8:9   10:1   11:1   13:1   22:3   24:1
    25:1   28:1   34:1  36:1   48:1   61:2   73:1   1361:1

No branch survives. Thus at least 34 contacts are impossible, while 33 are attained.

**Audit scope.** [Replay.txt](Replay.txt) records the standard run. An optional `--ascending` flag repeats the 12-point enumeration with reversed degree ordering and compares the complete relabeled sets. It is substantially slower and not required for the argument. See [Gate_1084.md](Gate_1084.md) for prior work and search limitations.
