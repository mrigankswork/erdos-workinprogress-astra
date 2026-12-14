# Additional exact run for all k together

The independent shared-tree program enumerates minimum sums for every cardinality simultaneously. See **verify1204b.md** for the normalized coordinates, single-cardinality search, horizon proof, and first nonoptimal greedy prefix.

Run the following for the table through k=200:

    g++ -std=c++17 -O3 batch1204b.cpp -o batch1204b
    ./batch1204b > replay.csv
    cmp replay.csv batch1204b.csv
    python3 audit1204b.py replay.csv verify1204b.csv verify1204b_extra.csv

This run visits 27,754,065 nodes. As a check, the ordinary single-cardinality solver separately evaluated 106 of these 200 cases, including the first 100 and k=150, 160, 175, 180, 190, 200. All overlapping sums agree. The Python audit additionally regenerates greedy by direct trial, checks witnesses and tests the k=93 exchange at every relevant prime. Greedy is strictly suboptimal for **every** tested k from 93 through 200, not just at the endpoint. At k=200 the minimum sum is 119,800 versus greedy 121,462.

**Why sharing the search preserves exactness.** At a node let x₁<x₂<⋯ be the currently available halved coordinates. Let L(k)=x₁+⋯+xₖ. A cardinality is active only if L(k) is strictly less than its known feasible sum U(k). Any inactive cardinality remains inactive below this node, since further deletions cannot lower L(k) and incumbents never increase. If the active set is empty we stop; otherwise let l and h be its smallest and largest members, and g the largest current gap U(k)−L(k). All active cardinalities have their actual first k available below the horizon: the program aborts if the optimistic continuation could improve a cardinality with fewer than k stored candidates.

If the first h are admissible, every shorter prefix is admissible, so we can update every active optimum at once. Otherwise take any prime violated at h. Every normalized admissible tuple, even of smaller cardinality, omits at least one nonzero residue modulo this prime, since it contains zero. Thus branching on the omitted residue loses no admissible tuple, even if the prime exceeds some smaller active cardinality.

For a candidate class r, let C(r) be the sum of x_(l+1)−x over all x≤x_l in that class. Every active k≥l incurs at least C(r) in extra sum upon deletion, since replacements for any removed positions among its first k cost at least x_(k+1)≥x_(l+1). If x_(l+1) is outside the stored range, using the horizon instead only weakens this bound. A branch with C(r)≥g cannot improve any active cardinality. Omitted primes are marked only along their own descendant paths and unmarked on return. These facts prove completeness of the batched variant.

At k=93, the two displaced greedy terms are both 23 modulo 37; the new pair are both 33 modulo 37. The missed residue switches from 33 to 23. For each other prime ≤93 the tuples share a missed residue.

## Prior-work check, without a date filter

* [Erdős Problem a Day's report](https://www.erdosproblemaday.com/report/1204) explicitly computed minimum sums and greedy optimality for k=1,…,22. Its exact diameter data and the [Polymath paper](https://arxiv.org/abs/1407.4897) concern a different objective.
* The [community data](https://github.com/teorth/erdosproblems/blob/main/data/problems.yaml) list three relevant OEIS entries. [A135311](https://oeis.org/A135311) tabulates greedy terms, [A008407](https://oeis.org/A008407) the minimal diameter, and [A023193](https://oeis.org/A023193) the maximum cardinality in a fixed interval. None is the minimum-sum sequence. Their definitions were verified from the [OEIS data repository](https://github.com/oeis/oeisdata).
* Searches for 1204 in the [AI contribution wiki](https://github.com/teorth/erdosproblems/wiki/AI-contributions-to-Erd%C5%91s-problems) and its [notable cases](https://github.com/teorth/erdosproblems/wiki/Notable-cases-of-AI-contributions-to-Erd%C5%91s-problems) had no matching entry. The [aiXiv listings](https://aixiv.online/problems/erdos-1204) cover diameter constructions and comparisons of diameter and mean, not the finite minimum-sum table here.
* Indexed searches on arXiv, Zenodo, GitHub and the web used the problem number, greedy admissible tuples, minimum sums, offset sequence A135311, and the two numerical sums for k=93. I found no prior announcement of this exact transition or extended table. This bounded check cannot establish priority. The asymptotic question is not resolved by the computation.

