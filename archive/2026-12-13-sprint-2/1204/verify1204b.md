# Independent reimplementation: Erdős #1204, minimum-sum variant

The object minimized is S(k) = kB(k), not the tuple diameter. A greedy tuple starts at zero and repeatedly appends the least larger nonnegative integer preserving admissibility (some residue missing for every prime). The main CSV contains direct, exact integer runs for every k from 1 through 100, plus k=150.

| k | S(k) | Greedy sum | Difference |
|---:|---:|---:|---:|
| 92 | 21,950 | 21,950 | 0 |
| 93 | 22,474 | 22,480 | 6 |
| 100 | 26,352 | 26,406 | 54 |
| 150 | 63,976 | 64,816 | 840 |

Greedy has the minimum sum at every k≤92 and first fails at k=93. At 93, for example, replace 282 and 530 in the greedy tuple by 366 and 440. The resulting admissible sum is smaller by 6. Optimality follows from the exhaustive run, not merely from this exchange.

## Replay

    g++ -O3 -std=c++17 verify1204b.cpp -o verify1204b
    ./verify1204b $(seq 1 100) 150 > replay.csv
    cmp replay.csv verify1204b.csv

The optional larger sample can be replayed with the same executable, passing the k values in the first column as separate arguments. Computation uses only standard C++17 operations. The search counts are for the named implementation and can differ from those of other exact solvers.

## Why this is exhaustive

1. Translate down to minimum zero: admissibility is translation invariant and the sum decreases under a nonzero downward translation. All remaining values must be even because of p=2. Divide by 2 for the search, preserving residue coverage at odd primes, and double the final sum. Primes larger than k cannot cause an obstruction. Greedy as well must use only even numbers after zero.
2. A node retains all nonnegative values eligible under the forbidden classes chosen so far. The sum of the first k eligible values is a lower bound for every completion. The greedy construction gives an admissible initial upper bound.
3. If those k values are admissible, they attain the node's lower bound. Otherwise find the first prime p for which the first k values cover all residues. Every admissible completion must omit at least one nonzero residue r modulo p because zero remains. Branch on all such choices, always rescanning all primes. Choosing a residue deletes the entire eligible class, not just its current representatives. That prime can never be violated again, so recursion depth is finite.
4. Let y be the next eligible value after the current first k. Forbidding r deletes some current values x; replacing them increases the sum by at least the sum of (y−x) over the deleted x. We skip this class only when that lower bound already meets the incumbent. The branches are ordered by this nondecreasing cost, so later classes can then be skipped as well.
5. The implementation keeps the exact eligible list below T=1024 in halved coordinates. If the next eligible value y is not stored, T is a valid lower bound for it. If there are m<k eligible values stored, it appends the optimistic tail T,T+1,…,T+k−m−1 for the lower-bound test. Whenever this bound could still improve the incumbent, the program throws an error rather than assuming the truncated list is complete. No such error occurred in the reported runs.

The direct enumeration tree and its admissibility checks are replayable from source; the CSV additionally records witnesses in the original unhalved coordinates. These are finite optima, not an asymptotic proof.

