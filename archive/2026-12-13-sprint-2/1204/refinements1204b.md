# Independent refinements to the finite #1204 calculation

## All minimum sums through 220

The same shared-tree exhaustive search as in **batch1204b.md** was rerun with maximum k raised to 220 and room for 55 odd primes (the coordinate horizon is unchanged). All 90,314,162 search nodes completed; the run took 138 seconds on this machine. At k=220 the minimum sum is 147,138 versus greedy 149,440, a difference of 2,302. Greedy is worse at every k from 93 to 220. This last assertion is confined to this finite range.

    g++ -O3 -std=c++17 batch1204c.cpp -o batch1204c
    ./batch1204c > replay220.csv
    cmp replay220.csv batch1204c.csv
    python3 audit1204b.py replay220.csv batch1204b.csv verify1204b.csv verify1204b_extra.csv

All 200 smaller batched results and all 106 separately run individual sums match. Witnesses need not match when the optimum is not unique.

## Counting distinct optima through 150

Unlike a search only for strict improvements, the program **ties1204b.cpp** keeps all branches whose lower bounds equal the incumbent sum. It records an exact set of sorted coordinate vectors, clearing that set after any strict improvement and eliminating repeated witnesses arising from different choices of missed classes. At each feasible first-k leaf there is only one possible tuple at the node's lower bound: any other k distinct available integers give a strictly larger sum. When that feasible first-k value improves the current incumbent, the other tuples are already excluded from an eventual tie; the same applies if the value ties the incumbent. The completeness proof of **verify1204b.md** now applies with strict comparison against the upper bound in both pruning tests. Thus every globally minimizing tuple is recorded at least once. Feasibility of only one such tuple in a branch is not otherwise assumed.

    g++ -O3 -std=c++17 ties1204b.cpp -o ties1204b
    ./ties1204b $(seq 1 150) > replayties.csv
    cmp replayties.csv ties1204b.csv
    python3 audit_ties1204b.py replayties.csv batch1204c.csv

There are 151 distinct minimizing tuples across k=1,…,150. Only **k=109** has two; every other k in that range has a unique minimizer. The two 109-tuples each sum to 31,862 and have just 24 entries in common. Their maxima are 642 and 628 respectively. The first extends the unique optimum at 108; only the second is a prefix of the unique optimum at 110. Consequently no single sequence is optimal at all three consecutive lengths 108,109,110, even though each adjacent pair of lengths admits compatible minimizers.

The only k in 2,…,150 for which no length-(k−1) optimum extends by one larger term to a length-k optimum are 93 and 132. In particular no infinite admissible sequence can minimize the sum of every prefix. This also follows directly from the first greedy failure: simultaneous optimality of all prefixes would force the greedy choice at every step, because a cheaper admissible next term would improve the sum at that length.

