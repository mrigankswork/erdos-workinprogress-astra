# Erdős #1106: two exact partition-prime computations

Write p(i) for the partition number and F(n) for the number of distinct primes dividing p(1)⋯p(n). These are **finite** theorems, not a proof for all sufficiently large n.

* F(115)=115 and F(116)=117. For every integer 116 ≤ n ≤ 250,000 we have F(n) ≥ n+1.
* For every 482 ≤ i ≤ 250,000 there is a prime dividing p(i) that divides **no other** p(j) in 1 ≤ j ≤ 250,000. This last condition includes later indices, not only those preceding i. Exactly 249,838 terms across the full interval have such a private prime, and 481 is the last exception.

The first part of [#1106](https://www.erdosproblems.com/1106), divergence of F, was already known. The comparison points found for the second part were [OEIS A194259](https://oeis.org/A194259) and the [August 11 computation through 10,100](https://www.erdosproblemaday.com/day/1106-partition-prime-frontier). These results extend the checked interval, not the table of exact F values. No claim of absolute priority is needed.

## Reproduction

Use a C++17 compiler with GMP, its C++ development headers, and 64-bit unsigned long. Standard output is deterministic; timing and progress messages are not part of the result files.

    g++ -std=c++17 -O3 p1106.cpp -lgmpxx -lgmp -o p1106
    ./p1106 250000 > test1.txt
    cmp test1.txt p1106_250000.txt
    g++ -std=c++17 -O3 private1106.cpp -lgmpxx -lgmp -o private1106
    ./private1106 250000 > test2.txt
    cmp test2.txt private1106_250000.txt

The two runs used about 88 s and 183 s respectively on the machine used for this computation. The two programs implement Euler's pentagonal recurrence separately, using p(0)=1, negative subscripts zero and offsets j(3j±1)/2 with sign (−1)^(j−1), j≥1. They agree on the displayed p(250000). Their divisor tests differ: the first works with earlier terms only; the second uses all terms except the current one.

## Why composite cofactors suffice

For integers m≥1 and H>0, start with u=m. Divide u repeatedly by gcd(u,H) until this gcd equals 1. Each nontrivial division decreases u. What remains is exactly the product, with full multiplicities, of all prime powers in m whose primes do not divide H. In particular u>1 certifies at least one such prime. It is immaterial whether u itself is prime. One can use any fixed residue H mod m instead of H, because each intermediate u divides m. A zero residue causes no problem: it strips m completely. Neither test relies on a probabilistic primality check.

**Prefix test.** The first program factors p(1),…,p(116) by trial division. It obtains 117 distinct primes up to index 116. At each i≥117 it takes m=p(i), H=∏_{j<i} p(j). Every one of the 249,884 remaining cofactors is >1. Each supplies a new prime not counted earlier, so F(n)≥117+(n−116)=n+1 throughout the stated range.

For speed, a product tree stores the product P at each node. The node receives the earlier-product residue h modulo P. If its children have products L and R, they receive h mod L and (hL) mod R. The previous blocks are included using their exact cumulative product. This proves the invariant by induction down to each leaf.

**Private-prime test.** Here m=p(i) and H=∏_{1≤j≤250000, j≠i} p(j). The second program reports every i at which u=1. It first calculates the product of all other blocks modulo the current block product. Within that block, a node holding the product of everything outside the node, reduced modulo LR, passes (hR) mod L to the left and (hL) mod R to the right. At a leaf the desired H is obtained modulo m. Thus every omitted index in the exception list has a private prime. A private prime for one term cannot serve any other term in this block.

