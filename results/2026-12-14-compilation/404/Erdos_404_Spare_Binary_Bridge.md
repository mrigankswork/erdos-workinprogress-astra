# Erdős #404: an explicit fixed-prime binary bridge

**Finite computer-assisted result. Not a proof of the infinite conjecture.** All constructions below use positive signs, distinct factorials and \(p=1009\). No probability assumption or search over the actual starting integer enters the certificate. The idea is to impose increasingly many vanishing low digits within a binary tree, retaining each permitted sum, and at its root check just the next two digits exhaustively. This is a generalized-birthday construction; the finite verification, not a random-list heuristic, proves coverage.

## One row, preserving both old alphabets

Let \(n\) be a multiple of \(p\) with \(n\ge 2p\), \(h=v_p(n)\), \(V=v_p((n-1)!)\), and number the preceding row by reversed offsets \(j=0,\ldots,p-1\), meaning \((n-1-j)!\). Reserve \(j=0,\ldots,23\) and \(64,\ldots,88\) for other uses. The remaining 960 positions alone can supply **any** multiple of \(p^V\) modulo \(p^{V+\min(h,11)}\) by a binary subset. Indeed, after normalizing by \((n-p)!\), the coefficients are given exactly modulo \(p^{\min(h,11)}\) by
\[
 w_{p-1}=1,\qquad w_{j-1}=-j w_j,
\]
since the consecutive-factor ratio is \(n-j\). The normalization is a unit times \(p^V\).

The complete deterministic verifier is `verify_404_spare.cpp`. Its ten first-digit weights are congruent up to individual signs to \(t2^i\) for \(0\le i<10\) for a common unit \(t\) modulo \(p\). Negative signs are harmless: complementing the corresponding binary choices translates the entire sumset. Since \(2^{10}\ge p\), the first digit is covered.

For \(d=1,2,3,4,5\), use a separate set of \(15\cdot2^d+4\) positions in a depth-\(d\) tree. Its output consists of actual subset sums divisible by \(p^{2d-1}\), reduced modulo \(p^{2d+1}\). Dividing out the guaranteed power, the root checks all \(p^2=1,018,081\) possible residues are present. This uses exactly
\[
 10+34+64+124+244+484=960
\]
indices. Choose the first digit and then the five root outputs in order to match any prescribed residue; a choice at a later stage never changes an earlier digit.

Here is the verification invariant. At a leaf, list every binary sum of its assigned indices modulo the tree modulus. The first merge keeps every pair of child entries summing to zero modulo \(p\), and divides the sum by \(p\). At every higher merge use \(p^2\) in place of \(p\). The modulus of the list drops by the same factor. If the common divisor at a merge is \(Q\) and the two entries are \(Qu+r,Qv+s\), \(0\le r,s<Q\), a retained pair has \(r+s\in\{0,Q\}\); the normalized result is \(u+v+1_{s\ne0}\) reduced modulo the new modulus. Bucketing one child by its residue finds precisely these pairs. By disjointness of the two subtrees, every retained value is realized by a binary word. No claim is needed that every binary word satisfying the final divisibility was retained. At the root it suffices to record a presence bit for each of the \(p^2\) final residues. The printed number missing was zero at each of the five roots.

Reproduce with assertions enabled (do not use `-DNDEBUG`):
~~~sh
g++ -std=c++17 -O3 verify_404_spare.cpp -o verify_404_spare
./verify_404_spare
~~~

## How a finite jump bound translates to the original first term

Whenever every jump of height at most \(H\) can be bridged, and any multirow bridges are disjoint and reserved beforehand, start with \(1!+(p-1)!\), divisible by \(p\) by Wilson's theorem. Process rows beginning with \(p!\), canceling the incoming residue by the binary bridge for the next jump. Stop just before the first height-\(H+1\) gate at \(p^{H+1}\). The sum already vanishes to precision at least
\[
 v_p((p^{H+1}-p)!)=\sum_{j=1}^{H}(p^j-1)=\frac{p(p^H-1)}{p-1}-H.
\]
This gives an explicit lower bound on \(f(1,1009)\) with \(H=11\) from one row. It does not supply arbitrarily many digits at this or any other fixed prime.

## Two rows, both old alphabets still reserved

If \(h\ge12\), consider the row before the terminal row. Its valuation is \(V-1\), since \(v_p(n-p)=1\). Its reversed weights normalized to its first factorial obey
\[
 w_{p-1}=1,\qquad w_{j-1}=-(p+j)w_j\pmod{p^{11}}.
\]
This is a different finite check from the single-row one. Applying the same five-tree pattern to these weights covers 11 digits, from valuation \(V-1\) through \(V+9\) inclusive. The terminal row now only has to deliver the digits at \(V+10,V+11\). A depth-5 tree on 644 of its spare indices, **dividing by \(p^2\) at all five merges**, achieves every multiple of \(p^{10}\) modulo \(p^{12}\) after that row's own normalization. Multiplication by the unit part of its first factorial does not affect this property. The two-row verifier reported zero missing at all six roots. With the first construction, this raises \(H\) to 12 while using only spare indices. One sets aside the predecessor of each height-12 gate in advance instead of trying to change it after it was used. Such gates are separated by at least \(p^{12}\) factorial indices, and their predecessors need no other bridge.

~~~sh
g++ -std=c++17 -O3 verify_404_two_rows.cpp -o verify_404_two_rows
./verify_404_two_rows
~~~

## Three rows, ordinary binary choices

If \(h\ge13\), the three rows ending just before \(n\) have valuations \(V-2,V-1,V\), since \(v_p(n-p)=v_p(n-2p)=1\). More generally, for the row ending at \(n-ap-1\) the consecutive-factor ratio modulo \(p^h\) is \(-(ap+j)\) in the reversed recurrence. The following checks use the indicated **different** values of \(a\):

* \(a=2\): the first-digit pattern and the five trees on 960 spare positions cover all 11 digits from \(V-2\) through \(V+8\).
* \(a=1\): the 644-position tree delivers the digits \(V+9,V+10\) by covering all multiples of \(p^{10}\) modulo \(p^{12}\) relative to this row.
* \(a=0\): a depth-6 tree on 964 positions, with first merge dividing by \(p\) and the other five by \(p^2\), delivers digits \(V+11,V+12\). Here the positions are selected from **all** 1009 indices: this last step is binary but does not preserve both earlier alphabets.

The three-row verifier reported zero missing of 1,018,081 at every one of the seven roots. Use this bridge only for height 13, the two-row one for height 12 and the single-row one below height 12; all multirow bridges are disjoint since the earliest spacing between their endpoints is \(p^{12}\). Thus the lower bound above holds with \(H=13\), i.e.
\[
 \boxed{f(1,1009)\ \ge\ \sum_{j=1}^{13}(1009^j-1).}
\]

~~~sh
g++ -std=c++17 -O3 verify_404_three_rows.cpp -o verify_404_three_rows
./verify_404_three_rows
~~~

Arithmetic note: \(p^{12}\) fits in unsigned 128 bits, but \(p^{13}\) does not. The last verifier represents values modulo \(p^{13}\) by their low base-\(p\) digit and their quotient modulo \(p^{12}\), combining carries explicitly. Products of a 12-digit number by a small factor are evaluated after splitting off its most significant digit; the remaining intermediates are bounded by \(4p^{12}<2^{128}\). Bucket indices use ordinary nonnegative integers; the fixed 64-bit permutation is only a way of choosing disjoint positions, not a probabilistic premise.

The number of leaves in these particular trees doubles every two levels of precision. Extending this finite certificate to all heights is not justified. Nor does the large lower bound imply that the valuation is infinite.

## Stronger variant: preserving both alphabets even at height 13

One may replace the unrestricted 964-position last tree by a correlated 960-position tree on precisely the spare indices. The first two rows are unchanged. At depth 6 use 64 leaves of 15 bits each. At four of the sixteen depth-2 nodes (starting offsets 0, 240, 480, 720 in the permuted list of 960 positions), allow the two constituent first-level merges to have residues either \((0,0)\) **or** \((1,p-1)\) modulo \(p\). At each of those nodes use the union of the two permitted output lists, not a sum of the lists: the same indices are available for one alternative or the other, never both simultaneously.

In the second case a first-level merge requiring residue \(b\) joins entries with residues \(r,s\) satisfying \(r\equiv b-s\pmod p\). Its quotient after removing the low digit is the sum of the two entry quotients plus \(1_{s>b}\). As the two first-level residues now add to \(p\), add one extra unit to the first quotient before their parent merges them. The parent therefore sees exactly the true combined sum divided by \(p\). All other merges and disjointness arguments are as before. The verifier below returned zero missing of 1,018,081. Thus the full height-13 claim also holds while keeping both original alphabets free in every row.

~~~sh
g++ -std=c++17 -O3 verify_404_spare_top13.cpp -o verify_404_spare_top13
./verify_404_spare_top13
~~~

Method background: compare [Wagner, A Generalized Birthday Problem](https://people.eecs.berkeley.edu/~daw/papers/genbday.html). For the factorial question and previous asymptotic partial work, see the [Davis collection, Erdős #404](https://itsdavis.com/solved-conjectures/results/erdos-404-factorial-sums/). This finite certificate makes no priority claim relative to other finite searches.
