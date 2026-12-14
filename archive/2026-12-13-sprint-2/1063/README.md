# Erdős #1063: exact minima through k = 150

**Result.** For each integer \(2\le k\le150\), the tables give the least \(n\ge2k\) such that precisely one of \(n,n-1,\ldots,n-k+1\) does not divide \(\binom nk\). The 45 minima and exception indices for \(76\le k\le120\) agree with the previous private computation. The 30 terms for \(121\le k\le150\) extend that run. This does **not** settle the asymptotic question in [Erdős #1063](https://www.erdosproblems.com/1063).

| k | Minimum n | Sole exceptional index e |
|---:|---:|---:|
| 76 | 16,233,110,681,625 | 25 |
| 100 | 24,275,936,775,680,073 | 73 |
| 118 | 12,488,331,360,383,631,792 | 48 |
| 119 | 1,075,680,624,503,443,492 | 65 |
| 120 | 349,159,236,017,505,408,068 | 68 |
| 121 | 36,031,544,587,629,360 | 99 |
| 130 | 2,672,890,339,561,621,920,000 | 0 |
| 140 | 293,365,786,466,311,148,800,071 | 71 |
| 149 | 59,804,718,543,532,815,636 | 14 |
| 150 | 635,423,693,674,165,401,600,036 | 36 |

The index is zero-based: for \(k=150\), the exceptional divisor is \(n-36\). Keep the CSV fields as integers or plain text; spreadsheet defaults can silently round long values.

## 1. A local test from the deleted product

Fix a prime \(p\le k\), let \(a=\lfloor\log_p k\rfloor\), \(V=v_p(k!)\), and \(q=p^{2a}\). For each \(r\bmod q\) put
\[
 d_j(r)=\min(2a,v_p(r-j)),\qquad S(r)=\sum_{j=0}^{k-1}d_j(r)
\]
with the usual convention \(v_p(0)=+\infty\). For any \(n\equiv r\bmod q\), the test for the index \(i\) **at this prime** is exactly \(S(r)-d_i(r)\ge V\).

Indeed, \(\binom nk/(n-i)=\prod_{j\ne i}(n-j)/k!\). In the deleted product the first \(a\) valuation levels always contribute at least
\[
 \sum_{b=1}^a(\lfloor k/p^b\rfloor-1)=V-a,
\]
because a block of \(k\) consecutive integers contains at least \(\lfloor k/p^b\rfloor\) multiples of \(p^b\), and deleting one loses at most one. If any *retained* term reaches level \(2a\), levels \(a+1,\ldots,2a\) already supply the remaining \(a\). Otherwise the capped sum is exact. This proves the test. Larger primes need no test because they do not divide \(k!\). The period is small: \(k<q\le k^2\).

Enumerate all \(r\bmod q\). Comparing the two largest entries of \((d_j(r))_j\), with multiplicity, to \(S(r)-V\) classifies a row as having no failures, a unique failure at a specified index, or at least two failures. For each possible exception \(e\), allow exactly those rows with no failure or failure only at \(e\). In the final all-prime test require a failure at \(e\) for at least one prime. No global assumption about the existence or location of an exception is needed.

## 2. Enumerating all smaller candidates

For each prime, its allowed residues may be projected to a smaller prime-power modulus by taking their image under reduction. This retains every possible solution, even when the projection adds spurious candidates. Select at most one such modulus per prime. The selected moduli \(q_i\) are pairwise coprime. Let \(M=\prod_i q_i\).

For every allowed residue \(r_i\bmod q_i\), define its CRT contribution as
\[
 c_i=(M/q_i)\left(r_i(M/q_i)^{-1}\bmod q_i\right).
\]
This is \(r_i\) modulo \(q_i\) and zero at all other selected moduli. Split the selected moduli into two groups. Generate **all** partial sums modulo \(M\) within each group, producing lists \(A,B\). Thus the projected candidates are exactly \((u+v)\bmod M\) for \(u\in A,\ v\in B\). A group containing no moduli contributes the singleton zero.

Suppose the current exclusive bound is \(U\), initially the inclusive search cap plus one. Set \(H=\min(M,U)\). For each \(u\), a candidate below \(U\) can occur only if its residue is below \(H\). The possible \(v\)'s in the sorted second list then lie in one of two intervals:
\[
 [0,H-u)\quad\text{or}\quad [M-u,M-u+H).
\]
The first interval is empty for \(u\ge H\). These are the cases of no wrap and one wrap, respectively. For each resulting residue the code tests every nonnegative translate by \(M\) between \(2k\) and the current exclusive bound against the original, unprojected tables. When it finds a witness, that value becomes the new exclusive bound. Decreasing the bound cannot skip a smaller solution. Looping over all \(e\) proves minimality whenever a witness is found.

Floating-point estimates only choose the starting cap, the testing order and the filter plan. If the first cap misses, the automatic search enlarges it by a factor of four and repeats. No estimate can discard a solution. For these runs \(q\le22{,}500\); the implementation uses unsigned 128-bit integers for CRT moduli and candidates. Assertions keep \(M\) and the cap below \(2^{125}\), leaving room for addition. Partial-list sizes are capped by choosing fewer filters, never by truncating a list.

## 3. Reproduction and limitations

This is a separately implemented search, **not a blind replication**: earlier work was known to the investigator. The source hash was frozen before the new runs and no prior witness or cap was supplied to the automatic searches. The new algorithm uses a different local criterion and a meet-in-the-middle enumeration. The strict-lower-bound replays reuse the frozen solver; they are not a third independent algorithm.

Files:
- `independent.cpp` and `frozen.sha256`: source and its fixed SHA-256 hash.
- `audit5.csv`, `audit_2_120.csv`, `extension_121_150.csv`: columns \(k,n_k,e\), number of full-table candidate tests, final inclusive cap, number of passes. The five sample indices were also run separately.
- `negative.csv`: same columns, with no witness and exception field \(-1\), for a separate run at each cap \(n_k-1\).
- `check.py` and `checks.log`: direct exact binomial checks for every witness, direct brute force through \(k=18\), comparison of 1,000 pseudorandom exact failure sets to the capped valuation rule, and strict-lower-bound replays for all 149 entries. The prior-table comparison is optional.

Use Python 3.10+ and GCC with 128-bit integer support; keep assertions enabled. Run in a copy of the directory to preserve the original logs:

```sh
sha256sum -c frozen.sha256
g++ -O3 -std=c++17 -Wall -Wextra independent.cpp -o independent
(./independent 76 76; ./independent 100 100; ./independent 118 120) > audit5.csv
./independent 2 120 > audit_2_120.csv
./independent 121 150 > extension_121_150.csv
python3 check.py --negative ./independent
```

For a single strict-lower-bound check, e.g. \(k=150\), run `./independent 150 150 635423693674165401600035`. It must return no witness. If the prior private table is available, add `--prior path/to/exact76_120.csv` to the Python command. The logs report outcomes, not independently checkable exclusion certificates without rerunning the search.

## 4. Public context

[OEIS A389360](https://oeis.org/A389360) links an extended table through 59. [Dream Walk's July posts](https://stacker.news/c2dcad6034/all) report 60–75 with a pending minimality audit. A search on 13 December 2026 for A389360, exact minima, targeted numerical values and recent work on the same finite-table question found no public extension matching 121–150. This is a search result, not a guarantee of novelty. The [claims catalogue](https://erdosproblems.ai/problems/1063) records separate partial results on growth bounds.
