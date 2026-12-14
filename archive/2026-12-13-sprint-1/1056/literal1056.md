# Minimum prime when the singleton {1} is allowed

The exact literal table for k = 2 to 16 (starting at k=2) is:

    5, 17, 17, 23, 71, 599, 599, 3011, 3011, 52163, 52163,
    2374649, 3408707, 26927543, 156821579

These are **not** proposed replacements for [OEIS A060427](https://oeis.org/A060427). That sequence excludes the singleton. The [literal problem and its Lean statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1056.lean#L24-L43) allow it. In particular, against [Paul J. Lee’s stricter minima](https://github.com/Paulee314/erdos1056), the literal primes for 15 and 16 intervals are 26,927,543 and 156,821,579 instead of 34,614,961 and 169,916,011.

## Certificate, including what is imported

A consecutive solution avoids multiples of p, so translate the complete union into [1,p−1]. Its successively increasing factorial cut indices in [0,p−1] then all have the same residue. Allowing an initial cut at 0 adds one occurrence of residue 1 and no other residue. Hence if p beats the known non-singleton minimum for k intervals, then p is in Lee’s full scan with positive-index maximum multiplicity at least k, and at least k positive-index factorials must equal 1. For p=2,3 there are at most two equal factorials even after adding 0!. The script filters the published maximum multiplicity data and recomputes residue 1 from scratch on every candidate up to the first hit. Rows marked “same as conventional” still use Lee’s result for that value. We did not independently redo the huge underlying maximum-multiplicity scan.

For improvements, the recorded factorial cuts are in literal1056.txt. The independent verify_cuts.c code checks primality by trial division and checks the interval products individually, restarting at 1 each time.

## Running the code

The source for the public data is [Lee’s repository](https://github.com/Paulee314/erdos1056). Retrieve [data/cloud_chunks.tgz](https://github.com/Paulee314/erdos1056/blob/main/data/cloud_chunks.tgz) in this directory (approximately 19 MB; SHA-256 5b82f4620626dcad2a77930d143720f435f82bec094dd857377baab23b6ad9fe). The small cloud and Mac high-multiplicity lists are included; see the repository’s Apache-2.0 license.

    cc -O3 literal1056.c -o literal1056
    python3 literal1056.py > rechecked.txt
    cmp rechecked.txt literal1056.txt
    cc -O3 verify_cuts.c -o verify_cuts
    awk '$5=="cuts" {printf "%s %s",$4,$1; for(i=6;i<=NF;i++) printf " %s",$i; printf "\n"}' literal1056.txt | ./verify_cuts

Columns are k, conventional minimum, number of eligible published candidates strictly below it, and the literal minimum plus cuts if that minimum differs.
