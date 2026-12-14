# Erdős research: follow-up proof files

These are partial research results, not complete solutions, and have not been peer reviewed. Numbers in filenames refer to Erdős Problems.

- **#1106:** The PDF and TeX in partition_density give lower counts of indices with polynomial-size prime factors in every dyadic interval, and a rank-avoidance generalization. The large primes need not be distinct across indices.
- **#677:** Saturated_Ratios gives multiplicative independence modulo every prime for the within-block ratios of a hypothetical sufficiently large equal-LCM pair. At length seven this applies at all heights using Julsgaard's reported finite exclusion (Theorem 10.4). Sparse_Saturation sharpens the general threshold for equal-LCM pairs. Neither argument excludes every collision.
- **#404:** Fair_Envelope_Three_Eighths sharpens the varying-start divisibility exponent and the fixed-start residue-support bound. The preceding three proof notes give details of the transfer and of the separate repetition relaxation. The exact numerical check can be replayed with `g++ -O3 verify_404_fair_envelope.cpp -o /tmp/verify-fair && /tmp/verify-fair`. A large support does not imply that the residue zero is attained indefinitely.
- **#1056:** Quantitative_Chain_Alternative counts primes admitting growing chains if strict three-interval primes in the specified class are sufficiently sparse. Section 4 separately gives an unconditional count along unbounded ceilings for the restricted symmetric configurations.
