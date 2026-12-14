# Independent check: Erdős #1106, partition numbers

This program uses two different ingredients from a generalized-pentagonal recurrence and a running-product freshness test: Jacobi and Gauss theta-series recurrences for the partition numbers, then a batch test modulo the **squares** of products. The only trial factorizations are in the base through 116. No probable-prime decisions are used.

## Replay

    g++ -O3 -fopenmp -std=c++17 verify1106b.cpp -lgmpxx -lgmp -o verify1106b
    OMP_NUM_THREADS=3 ./verify1106b 500000 > replay.txt
    cmp replay.txt verify1106b_500000.txt

Use GNU GMP with C++ headers, a C++17 compiler and 64-bit unsigned long. Omitting the OpenMP compiler option runs the same computation serially. The hash of the line consisting of the literal prefix “p(500000)=”, the endpoint value in decimal, then a single newline is SHA-256 3c81cb26fc00c03d1eef96c464efa046b1c962cc922a5acc1934f8c4f01fb3ae.

## Derivation

Let P(z)=∏_{n≥1}(1−z^n)^(−1)=Σ p(i)z^i and Q=P². Two instances of the [Jacobi triple product](https://dlmf.nist.gov/20.5.E9) give

    θ(z) = 1 + 2 Σ_{j≥1} (−1)^j z^(j²) = P(z²)/Q(z),
    ψ(z) = Σ_{j≥0} z^(j(j+1)/2) = P(z)/Q(z²).

Indeed, in the bilateral series Σ_{j∈ℤ} w^j q^(j²), set (w,q)=(−1,z) for θ and (w,q)=(√z,√z) for 2ψ. Expand products or compare formal power-series coefficients. Thus, writing Q_m for [z^m]Q, with Q_0=p(0)=1,

    Q_m = [m even] p(m/2) + 2 Σ_{1≤j≤√m} (−1)^(j−1) Q_{m−j²},
    p(i) = Σ Q_{(i−t)/2},

where the last sum is over triangular numbers t=j(j+1)/2, j≥0, with t≤i and i−t even. Computing Q_m just before p(2m) needs only earlier p-values. This defines the entire partition sequence exactly.

Trial division by a sieve up to floor(√p(116))+1 suffices for all first 116 values since the partition numbers are nondecreasing. This establishes F(115)=115 and F(116)=117.

For a group of at most 131,072 consecutive indices ending at b, let H=p(1)⋯p(b). At leaf i set m=p(i). A product tree with child products dividing the parent product propagates H modulo the square of each product. The leaf residue (H mod m²) is divisible by m. Its quotient by m equals (H/m) mod m. The gcd d of that quotient with m therefore detects exactly the prime factors of m occurring in other terms up to b.

Replace d repeatedly by gcd(m,d²) until stable. At each prime dividing m, this doubles the exponent in d, capped by its exponent in m. The final d contains the entire prime-power part supported on the other terms. If m/d>1, then p(i) has a prime factor not appearing in any other p(j) through b. This is stronger than being fresh when i is reached. If m/d=1, the code checks index i again directly against the earlier product mod m, using the same exponent-saturation test. Any failure of freshness terminates the program unsuccessfully.

Every index i from 117 onward that passes gives at least one prime not counted by any earlier index. These primes are necessarily distinct. Consequently, a successful run through N proves F(n)≥117+(n−116)=n+1 for every 116≤n≤N. This is a finite verification only. The group test does not imply that primes private through one group remain private through later groups.


## Observed outcome

The N=500,000 run finished successfully in 4 minutes 58 seconds on the machine used here. It returned F(115)=115 and F(116)=117. All 499,884 later terms through 500,000 passed. There were 55 direct prefix rechecks, all in the first group (through 131,188). Every term in each of the last three groups passed the stronger test through its group's endpoint. In particular every p(i) with 393,333 ≤ i ≤ 500,000 has a private prime among p(1),…,p(500,000). The complete output lists the 55 rechecked indices and all group boundaries.
