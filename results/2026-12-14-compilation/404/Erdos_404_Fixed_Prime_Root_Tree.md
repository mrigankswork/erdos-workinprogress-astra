# Erdős #404: a large p-adic set of normalized starts (partial)

Fix an odd prime p and an integer G≥1 such that the subset sums of the signed reciprocal factorials (-1)^j/j!, 0≤j<p, cover Z/p^h for 1≤h≤G. The large-prime determinant proof gives G≥c log p/log log log p for large p. In fact G=1 works for every prime by adding nonzero elements and Cauchy–Davenport; any stronger verified G can be substituted.

For a∈Z_p put S_a= {1+Σ_{j≥1} ε_j(a+1)…(a+j): ε_j∈{0,1}}. The series converges uniformly on Z_p×{0,1}^N since the valuation of the j-fold product is at least v_p(j!). The set E_p={a:0∈S_a} is compact. It is nowhere dense: each a≤−3 an integer yields a finite series of integers, every nonconstant term divisible as an integer by a+1, and thus not zero. These negative integers are dense in Z_p.

**Theorem.** Given such p,G, dim_H(E_p)≥1−p^(−G). In addition, for large N there are at least p^[(1−p^(−G))N] N^(−O_{p,G}(1)) classes of integer a modulo p^N for which f(a,p)≥v_p(a!)+N for all positive representatives. This does not show E_p contains a positive integer.

## 1. Roots parametrized by factorial bits

Let x=a+2 range over pZ_p. Include the three factorials a!, (a+1)!, (a+2)!, whose sum divided by a! is x². Any additional term ((a+2)+j)! divided by a! gives x(x−1)P_j(x), where P_j(x)=∏_{i=1}^j(x+i). Only permit j≥m₀p with m₀≥max(2,G). Thus the normalized sum is xF(x), with F(x)=x+(x−1)Σ ε_jP_j(x). Each correction is p-Lipschitz on pZ_p: in a telescoping difference between P_j(x) and P_j(y), at least one factor from i≡0 modulo p remains alongside x−y. This also holds for the (x−1) factor. The infinite sum preserves this estimate. For any finite or infinite bit string, contraction on pZ_p gives a unique root of F there. Moreover F is an isometry there, since F(x)−F(y)≡x−y mod p(x−y)Z_p. No root can be a negative integer −i with i≥1, since that would give a normalized zero at a=−i−2, already excluded. x=0 is allowed.

## 2. A branching measure

At stage m≥m₀, look at a parent root y for the previously chosen finite prefix j<mp. Put D_m=v_p(P_mp(y))≥m and u_m=min(G,v_p(y+(m+1)p)), interpreting v_p(0)=∞ (the negative-integer exclusion actually rules out y=−(m+1)p). Add a subset of m p≤j<(m+1)p. After division by P_mp(y), the possible terms modulo p^u correspond, up to a common unit factor, to the signed reciprocal factorials: y+mp≡−p mod p^u, so ∏_{i=1}^r(y+mp+i)≡∏_{i=1}^r(i−p) mod p^u. At r=p−1 this product is a unit, and division by it leaves (-1)^k/k!, with k=p−1−r. Hence we may choose one subset for each residue class modulo p^u, choosing among these p^u branches uniformly.

Every child root y' satisfies y'≡y mod p^D by evaluating the child function at y and using its isometry. Each factor y+i for 1≤i≤mp has valuation <D, since there are at least two multiples of p among i≤mp. These valuations consequently remain unchanged at y', and the capped exponent u_m remains unchanged since D≥G. For two different chosen subsets, their normalized block evaluations at y differ modulo p^u after division by P_mp and removal of the common unit, so the same holds at y' because the block's relative polynomials depend only on y' mod p^u. Thus the full functions differ there by a value of valuation <D+u, and the two child roots are distinct modulo p^(D+u) by isometry. Further terms j≥(m+1)p are divisible by p^(D+u) when evaluated at a descendant inside the corresponding child ball, so descendants remain in distinct child balls past this stage. The depths D_m strictly increase along every branch and tend to infinity. The limiting roots exist and satisfy the infinite normalized identity by uniform convergence.

For a limiting root x, use D_m(x)=v_p(P_mp(x)) and u_m(x)=min(G,v_p(x+(m+1)p)). The preceding invariance proves that a ball of precision N≥D_m(x) centered at x has branching measure at most p^(−Σ_{r=m₀}^{m−1} u_r(x)). Since x∈pZ_p, counting length-m arithmetic progressions at each modulus gives
Σ_{r=m₀}^{m−1} u_r(x) = (m−m₀) Σ_{k=0}^{G−1} p^(−k) + O(G).
Indeed D_m≥D_{m−1}+u_{m−1}, so the earlier child balls are resolved at precision D_m.

## 3. Valuation spikes and dimension

For each sufficiently large i take R=⌈8 log_p i⌉ and t=⌊3 log_p i⌋. If the root is x≡−i mod p^R then tp<i and v_p(x+j)=v_p(i−j) for all 1≤j≤tp, since those valuations are <R. It follows, by counting multiples, that D_t(x)≤tp/(p−1)+log_p i≤7 log_p i. The branching measure of the ball x≡−i mod p^R is therefore O_{p,G}(i^−3), since each stage contributed at least one digit. Remove these spike balls for sufficiently large i, retaining at least half the measure. The support is compact (nested limits give a continuous root map since D_m≥m uniformly) and excludes every −i with i>0, so the finitely many earlier valuations are uniformly bounded. On the remaining set, every x has max_{i≤mp} v_p(x+i)=O_{p,G}(log m) and therefore D_m(x)=mp/(p−1)+O_{p,G}(log m). 

At precision N choose m=floor((p−1)N/p)−O_{p,G}(log N) with D_m(x)≤N uniformly. The measure of any modulus-p^N ball hitting the resulting set is at most N^{O_{p,G}(1)}p^{−(1−p^(−G))N}. This gives the asserted dimension by the mass distribution principle. It also lower-bounds the number of occupied residue classes by a constant times the reciprocal of that bound. For an integer a in such a class (with center x−2), take the same finite bits that realize the normalized congruence at precision N; polynomial evaluation is congruence-preserving, and every further term is divisible by p^N by the uniform factorial bound. For a>0 this yields a genuine finite factorial sum starting at a with v_p at least v_p(a!)+N.

## What remains open

The finite successful residue classes are compatible along uncountably many p-adic starts, but a positive integer must keep all sufficiently high base-p digits equal to zero. The present construction only controls a capped number of lift digits per jump and does not force this tail. This theorem is a fixed-prime result about *varying starting indices*, not evidence of an identified fixed positive start with f(a,p)=∞.

