# Arbitrary weights: a general Wilson inflation obstruction

This is a draft proof of a partial result, not a resolution of Erdős #734 or a claim of publication priority. The rank lemma and definition of a Wilson construction are in HANDOFF_734.md.

**Theorem.** Let a proper, nontrivial master PBD have v active points. Let a Wilson weighting and within-fiber completion produce a design on n points, with E=n−v excess weight. Set K=sup_{u>=2} (number of output blocks of size at most u)/u and H=ceil(log_2(v)). If K=O(sqrt(n)), then E=O(n^(10/11)(log n)^(5/11))=o(n). The hypothesis holds under a pointwise O(sqrt(n)) size cap, and also under an O(sqrt(n)) per-unit-width bound on the aligned square-to-square windows: summing the widths of windows intersecting [2,u] gives O(u). Thus a potentially successful general Wilson construction cannot inflate the active master by a positive fraction of the output size.

**Proof.** Put e_x=w_x−1 and L_x=sum_{B∋x}1/|B|. In a dyadic master size class (U/2,U], the sum of E_B=sum_{x∈B}e_x is at most the number of ingredient blocks of sizes at most U, by the rank lemma, and so is at most KU. Therefore sum_x e_x L_x<=2KH. Assume E>0 and let lambda=4KH/E. The low-load set S={x:L_x<=lambda} carries at least E/2 excess weight. If lambda>=1/10 then E<=40KH and the result holds. Below suppose lambda<1/10.

If x has d_x master blocks through it, Cauchy–Schwarz gives
d_x² <= L_x sum_{B∋x}|B| = L_x(v−1+d_x) <=2vL_x.
For two points x,z in S, every point outside their common block is identified by its two lines through x and z, since distinct master blocks intersect at most once. Consequently their common block omits at most (d_x−1)(d_z−1)<=2v lambda points. If |S|>=2, all of S lies in a single such block L: two distinct blocks of size at least v−2v lambda through one point would together exceed v.

Two elementary counting observations:
1. If a master spoke through x has s other points, fix one representative in one of those other fibers. Pairing that representative with all w_x points in x's fiber requires w_x distinct ingredient blocks of size at most s+1. Hence w_x<=K(s+1)<=2Ks.
2. The number of master blocks of size at most u is at most Ku, since each has a distinct ingredient block of size at most u. Every master block avoiding x meets each spoke at x in at most one point and hence has size at most d_x.

If S={x}, then w_x>=E/2. The d=d_x>=2 spokes have sizes s_i>=w_x/(2K) excluding x and partition v−1 points. The number of ordered pairs from distinct spokes is at least (v−1)(d−1)w_x/(2K). The master blocks covering those pairs avoid x; there are at most Kd of size at most d. Thus the ordered pair count is at most Kd³, and w_x v=O(K²d²)=O(K² v lambda), using v>=3 and d>=2. This yields E²=O(K³H).

Otherwise set h=v−|L|; nontriviality and collinearity above give 1<=h<=2v lambda. For each x∈S, its spokes other than L partition the h outside points, with each spoke having at least w_x/(2K) outside points. There is at least one such spoke, so d_x<=4Kh/w_x. The ordered master pairs from L minus x to the outside number (|L|−1)h, which is Omega(vh). Their blocks avoid x, so they lie in at most Kd_x blocks of size at most d_x. Hence vh=O(Kd_x³) and w_x³=O(h²K⁴/v). Write A=max_{x∈S} w_x.

Fix y outside L. The blocks B_xy for x∈S are distinct, contain one point of L, and have outside counts s_x>=1. Their outside sets minus y are disjoint, so sum_{x∈S}(s_x−1)<=h−1. Each associated ingredient has at least w_x distinct blocks of size at most s_x+1 by observation 1. Put T=floor(E/(4K))−1; the sum of w_x over s_x<=T is at most K(T+1)<=E/4. Thus at least E/4 weight lies on at least E/(4A) points with s_x>T. Unless E<16K (already sufficient), T>=E/(8K); disjointness gives h=Omega(E²/(KA)). Combining with A³=O(h²K⁴/v) gives E⁶ v=O(h⁵K⁷). Substitute h<=8vKH/E to get E¹¹=O(v⁴K¹²H⁵). Now use v<=n, K=O(sqrt(n)), and H=O(log n) to obtain the stated bound, which also dominates the previous cases. End proof.

**Window transfer back to the master.** In an aligned square window [s,t] with s>=2, ingredients with a full transversal transfer an actual block in the same window. Every other master block in that window contributes at least s actual blocks of size at most t. The latter count bounds the number of such split masters by Kt/s=O(K). Therefore a master inherits an O(sqrt(n)) window bound from a successful output, and because v=n−o(n) in the theorem, it is O(sqrt(v)). Weighting may change exact sizes but cannot create a good square-window master out of a bad one.

**Limits.** The theorem does not apply when the active master is one full block, where the whole problem is shifted into a large single group-divisible ingredient. Nor does it exclude a short order adjustment with E=o(n). It does not address constructions that combine pairs from different master blocks in the same output block.
