# Recovered exact 12-dimensional results (CHM-014–018)

Use the original ordered input in research/results.md and verification/12d-global/verify_candidates.py: G=Z6×Z2, ζ=exp(πi/3), reference phases w0,w1,w2 and known completion w3. Let C_q(t)=Σ_x q(x+t)conj(q(x)). For two Fourier phase bases, Parseval gives the sum of the squared deviations of all d² cross probabilities from 1/d as E=Σ_{t≠0}|C_q(t)|²/d².

## CHM-014. Global sparse rigidity, at most three changed positions

For any unit-modulus λ with A={x:λ(x)≠1}, |A|≤3, put h=w3 λ. Then
$$\sum_{a=0}^2 E_a(h)\ge {1\over72}\sum_{u\in A}|\lambda(u)-1|^2.$$
Here E_a is the full cross-probability squared error against w_a. This is a global angular bound on a small support, not a bound for unrestricted supports.

**Proof.** Write δ=λ−1 and q=w3 conj(w_a). For t outside A−A,
$$C_{q\lambda}(t)=\sum_x q(x+t)\overline{q(x)}(\delta(x+t)+\overline{\delta(x)}),$$
because C_q(t)=0 and the quadratic term vanishes. In real coordinates δ(u)=a_u+i√3 b_u let v collect a_u,b_u and D=diag(1,3,…). Construct integer matrices Rre,Rim by taking 2Re C and 2Im C/√3 from all such shifts and the three references. The exact certificate checks the positive-semidefinite matrix RreᵀRre+3RimᵀRim−8D for every support of sizes 1,2,3 (12+66+220=298). Its PSD test uses exact rational Schur complements; a zero pivot must have zero remaining row. It follows that the retained sum of squared correlations is at least 2vᵀDv, and division by 144 proves the assertion. See verification/additional/check_recovered.py. This is the source-era theorem 4.2, independently rerun in this release.

## CHM-015. Pappus line graph

Take all 36 normalized rays from CHM-001, with the six overall sixth-root phases restored. Join two of the 216 distinct vectors iff they differ at exactly four positions. There are 432 edges and eight connected components of size 27, each isomorphic to the line graph of the Pappus graph (54 edges).

**Proof/certificate.** Construct the three phase representatives times all 12 characters and all 6 phases, compute Hamming distances exactly, and take connected components. Define the Pappus incidence graph on the nine points (x,y)∈F3² and nine lines X=c, Y=c, X+Y=c. Its 27 incidence edges yield the line graph with adjacency exactly when two edges share an endpoint. The verifier constructs this graph and finds an adjacency-preserving bijection with each of the eight components by exhaustive partial-map extension. Neither phase labels nor overall phases count as new MUBs.

## CHM-016. Joint local rigidity

Keep coordinate basis and F6⊗F2 fixed, vary w1,w2,w3 independently within the diagonal phase ansatz, fixing the first coordinate in each. The 33 real variables have a joint real autocorrelation Jacobian of column rank 33; the given configuration is locally isolated in this model.

**Proof.** For a,b∈{0,1,2,3}, a<b, let q=w_b conj(w_a); differentiate the correlation at each nonzero shift t. The summand is i q(x+t)conj(q(x))[(θ_b(x+t)−θ_a(x+t))−(θ_b(x)−θ_a(x))], with θ0=0 and θ_a(0)=0. Scaling real and imaginary rows makes all entries integers; using rank over F1009 gives rank 33, hence rank 33 over Q. The inverse function theorem on 33 independent equations proves local uniqueness. This says nothing about non-diagonal motions (CHM-018).

## CHM-017. Cyclic and displayed low-dimensional phase locking

Let G=L×Z_m, q=f conj(g) a CAZAC, use representative y∈{0,…,m−1}, fφ(x,y)=f(x,y) exp(iφ y). For t=(s,k), 1≤k<m put A_{s,k}=Σ_{x,y<m−k}q(x+s,y+k)conj(q(x,y)). Splitting wraparound and non-wraparound terms gives
$$C_{f_\phi\overline g}(s,k)=e^{ik\phi}A_{s,k}(1-e^{-im\phi}),\qquad
E(\phi)={4\sin^2(m\phi/2)\over d^2}\sum_{s,k}|A_{s,k}|^2.$$
The unwrapped terms have factor e^{ikφ}, the wrapped e^{i(k−m)φ}; their original sums are opposites. The k=0 correlations stay zero. Consequently the entire circle is valid if all A vanish, otherwise e^{imφ}=1. The valid discrete twists are characters, not new unordered bases.

For the specified 12-dimensional w3, twisting only the Z2 coordinate gives E0=0, E1=E2=(1/2)sin²φ; hence simultaneous validity exactly φ∈πZ. With h(x,y)=w3(x,y)e^{i(αx+βy)}, the source expansion gives
$$E_0={\sin^2(3\alpha)\over36}(26+9\cos(2\beta)+5\sqrt3\sin(2\beta)),\qquad
E_1\ge {\sin^2\beta\over12}.$$
The positive bracket forces α∈(π/3)Z and then β∈πZ. The two-variable formula is from the earlier source, not independently symbolically rederived in this release. For h=w3 e^{i(αx+βy+γxy)}, put z=e^{iα}, c=e^{iγ}. For shift (1,0), the two necessary correlations are
$$z(-\zeta-c)+z^{-5}(\zeta+c^{-5}),\quad z[2-3\zeta+(-2+2\zeta)c]+z^{-5}[1+(\zeta-1)c^{-5}].$$
Elimination gives (c−1)Q(c)=0 for Q=−c⁵+2c⁴+2c³+2c²+2c+3ζ−1. A unit-circle root of Q must also satisfy c⁵conj(Q(1/conj(c)))=0; the gcd over Q(√3,i) is c+ζ. At c=−ζ the two coefficients of the second correlation have squared moduli 13 and 4, so no cancellation. Thus c=1, then z⁶=1, and the shift (0,1) requires sin β=0. Conversely these twists are characters and preserve all correlations. This is restricted to the displayed three-parameter family. The related arXiv source uses an ER-row deformation, a different continuous ansatz. Priority of the formulas is not asserted.

## CHM-018. Two explicit six-parameter families (known ER method)

In coordinate order j=2x+y, core A or B has U_a=D_{ζ^{e_a}}(F6⊗F2); the exponents e0=0 and e1 are common. The complete exact input is in verification/additional/check_recovered.py (A and B). Six disjoint common ER row pairs are (2,3), (1,6), (8,9), (4,10), (5,11), (0,7). For each pair q=(r,s), let P_q project onto (e_r−e_s)/√2. Then Q(t)=I+Σ_q(e^{it_q}−1)P_q. For every choice of the six parameters, the set consisting of the coordinate basis and Q(t)U_a for a=0,1,2,3 is five MUBs. The check verifies all pairwise autocorrelations and every common ER pair in both cores. The proof is CHM-012: disjoint orthogonal projections give a unitary; on any column each row pair is equal or opposite, so entrywise modulus is unchanged. Common left multiplication preserves mutual unbiasedness. This does not imply six inequivalent or essential parameters after quotienting by equivalences or local completeness. Existing one-parameter ER methods and the original five-MUB existence are prior art.
