# Recovered phase-completion tools (CHM-019–023)

These are exact structural identities and restricted statements from the older notes. Classical linear algebra, Smith normal form and Bessel's inequality are not claimed as new mathematics.

## CHM-019. Three-point product kernel / odd cycles / integer phase lattice

Let the support be a coset of an order-three subgroup, x_j=x0+jt for j mod 3. For reference Fourier phases f_a, set M_{a,j}=conj(f_a(x_{j+1}))f_a(x_j), and w_j=z_{x_{j+1}}conj(z_{x_j}). Unbiasedness of the unit vector z to all references is exactly Mw=0 (the other shift is the conjugate; all other nontrivial differences vanish). If rank M=2 with nonzero kernel generator κ having no zero component, there are exactly three complete-support rays. In fact w=λκ, and probabilities p_j=|λ||κ_j κ_{j−1}/κ_{j+1}|. Normalization fixes |λ|; w0w1w2 must be positive real, fixing three arguments of λ. Starting with z_{x0}=√p0, recover z_{x_{j+1}}=λκ_j/conj(z_{x_j}); closure follows from the product constraint. The three rays are character translates, their Gram eigenvalues are 3p_j, and they are orthogonal iff |κ0|=|κ1|=|κ2|. Rank 3 or a one-dimensional kernel with a zero coordinate gives no full-support solution. Rank 1 is not classified.

For a general odd cyclic subgroup, order k, the same one-dimensional product kernel for the generating direction determines p_j proportional to b_j=Π_{r=0}^{k−1}|κ_{j+r}|^{(−1)^r}; direct multiplication gives b_j b_{j+1}=|κ_j|². Choose the k phases of λ with product positive and reconstruct cyclically as above. For k≥5, these are only candidates pending all other shift equations. On a general Cayley graph, the ratio of two solutions satisfies R_{x+t}conj(R_x)=c_t. Log-moduli alternate along edges; a non-bipartite connected graph forces constant modulus; phase differences define a character modulo an overall phase. Bipartite graphs permit reciprocal amplitude factors, subject to all remaining equations. A unique ordered difference excludes a complete support immediately.

For partial ratio constraints, moduli give real linear equations with row e_x+e_y−e_u−e_v, phase angles mod 1 give integer rows e_x−e_y−e_u+e_v. The local projective dimension upper bound is 2|S|−2−rank Aamp−rank Aph. For integer P, Pθ=b mod 1 iff hᵀb∈Z for all h in the full integral left kernel; Smith form UPV=diag(d1,…,dr,0) proves this and gives Πd_i tori of dimension n−r. A merely rational kernel basis need not span the integral lattice (e.g. P=(2,1,1)ᵀ, b=(0,0,1/2)ᵀ). Remaining autocorrelations still must be tested.

## CHM-020. Amplitude bound, support locking and exact paired-block error

Use CHM-013 notation and Q(t). A unit vector unbiased to Q(t)*I has M_q=2/d and Δ_q cos(t_q)−2J_q sin(t_q)=0. Since Δ²+4J²+4Re(z_r conj(z_s))²=M², (Δ,2J) is parallel to (sin t,cos t), with norm at most M. Therefore
$$\min(|z_r|^2,|z_s|^2)\ge(1-|\sin t_q|)/d.$$
A zero coordinate forces cos t_q=0 and mate probability 2/d. Thus |supp z|≥d−#{q:cos t_q=0}; if no parameter is locked, every added vector has full support. Any stronger bound using the historical ≤8 support classification remains conditional (see pending inventory).

For a collection j of candidate vectors, let R_q have rows (Δ_qj,−2J_qj) and G_q=R_qᵀR_q. The minimum sum D of squared output-probability errors from 1/d over common independent t_q is
$$\min D={1\over2}\sum_{q,j}(M_{qj}-2/d)^2+{1\over2}\sum_q\lambda_{\min}(G_q).$$
Indeed for each pair the two probabilities sum to M and their difference is row R_q dotted with (cos t,sin t). The squared errors split into the squared sum error and squared difference, each with factor 1/2. Rayleigh minimization gives the formula, and Cauchy–Binet gives det G_q=4Σ_{j<ℓ}(Δ_qj J_qℓ−Δ_qℓ J_qj)². No actual additional complete basis is asserted.

## CHM-021. Saturation and probability support feasibility

For orthogonal unit vectors of d=2m, each with pair mass 1/m, if coordinate r is the only nonzero of its pair in N_r vectors then N_r≤m by Bessel; equality forces all other vectors to vanish at r.

For k≤2m prescribed supports each hitting every pair, let a,b,c count first-only, second-only, both for a given pair. A nonnegative probability matrix with exactly these supports, pair masses 1/m and row sums≤1 exists iff a,b≤m and, if c>0, a,b<m. Necessity follows from the strictly positive mass of double columns. Sufficiency: assign 1/m to singleton entries and for double columns split mass in ratio (m−a):(m−b); c≤2m−a−b ensures the row capacities. Do this independently for each pair. If k=2m all row sums become 1. This is a probability statement, not a phase realization of an orthogonal basis.

## CHM-022. Complete-basis extension polynomial system

For either 12-dimensional core A or B in CHM-018 write H_a=√12 U_a. There exists some parameter t extending that five-MUB family by a sixth basis iff a complex 12×12 matrix K=X+iY satisfies
$$K^*K=12I,\quad |(H_a^*K)_{\ell j}|^2=12,\quad |K_{r_q j}|^2+|K_{s_q j}|^2=2,\quad \Delta_{qj}J_{qk}-\Delta_{qk}J_{qj}=0$$
for all relevant a,ℓ,j,q,j<k, with Δ,J defined using K rather than normalized columns. There are 288 real variables; 144 real orthogonality constraints (12 diagonal, 66 complex off-diagonal), 576 unbiasedness equations, 72 mass equations, and 396 minors, total 1188 natural scalar equations, degree≤4. All coefficients lie in Q(√3), and real solutions form a compact set by the mass constraints. Proof: after common left multiplication by Q(t)*, the existing four core bases are fixed; the coordinate basis becomes Q(t)*I. Unitarity and unbiasedness give the first two equations with W=K/√12. CHM-013 gives the mass and rank≤1 conditions, equivalently the minors; a unit real kernel vector in each two-column matrix determines common t. The reverse steps recover the sixth basis. No solution or impossibility is asserted.

## CHM-023. Conditional 81-dimensional moment restrictions

Use CHM-009 with V=F3², ω=e^{2πi/3}. Additional assumption: normalized partial transform H_y(u)/3=s(y)ω^{r_y(u)} where s(y)∈{±1} is independent of u, and r_y is quadratic if coefficient comparisons are made. For a fixed twist a put R_y(u)=r_y(u+M_aπ(y)), q_{y,t}=R_{y+t}−R_y, η_t=s(y+t)s(y). The twisted CAZAC condition requires Σ_y η_t ω^{q_{y,t}(u)}=0. For t≠0, the signed second moment over F3 equals 0 if all η_t=+1, and equals 1 otherwise. Proof: P_j−N_j constant for j=0,1,2 from the cyclotomic polynomial; the number N of negative signs is even, since the product of η_t on each three-cycle is +1. Also 9−2N=3(P_j−N_j), hence N is divisible by 3. Thus N=0 or 6. In the first case P_j=3; in the second N_j=P_j+1, giving the two stated moments.

For q=aX²+bXY+cY²+dX+eY+f, the coefficients of q² as a function on F3² in basis 1,X,Y,X²,XY,Y²,X²Y,XY²,X²Y² are f²,2d(a+f),2e(c+f),a²+d²+2af,2b(a+c+f)+2de,c²+e²+2cf,2ae+2bd,2cd+2be,b²+2ac. Weight by η_t and sum: the constant equals the specified moment, the other eight coefficients vanish. At most 72 scalar necessary equations per twist; no claim of independence.

If s(x,z)=−1 iff x=0, the three vertical fiber energies E_x=Σ_z(R_(x,z+1)−R_(x,z))² are simultaneously 0 or 2, since each is 0 or 2 and their sum is 0 in F3. Horizontal displacement gives Σ_z (R_(0,z)−R_(1,z))(R_(0,z)−R_(2,z))=1 by expansion of the signed second moment. The coefficient of X²Y² furthermore imposes Σ_y η_t Q(K_(y+t)−K_y)=0, where K_y=(A_y,B_y,C_y) are quadratic coefficients and Q(A,B,C)=B²+2AC. These are necessary conditions only; expanding Q under its half-polarization β gives the source's cyclic curvature correlations.

A crucial counterexample to silently imposing the sign hypothesis: local h(X,Y)=s(X)ω^{XY}, with s(0)=−1 and other s=+1, is CAZAC; its normalized Fourier transform is s(v)ω^{−uv}, whose sign depends on frequency v. Therefore CHM-023 does not prove impossibility for arbitrary sixth-root slices or general dimension-81 completion.
