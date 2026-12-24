# CHM-011–013. Phase switching and projection motion

These are exact identities and conditional constructions from the October 31 Fourier-phase research notes; their originality is not asserted. They supply tools, not an arbitrary-order CHM existence breakthrough.

## CHM-011: common row-subset phase switching
Let $q_a=f\overline{g_a}$ be CAZAC on $G$ and $f_z(x)=f(x)z^{1_S(x)}$, $|z|=1$.
For each $a$ and nonzero displacement $t$ let
$$A_{a,t}=\sum_{x\notin S, x+t\in S}q_a(x+t)\overline{q_a(x)},\quad
B_{a,t}=\sum_{x\in S,x+t\notin S}q_a(x+t)\overline{q_a(x)}.$$
Then the modified periodic autocorrelation is $(z-1)(A_{a,t}-z^{-1}B_{a,t})$. Define $\sigma=\sum|A_{a,t}|^2=\sum|B_{a,t}|^2$ and $\tau=\sum A_{a,t}\overline{B_{a,t}}$. The total squared deviation of all cross-basis probabilities from $1/d$ is
$$E_S(z)=\frac{|z-1|^2}{d^2}(2\sigma-2\operatorname{Re}(z\tau)).$$
This follows by expanding the correlation formula and Parseval. If $\sigma=0$ the entire phase circle is admissible; if $|\tau|<\sigma$ only $z=1$ is; otherwise $\sigma>0$, $|\tau|=\sigma$, and the admissible phases are $1$ and $\overline\tau/\sigma$ (possibly equal). The conjugation here follows from the stated convention for $\tau$.

## CHM-012: projection motion
Let $P=P^*=P^2$, $V$ and $R_a$ be unitary bases with $V$ unbiased to all $R_a$. Define
$$V_\theta=(I-P+e^{i\theta}P)V,\quad M_a=R_a^*V,\quad K_a=R_a^*PV.$$
For every entry define $A=2\operatorname{Re}(K\overline M)-2|K|^2$ and $B=-2\operatorname{Im}(K\overline M)$. The probability change is
$$|M+(e^{i\theta}-1)K|^2-|M|^2=A(\cos\theta-1)+B\sin\theta.$$
Stacking the real coefficients across all entries gives a $2\times2$ Gram matrix $G_P$; the total squared error is $v^TG_Pv$ with $v=(\cos\theta-1,\sin\theta)^T$. A rank-zero Gram matrix allows every phase, rank two allows only the original phase, rank one allows at most two. If maintaining unbiasedness to the coordinate basis, include it in the references. This follows immediately from the circle–kernel intersection.

If a set of $m$ disjoint row pairs in several normalized Hadamard bases has the common property that every column has equal or opposite entries on each pair, define $P_q$ as the projection onto $(e_{r_q}-e_{s_q})/\sqrt2$. The operator $Q(t)=I+\sum_q(e^{it_q}-1)P_q$ is unitary and preserves entrywise modulus in every core basis, since it multiplies only the opposite-entry direction by a phase. Hence common left multiplication preserves their mutual unbiasedness and unbiasedness to the coordinate basis. The original dimension-12 notes report six row pairs of this type in specified core matrices; the general conditional construction does not assert six essential independent parameters or classification of all deformations.

## CHM-013: common-parameter criterion for paired blocks
In dimension $d=2m$ with disjoint pairs as above, a unit vector $z$ is unbiased to $Q(t)^*I$ iff every pair satisfies
$$|z_r|^2+|z_s|^2=2/d,\quad \Delta\cos t_q-2J\sin t_q=0,$$
where $\Delta=|z_r|^2-|z_s|^2$, $J=\operatorname{Im}(z_r\overline{z_s})$.
Indeed, ignoring the block common phase, the entries of $Q(t)z$ on a pair are given by the matrix with diagonal $\cos(t_q/2)$ and off-diagonal $-i\sin(t_q/2)$. Their probability sum stays constant and the difference is the equation above. For several vectors satisfying the mass condition, a common value $t_q$ exists exactly when the real matrix with rows $(\Delta,-2J)$ has rank at most 1. All pairs can be chosen independently. If the vectors already form a complete orthonormal basis and are unbiased to the fixed core bases, this is also a full added-basis criterion. No such full additional basis is asserted.
