# CHM-008. Finite phase library

For $G=\mathbb Z_6\times\mathbb Z_2$, $\omega=e^{2\pi i/3}$ set
$$f_{\epsilon,c}(x,y)=(-1)^{\epsilon(x\bmod2)y}\omega^{\sum_{j=1}^4 c_j1_{S_j}(x,y)},$$
where $\epsilon\in\mathbb F_2$, $c\in\mathbb F_3^4$, and
$S_1=\{(0,1),(3,0)\}$, $S_2=\{(2,0),(5,0)\}$,
$S_3=\{(2,1),(5,1)\}$, $S_4=\{(4,0),(4,1)\}$.
The 162 functions define distinct bases up to overall phase and character shift (the verifier checks this). Direct integer autocorrelations verify the graph rule in source coordinates $w=L_1c$, where $L_1c=(c_2,c_3+c_4,c_1+c_3,c_1+c_2+c_4)$:
$$\Sigma=(\{0\}\times(E\cup T_-))\cup(\{1\}\times T),$$
$E=\{\pm e_i\}$, $T=\{\pm1\}^4$, $T_-=\{t\in T:\prod t_i=-1\}$.
In one layer the connections $E\cup T_-$ transform to $T$ under the invertible matrix
$$\begin{pmatrix}1&1&-1&-1\\1&-1&1&-1\\-1&1&1&-1\\-1&-1&-1&-1\end{pmatrix}.$$
Any triangle within a layer is an affine line: after translation and transformation, $u,v,v-u\in T$ force $v=-u$ coordinatewise. Such a triangle cannot have a common neighbor in the other layer. No layer contains four mutually adjacent points. A four-clique must therefore have two points per layer. Translate its zero-layer edge to $(0,a)$; if $a\in T_-$ its common other-layer neighbor is unique. If $a=e_i$, the common other-layer neighbors have coordinate $i=-1$ and all others $\pm1$, forming a 3-cube. Two such points are adjacent exactly when they differ in one of the remaining coordinates. Each four-clique has the unique parametrization
$$\{(0,x),(0,x+e_i),(1,x-e_i+e_j+se_k+te_l),(1,x-e_i-e_j+se_k+te_l)\}$$
with $i\ne j$, $k<l$ the remaining indices, $s,t=\pm1$. Thus $3^4\cdot4\cdot3\cdot2^2=3888$ four-cliques, none larger. See verifier for all exact pair correlations, vertex degree and clique count.
