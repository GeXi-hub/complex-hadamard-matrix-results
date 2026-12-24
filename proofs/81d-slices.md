# CHM-009 and CHM-010. Dimension 81 and nine-point slices

Let $V=\mathbb F_3^2$, $M_a=\left(\begin{smallmatrix}a_1&2a_2\\a_2&a_1\end{smallmatrix}\right)$,
$\pi(y_1,y_2)=(y_1+y_2^2,y_2)$, $\omega=e^{2\pi i/3}$. Define $w_a(x,y)=\omega^{x\cdot M_a\pi(y)}$ for $a\in V$. The nine phase Fourier bases are pairwise unbiased: if $a\ne b$, summing the Fourier coefficient of $w_a\overline{w_b}$ over $x$ leaves just one $y$ because $M_a-M_b$ is invertible and $\pi$ bijective, giving modulus 9.

For a unimodular $h(x,y)$ put $H_y(u)=\sum_x h(x,y)\omega^{-u\cdot x}$ and
$$G_{a,u}(y)=H_y(u+M_a\pi(y))/3.$$
Then $B_h$ is unbiased to all nine bases iff (i) each $h(\cdot,y)$ is CAZAC on $V$, and (ii) each $G_{a,u}$ is CAZAC on $V$.

**Proof.** At displacement $(t,0)$, $t\ne0$, all autocorrelations of $h\overline{w_a}$ give
$$\sum_y C_{h(\cdot,y)}(t)\omega^{-t\cdot M_a\pi(y)}=0.$$
As $a$ varies, $M_a^Tt$ ranges over $V$ exactly once; Fourier inversion, after the coordinate bijection $\pi$, gives individual zero autocorrelations. This proves (i), and $|H_y(u)|=3$. The full Fourier sum equals $3\sum_yG_{a,u}(y)\omega^{-v\cdot y}$. It has modulus 9 at all $(u,v)$ precisely when the nine-point Fourier sums of all the unit-modulus $G_{a,u}$ have modulus 3. This proves both directions.

Local count: express each sixth root as $\zeta^k$, $\zeta^2=\zeta-1$. Normalize $h(0)=1$, enumerate all $6^8$ phase functions, check one representative of each opposite nonzero displacement pair using exact integer coordinates. The valid count is 2754; 162 of those use only even exponents. Restoring 6 and 3 overall phases yields 16524 and 486, respectively. The sign support of $h=s\omega^r$ is empty, full, an affine line, or a line complement; counts are 486 each for empty/full and 648 per one of the 24 line/complement masks. The C++ verifier computes these counts independently in integer arithmetic.

Crucial boundary: individual local slice choices cannot in general be glued into a valid 81-dimensional function. No general completion, global classification or impossibility is claimed.
