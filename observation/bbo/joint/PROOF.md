# Uniform moment and lift bounds

## Two independent signed weights

Let $\mu=\alpha\mu_{200}+\beta\mu_{238}$ with $|\alpha|+|\beta|\le1$. Each basis density is the recorded real 47-tap list convolved with six normalized unit boxes on $[-.5,.5]$. Their supports are $[151,249]$ and $[189,287]$ in units of $M$. Total variation is at most .09992. At spin .8 the reference static complex amplitudes agree to $10^{-13}$ in the supplied coefficients. For $\zeta=\alpha\zeta_{200}+\beta\zeta_{238}$ the static ratio is $(1-|\zeta|^2)/|1+\zeta|^2$. It depends on $\alpha+\beta$ up to the tabulated rounding.

The two fitted templates are $S_j=(\delta_{j,+,0}-\delta_{j,-,0}+\delta_{j,+,1}-\delta_{j,-,1})/4$, using the registered pure-profile orbital phases at the two sweep endpoints. Both signs and all strengths of both profiles remain free. The target is their signed sum.

## Mixed moment basis and rate denominator

For each return order $j$, use $m_{ji}=\binom ji\alpha^i\beta^{j-i}$ for $0\le i\le j$. The corresponding lag convolution contains $i$ copies of $\mu_{200}$ and $j-i$ copies of $\mu_{238}$. Its physical-axis factor is $\exp(ip\tau-i\lambda\dot\omega\tau^2/2)$, with $p=\omega-m/4$ and total lag $\tau$. The loss polynomial $C_0=\sum_{j=1}^{15}\sum_{i=0}^j\sum_{k=0}^7 m_{ji}\lambda^k C_{jik}$ is a vector of three losses. It keeps mixed terms through 15 returns and the sweep expansion through degree seven. Moments of the 24-node box quadrature and the real tap polynomials were multiplied before collecting the coefficients.

Since $\sum_i|m_{ji}|\le1$, a componentwise bound at each $j,k$ is the largest absolute coefficient over $i$. Use $r_0=LC_0$, where the saved row $L$ converts the three losses to a fractional change in the semilatus speed. The force error $E$ combines the per-mode sweep bound with envelope factor
$$
 (|\dot\omega|287^2/2)^8 \sum_{j=1}^{15} j^{16} V^j R^{j-1}/8!
$$
and all higher wave returns with factor $V(VR)^{15}/(1-VR)$. Here $V=.10$, $R<1.00621$. Write $A_{jk}=\max_i|C_{jik}|$, $B_{jk}=\max_i|LC_{jik}|$, $E_r=|L|E$, $M=\sum B_{jk}+E_r<3.129\times10^{-5}$ and $H=\sum A_{jk}+E$. The exact on-track rate increment is evaluated in the old linear orbital propagator with the force divided by $1+r$. The deviation from $C_0-C_0r_0+C_0r_0^2$ is bounded by
$$
 E/(1-M)+H\{E_r/(1-M)^2+M^3/(1-M)\}.
$$
This follows by taking the difference of the two reciprocals and then using the geometric remainder.

In products the coefficient for $i,l$ at degrees $j,p$ has normalized weight
$\binom ji\binom pl/\binom{j+p}{i+l}$. At fixed $i+l$ these weights sum to one by Vandermonde's identity. Thus the absolute envelopes of the quadratic and cubic terms are bounded by the ordinary two-coordinate convolutions $A*B$ and $A*B*B$. Retain the polynomial up to total strength degree 8 and sweep degree 7. Sum every omitted envelope entry in $A+A*B+A*B*B$ as a positive remainder. The propagated arrays loss and trunc give the two respective fundamental-phase error radii.

The observer-time registration solves $\int_{U_i}^{U_i+s}T(v)\,dv+Z_t(U_i+s)=0$, $T=d(qt/M)/d\log P$, on the stored dense trajectory. For $D_i$ bounding $|Z_t(U_i)|$, check $\inf|T|>\sup|Z_t'|$ and $a_i=D_i/(\inf|T|-\sup|Z_t'|)\le2D_i/|T_i|$ on the latter trial radius. Then $|s|\le a_i$. The phase section error obeys
$$
 q^{-1}\left[a_i|Z_\Phi'(U_i)-\Omega_i Z_t'(U_i)|_{\rm env}
 +\tfrac12a_i^2\left(\sup|Z_\Phi''-\Omega_iZ_t''|+\sup|T|\sup|\Omega'|\right)\right].
$$
The calculation uses spline control bounds, signed polynomial derivatives before taking absolute values, and first derivative bounds for the force remainder. The resulting per-component radii are stored in section. The up-to-degree-8 polynomial in pol uses the original linear time section. The 52 registered spot checks per grid evaluate the full mixed force through degree 15 and solve the reciprocal and shifted section directly.

## Convex hull and the two relevant errors

Split the diamond into four triangles by $\alpha=s u,\beta=t v$, $s,t=\pm1$, $u,v\ge0,\ u+v\le1$. In triangular Bernstein degree $N=8$, at indices $a,b\ge0,\ a+b\le N$, the coefficient of $m_{ji}$ is
$$
 s^i t^{j-i}\frac{\binom ai\binom b{j-i}}{\binom Nj}.
$$
This is obtained by multiplying by $(u+v+1-u-v)^{N-j}$. For $\lambda^k$ at ordinary Bernstein index $l$ use $\binom lk/\binom7k$. The tensor basis is nonnegative and sums to one. For any fixed linear map, the norm of the image is bounded by the largest norm among the mapped controls. Both linear templates are subtracted exactly at the Bernstein control coordinates $s a/N,t b/N$.

Let $a_i=\sqrt{W_i}$, $E_i=|J_i|\cdot(\mathrm{loss}+\mathrm{trunc}+\mathrm{section})_i$, and $r_{i,p}$ be the phase-residual controls above. Use a real unit contrast $v_i$, orthogonal after amplitude weighting to the 11 constant phase indicators, a common clock, the interpolation difference, five intrinsic phase derivatives and $S_{200}-S_{238}$. Its response to either template is the same $d>0$. The ideal scalar is $d(\alpha+\beta)$. The two errors required for a valid estimator are bounded by
$$
 B_{\rm score}=\max_p\left|\sum_i v_i a_i r_{i,p}\right|+\sum_i |v_i|a_i E_i,\qquad
 B_{ij}=\max_p|r_{i,p}-r_{j,p}|+E_i+E_j .
$$
Adjacent indices $i,j$ are consecutive *retained* times on a common harmonic. These two bounds differ substantially from the norm of the full residual. At $\alpha=-.5,\beta=.5,\lambda=1$, for example, the static amplitude cancels. The registered waveform still gives a raw weighted phase norm of 33.435, with only .00337 in the target direction.

For a complex mean perturbation of norm at most $bG$ and optional row radii $G L_i$, the maximal angular costs per row are
$$
 \eta_i=\arcsin((b+L_i)/a_i),\qquad
 d_i=\arcsin(h/[G_{\min}(a_i-b-L_i)]) .
$$
With independent real and imaginary unit Gaussian noise, angular noise stays inside the $d_i$ cones except with probability at most $2N_{\rm rows}\Phi(-h)$. The receiver subtracts half of the other-grid carrier difference $D$. For successful lifting require
$$
 50|\Delta F|+\tfrac12|\Delta D|+10\sum_{k=1}^5|\Delta X_k|
 +\max_j|\Delta S_j|+B_{ij}+\eta_i+d_i+\eta_j+d_j<\pi .
$$
Every weighted derivative in $X$ is given per ppm before amplitude multiplication. The additional lift_joint check uses the full phase controls before subtracting templates. The deterministic box-plus-ball bias in the angular score is at most
$$
 \sum_i |v_i| f_i(0)+
 \Big[\sum_i v_i^2(f_i(b)-f_i(0))^2\Big]^{1/2},
 \quad f_i(x)=a_i\arcsin((x+L_i)/a_i).
$$
Use convexity between zero and $b$, then Cauchy–Schwarz on the global displacement ball. Add this bias to $B_{\rm score}$. When $L_i=0$, the simpler maximum $\max_i a_i\arcsin(b/a_i)$ also suffices.

## Direct radiation and verification limits

Each mixed return sector is supported within $49j$ of $200i+238(j-i)$. Factor out the quadratic phase at this center. Its remaining deviation from one is at most $|\dot\omega|j^2(238\cdot49+49^2/2)$. For $\eta=\max(|\widehat\mu_{200}|,|\widehat\mu_{238}|)$, let $B(x)=x/(1-Rx)$, and $V$ be the larger total tap variation. The direct multiplier is bounded by
$$
 \min\{B(V),B(\eta)+|\dot\omega|(238\cdot49+49^2/2)V(1+RV)/(1-RV)^3\}.
$$
The binomial absolute weights at each order sum to at most one. Multiply the cap by the supplied RMS escaping-source root powers per row. The selected norm is debited only once inside the additional complex budget. Leakage from other radiation requires a separate bound in channels with line mixing.

These are deterministic envelopes for the specified finite quadratures, verified in double precision. There is no directed-rounding guarantee or bound for a displaced physical trajectory away from the linear homogeneous orbital evolution. The direct-wave inequality is limited to the retained scattering coefficients. The separate five phase derivatives are tangents of the carrier. Their inclusion does not control physical changes of the response law with intrinsic source parameters.
