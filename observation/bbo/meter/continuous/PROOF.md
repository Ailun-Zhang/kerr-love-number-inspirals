# Uniform calibration for a continuous signed strength

Take the fixed, signed lag density $\mu_{200}$ consisting of the 47 supplied real taps at $154,156,\ldots,246$ convolved with six normalized boxes on $[-.5,.5]$. Its support is $[151,249]$, its total variation is at most .09899971 and its center is $200M$. The physical family is $\mu=\gamma\mu_{200}$, $-1\le\gamma\le1$. The other continuous coordinate $0\le\lambda\le1$ multiplies the quadratic slow-sweep phase accumulated over the **total** lag of each repeat return. Keep the spin .8 and the dimensionless reference orbit fixed when computing these wave and phase perturbations.

Let $W$ denote the specified nonnegative measurement powers. Let $P$ subtract a separate weighted mean from each harmonic, $J_h=(n,k,m)$, $\delta(\gamma,\lambda)$ the three fundamental phase changes in the reference experiment, and
$$
 S_{ih}=\frac12 J_h\cdot
 [\delta_{\rm poly}(+1,1/2)_i-\delta_{\rm poly}(-1,1/2)_i].
$$
This is the actual meter template from the original two-sign calculation, kept fixed throughout. In the seven-line BBO RMS channel the result is
$$
 \Big\|\sqrt W\,P\,[J\delta(\gamma,\lambda)-\gamma S]\Big\|_2
 < .13012\,|\gamma|\qquad (\gamma\ne0).
$$
The expression vanishes at zero. Replacing the polynomial reference in $S$ by the registered solution raises the all-row bound to .130234 times $|\gamma|$. For the fixed-view experiment the latter bound is .154288 times $|\gamma|$. To carry the result to complex observations, absorb the seven phase means into free constants and use $|e^{ix}-e^{iy}|\le|x-y|$. With the direct radiation and a numerical reserve the respective all-row costs are less than **.148 and .171 times $|\gamma|$**, before multiplying by the gain. The actual smooth-wave cap reduces these to .132 and .156. The two grids are tested separately.

## 1. Return and rate powers

Write $u=\log(P_{\rm orbit}/P_f)$, $T=d(qt/M)/du$ and use the stored eccentric, inclined Kerr orbit. At each force quadrature node let $C$ be the three-component loss perturbation and $r=L C$ the induced semilatus velocity change divided by the reference semilatus velocity. The calibrated reciprocal forcing is $C/(1+r)$. All three loss components enter the common denominator. This defines the on-track response propagated through the linear homogeneous Kerr variational flow.

The retained polynomial in the loss is
$$
 C_0=\sum_{j=1}^{15}\gamma^j\sum_{k=0}^{7}\lambda^k C_{jk}.
$$
Each $j$-th return is a $j$-fold lag convolution. Thus it scales as $\gamma^j$, even when the Fourier integrand has the additional phase $\exp[-i\lambda\dot\omega\tau^2/2]$. The original real-frequency transfer, horizon phase and scattering conventions are unchanged. The seven powers beyond the constant use moments through order 14. The computation used 24 Gauss nodes for a unit box, then six convolutions, with per-return losses kept separate. The endpoint loss coefficients agree with the earlier positive and negative endpoint arrays within $2.3\times10^{-21}$ in absolute value.

For $|\gamma|\le1$, the absolute Taylor and geometric force tail at strength one is a bound $E_C|\gamma|$ for the whole family since every discarded term contains at least one power of $\gamma$. The sweep remainder uses the factor
$$
 \frac{(|\dot\omega|250^2/2)^8}{8!}
 \sum_{j=1}^{15}j^{16}V^jR_{\max}^{j-1},\qquad V=.10,
$$
multiplying the absolute per-mode envelope. The geometric tail uses $V(VR_{\max})^{15}/(1-VR_{\max})$. Set $r_0=L C_0$, $E_r=|L|E_C$, $m=\sum_{jk}|LC_{jk}|+E_r$ and $B=\sum_{jk}|C_{jk}|+E_C$. On either grid $m<3.128\times10^{-5}$. Use
$$
 F_0=C_0-C_0 r_0+C_0 r_0^2,\qquad
 \left|\frac C{1+r}-F_0\right|\le|\gamma|
 \left[\frac{E_C}{1-m}+B\left(\frac{E_r}{(1-m)^2}+
 \frac{m^3}{1-m}\right)\right].
$$
This follows from the reciprocal difference identity and geometric remainder, using $|C_0|\le|\gamma|B$. The propagated forcing polynomial has degrees at most 45 and 21. The error above includes all higher powers of the reciprocal in this model.

## 2. Registration to a common observed time

Let $Z_t,Z_\Phi$ be the perturbations of the scaled clock and three scaled phases in the retained dense spline. At epoch $U_i$ use the registered shift $s_i$ determined by
$$
 0=\int_{U_i}^{U_i+s_i}T(v)\,dv+Z_t(U_i+s_i).
$$
The actual phase at this fixed time is
$$
 \delta_i=q^{-1}\!\left[
 Z_\Phi(U_i+s_i)-\boldsymbol\Omega_i Z_t(U_i+s_i)
 +\int_{U_i}^{U_i+s_i}T(v)(\boldsymbol\Omega(v)-\boldsymbol\Omega_i)\,dv\right].
$$
The polynomial uses $s_i=0$. Bound the difference by a local derivative enclosure. If $D_i|\gamma|$ bounds $|Z_t(U_i)|$, the trial interval has radius $2D_i/|T_i|$. The calculation checks $T_{\min}>\sup |Z_t'|$ there and $a_i=D_i/(T_{\min}-\sup|Z_t'|)\le2D_i/|T_i|$. Hence a unique local root exists and $|s_i|\le a_i|\gamma|$. The retiming residual per component is bounded by
$$
 \frac{|\gamma|}{q}
 \left[a_i|Z_\Phi'(U_i)-\boldsymbol\Omega_iZ_t'(U_i)|_{\rm env}
 +\frac{a_i^2}{2}
 \left\{\sup|Z_\Phi''-\boldsymbol\Omega_i Z_t''|+
 T_{\max}\sup|\boldsymbol\Omega'|\right\}\right].
$$
Absolute first derivatives of the nonpolynomial remainder can also be used on the full interval. The envelopes sum coefficient magnitudes and include the propagated forcing error. Dense spline derivative bounds are taken from the control coefficients on the relevant supports. Arrays prop and section are the supplied per-fundamental bounds before multiplying by $|\gamma|$.

## 3. Strength division and convex hull

For nonzero $\gamma$, divide the unregistered phase polynomial by $\gamma$. The polynomial continuation at zero has degree $44$ in $\gamma$ and $21$ in $\lambda$. Subtract the fixed template, apply the constant-removing linear map $P$ and multiply by $\sqrt W$. Each of these operations commutes with the change to tensor Bernstein coefficients. In degree $n$, at coefficient index $i$, the monomial $x^k$ for $x=2u-1$ has coefficient
$$
 A^{(n)}_{ik}=\binom{n}{k}^{-1}
 \sum_{j=0}^k(-1)^{k-j}\binom{i}{j}\binom{n-i}{k-j}.
$$
For $x=u$, use $B^{(n)}_{ik}=\binom{i}{k}/\binom{n}{k}$. These follow by multiplying $k$ factors $2u-1$ or $u$ and elevating the degree with $1=u+(1-u)$. Every tensor basis value is nonnegative, and the values sum to one. Therefore the Euclidean norm everywhere is bounded by the largest norm of the control vectors. For the full polynomial that maximum occurs at the corner $\gamma=-1,\lambda=1$. This bound applies to all continuous strengths and sweep coefficients. The 13 registration samples are diagnostic checks.

The compact replay keeps $\gamma^1$ through $\gamma^8$ and $\lambda^0$ through $\lambda^7$. The supplied trunc array is the componentwise sum of absolute values of every removed coefficient. Multiplication by $|\gamma|$ bounds the compression error. Its weighted cost on either grid is less than $4.1\times10^{-10}|\gamma|$. The compact hull has degree $(7,7)$ after strength division. The exact polynomial endpoint reference is supplied separately. The phase_exact column also allows the reference itself to have the earlier two endpoint section and force errors. This extra allowance is unnecessary when using the actual stored template.

For an optional independent check, define the real weighted nuisance matrix $H$ with seven phase indicators, a common clock, the carrier grid difference and five first derivatives in $e,\cos\iota,\chi,\log M,\log q$. Let $v$ be the unit vector obtained by projecting $\sqrt W S$ orthogonally to the columns of $H$. The projected_phase_error column bounds the absolute scalar product of the phase residual with $v$, including the force, registration and compression radii, per unit strength. The main bound only removes seven constants. No projection argument is needed for the main claim.

## 4. Extra wave and applicability

For a real-axis repeat transfer with $|R|\le R_{\max}<1.00621$, every $j$-fold return carries magnitude at most $V^jR_{\max}^{j-1}|\gamma|^j$. Its total multiplier is at most $|\gamma|B(.1)$ with $B(v)=v/(1-R_{\max}v)$. For the actual smooth density the tighter factor per $|\gamma|$ is
$$
 \min\!\left\{B(V),\
 B(|\widehat\mu_{200}(p)|)+|\dot\omega|(200\cdot49+49^2/2)
 \frac{V(1+R_{\max}V)}{(1-R_{\max}V)^3}\right\}.
$$
Here $p=\omega-m/4$. This uses the chord bound on the quadratic phase after removing its value at total lag $200j$, followed by the sum of $j^2 V^jR_{\max}^{j-1}$. Multiply by the supplied root powers of the escaping wave and take the noise-weighted norm. The total_broad and total_smooth columns respectively use the unrestricted and the tighter multiplier. Both add .001 per unit strength as a numerical reserve. The direct radiation is allowed any orientation inside the cap.

These are finite, floating-point certificates under the given moment quadratures, carrier arrays, interpolated scattering data and exact registered section of the retained orbital model. Inputs are conditioned on the orbital background. Neither the off-track Kerr Hessian nor the response variation on a displaced orbit, higher post-adiabatic effects, geometry-dependent changes in the weights, nor a global harmonic tail are covered. The five tangent directions in the optional sampler change only the carrier phase. Their linearized dependence is distinct from a new physical orbit calculation.
