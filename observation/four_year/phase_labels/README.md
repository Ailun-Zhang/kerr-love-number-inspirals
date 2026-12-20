# Local orbit-label extension of short_return

This calculation uses the adjacent [short-return tables](../short_return). Python 3.12 and NumPy suffice for the first three commands. The fourth also uses the pinned Numba version. An explicit path to the [short-return calculation](../short_return) can be passed via --base.

~~~text
python -B risk.py
python -B mass_check.py
python -B local_check.py
python -B local_check.py --full
~~~

The first command uses an 80-digit Poisson mixture for both noncentral chi-square tails. The second checks a physical correlated-mass subfamily. The third reconstructs the phase basis, verifies all 64 vertices and covers all 400 lag panels and their discarded children. The last rebuilds all 694,948 alternative contrasts in the compressed base data. Run with assertions enabled. No web or account access is needed.

## Prescribed experiment

Use the calibrated LISA + Taiji-p + TianQin resolved harmonic records of the [short-return calculation](../short_return). All eight harmonic origins are free, the common clock phase has a 50 M range on either side, the multiplicative gain can be anywhere in [.95,1.05], and the opposite-grid carrier fraction is in [0,1]. Each hypothesis has its own values. The response family includes the same first-order and on-track reciprocal plus fixed-time correction phase envelopes, and the same deterministic amplitude and clock budgets. The short kernel is real, signed, of total variation ≤.1 and contained in [d−.25,d+.25] for some d in [150,250] in primary mass units. The base kit's broader .5 M correction envelopes are used without shrinking them.

Allow independent phase-label perturbations of absolute size ≤2.5e−7 in ln M, ln q, spin, terminal eccentricity and terminal inclination cosine. The new phase added to each harmonic is the exact exponential argument formed from the archived five derivatives and the five offsets. It is a local tangent family in the phase, not a claim to have re-solved the geodesic, self-force, emission, angular mixing or return forcing for generic changed parameters. Static spin evaluation is guarded separately. No intrinsic columns are fitted to linearized strain data.

## Proof outline

Subtract half the known grid discrepancy and center every harmonic. Form six columns, the half grid discrepancy and the five allowed half-width times derivative vectors. Multiply rows by the square root of their power. First decompose along the common centered clock, then use two left singular vectors of the remaining matrix. These are phase coordinates before exponentiation. The omitted weighted norm is a convex function of six bounded labels, so its maximum is attained at a vertex. Overall sign symmetry reduces 64 evaluations to 32. The check independently uses all 64. Half ranges are <53.564 clock units and <59.314, <7.126 in the whitened shape coordinates. The omitted norm is <.852.

The terminal spin can affect the static target while the phase derivatives are varied. On the larger interval .8 ± 1e−6 the derivative magnitudes of the static frequency, geometric angle and phase of H are bounded by 1.05, 5 and 8, respectively. Lags at most 251 and total variation .1 imply a complex static uncertainty below .00003. Static exclusions use this expanded disk and the signed-mass bounds of the base case. Relative nuisance boxes cover twice every half-range.

The trial grid is 1103 by 93 by 12. In the weighted phase norm, its three errors and the omitted direction are mutually orthogonal. At the nearest Kerr trial their combined norm is at most
$$
 \left[(53.564\,13.35/1102)^2+(59.314/92)^2+(7.126/11)^2+.852^2\right]^{1/2}+10^{-5}.
$$
The exponential is 1-Lipschitz on the real axis. Apply the inherited .031 amplitude/clock budget and .0001 numerical leakage guard. The resulting Kerr score shift is ≤1.52. At every trial some score for an outside alternative has shift ≥.95(15.348−.187−.18−.031−.001−.852)>13.38. With the single threshold 8.70 this gives error <.048068 and uniform Kerr success >.98945, using 1,230,948 trial points under alternatives and at most 350,000 filters under Kerr. An additional .10 units per hypothesis with threshold 8.61 gives >.97362 success. This is a finite statistical existence result. A brute-force survey of the score-template product is expensive.

## A genuine mass variation inside the model tolerance

For $1\le s\le1+2.5\,10^{-7}$, take $M'=M/s,\ q'=q/s,\ \mu'=\mu/s^2$. This keeps $M/q$ and the observed dimensionless trajectory fixed. Equal effective phase labels $-(s-1)$ in the two logarithmic columns reproduce the exact change $(s-1)\Phi$ of the nominal carrier, because the sum of those two columns is $-\Phi$. These effective labels serve as coordinates, not an approximation error in the true logarithms.

For the fixed-geodesic input, the dimensionless frequency derivative is proportional to q, and the observable phase division is by q. The corrected and linear return laws consequently transform as $s\delta(\lambda/s)$. The one-sided choice ensures $\lambda/s\in[0,1]$. The calibrated angular and time cells are unchanged. The absolute norm of the unwrapped return is below 34,923 from the retained tables, the linear error and twice the largest radius covering the correction and zero. The scale error is below .008731. The antenna, Doppler and explicit normalization bound at 5e−6 is convex in its radius and zero at zero, hence the smaller bound costs at most one twentieth as much. The table mass_weights.json supplies the initial 5e−6 bounds. The common clock and grid terms are also charged. The resulting changes are <.002 under Kerr and <.011 under alternatives, small enough for the quoted rounded shifts. This physical inclusion fixes the other intrinsic labels at their nominal values and retains the base direct-wave allowance.
