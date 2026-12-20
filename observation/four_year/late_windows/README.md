# Fixed late-window counterexamples | Offline replay

This is a reduced verification of ten specified two-ray alternatives. The five durations are 1, 3, 7, 14 and 30 days counted backwards from the **model endpoint**, at a semilatus rectum 1.3 times the geodesic separatrix. They are not durations to plunge. No fit, noise sample, search or re-optimization is used. Each alternative uses one clock and one linked triple of initial orbital phases throughout its entire window.

## Reproduce

Run the following command here with NumPy and SciPy. The replay requires no network connection or project checkout.

~~~sh
python -B check.py
~~~

The supplied results were tested with Python 3.12.13, NumPy 2.4.6 and SciPy 1.17.1. The script checks the local SHA-256 manifest, reconstructs the two orbital-rate prescriptions on both grids, performs the observer-time inversion, recomputes the coherent direct-wave envelopes, tests the seasonal and clipped time weights, and verifies the two upper bounds for all 80 rows. The supplementary [Wolfram input](crosscheck.wl) and [output](wolfram.txt) independently check selected static and Gaussian strip calculations. Wolfram is not required to run the Python replay.

## Main result

The orbit uses detector-frame masses $10^6+30M_\odot$, spin 0.8, reference distance 1 Gpc, endpoint eccentricity .07 and inclination 15 degrees. LISA and Taiji-p observe simultaneously with the active seasons of TianQin. SNR denotes the norm of the entire unperturbed measured signal. The exact reference SNRs over four years are 355.35022 and 355.35307 for the two grids.

The table below uses the clipped exposure convention and the full quadratic flight-phase coefficient $\lambda=1$. Each entry is a conservative upper bound, rounded up across the two grids. The event is reporting a 95% confidence interval entirely inside $[.95,1.05]$ under Kerr. The interval procedure must cover both specified alternatives at 95% or better.

| Last days | Nominal SNR, reference | Ray-aware upper | TV-only upper | Ray-aware upper at full SNR | TV-only upper at full SNR |
|---:|---:|---:|---:|---:|---:|
|1|37.620|.051066|.057569|.061080|.161871|
|3|56.209|.053143|.062381|.150490|.346775|
|7|89.746|.074377|.092012|.904748|.964078|
|14|124.463|.172751|.218159|.995708|.998691|
|30|177.225|.916822|.938763|1|1|

At nominal amplitude the specified alternatives suffice to rule out a 50% chance through a 14-day late-only window. Even if all signals and deterministic errors are scaled by the same factor to restore the four-year SNR, the three-day example still rules out that chance. The seven-day full-SNR upper bound is too high to settle that question. No positive claim follows from a weak upper bound. At fixed amplitude, shorter windows are less informative than the nested 14-day window in this independent-noise experiment. That nesting argument cannot be applied after renormalizing each window independently.

- [clipped.csv](clipped.csv) uses exact fractions of the boundary epoch cells.
- [comparison.csv](comparison.csv) preserves the original selection of whole epochs by their center times.
- [inputs.json](inputs.json) stores the exact specified coefficient and phase values. The input format for each pair member is (left weight, right weight, clock, radial phase, polar phase, azimuthal phase). Each ray delay is the given center minus or plus $0.5M$. The physical hypothesis bounds the center, so the later ray for the last 30 days may lie above $250M$.
- The reference and dense grids use different orbit resolutions. The two orbit quadrature counts are $384\times4$ and $641\times6$. The observed harmonic counts are 2051 and 2120. The original time grid has 501 nonuniform epochs, including the common resonance exclusions. The archive holds the relevant 146 trailing epochs plus the immediately preceding boundary coordinate, and enough force data for the whole orbit.
- lam is 0 for frozen frequency or 1 for the full quadratic flight phase. The same parameters are used in both. odd_first and even_first precede the orbital reciprocal and nonlinear relabeling. The main columns odd, even, ray_strip and cap_strip include them. ray_upper and cap_upper additionally use the smaller of the strip and the numerical two-mean dual bound. The latter is skipped for odd distances of six or larger. The table above uses only the strip columns.

## Time and signal conventions

For decreasing days $d_i$, place the edges $e_i$ at the neighboring midpoints, with final edge zero. For a last-$D$-day cut, the fraction of epoch $i$ is
$$
 f_i=\max\{0,\min[1,(D-e_{i+1})/(e_i-e_{i+1})]\}.
$$
The same fraction multiplies signal power and the direct-wave power envelope. The outer cells of this sky and calendar are wholly inside TianQin's active season. The verifier checks this by integrating the seasonal window. Thus weighting the three missions independently gives the same fraction. The resonance cuts remain in place. The 14-day boundary slot itself has zero signal weight, so the two 14-day tables agree.

Use $u=\log(P/P_f)$, where $P$ is the semilatus rectum, and $\tau=q t/M$. At each orbital quadrature point the supplied source is the signed change of the three losses of energy, axial angular momentum and Carter constant, summed through 15 returns. For order $j$, a pair of weights $a,b$ and central delay $c$ contributes the flight sum
$$
 L_j=\sum_{\ell=0}^j {j\choose\ell}a^{j-\ell}b^\ell
 \exp\{ip[j(c-.5)+\ell]-i\lambda\dot\omega[j(c-.5)+\ell]^2/2\}.
$$
Here $p=\omega-m\Omega_H$. The square is taken on the **total flight delay**, not separately on each leg. The two signs use the actual supplied weights, not symmetric replacements. The sweep test freezes the source, barrier and response coefficients at the current Kerr trajectory.

Let $r=\Delta\dot P/\dot P$ be the relative speed response to the three-component perturbation. At fixed reference geometry the exact reciprocal increment follows by passing $\Delta F/(1+r)$ through the original variational source map. Propagate this source with the retained Kerr variational operator, yielding clock and phase increments $Z_t,Z_\Phi$. At each measured epoch $U_i$, solve
$$
 \int_{U_i}^{U_i+s_i}T(v)\,dv+Z_t(U_i+s_i)=0,\qquad T=d\tau/du,
$$
and use
$$
 \delta\phi_i=\frac{Z_\Phi(U_i+s_i)-\Omega_i Z_t(U_i+s_i)
 +\int_{U_i}^{U_i+s_i}T(v)[\Omega(v)-\Omega_i]\,dv}{q}.
$$
For each observed triplet $J$, the whitened complex displacement is
$\sqrt{f_i W_{iJ}}[\exp(iJ\cdot(\delta\phi_i+\theta+\Omega_i t_c))-1]$.
Every trial uses the specified linked three-vector $\theta$ and common clock $t_c$.

The direct term is bounded separately. For $\lambda=0$ use $|a+b e^{ip}|/(1-R_{\max}|a+b e^{ip}|)$. For $\lambda=1$ retain coherent interference within each $L_j$ and use the triangle inequality across orders, followed by the geometric tail. The phase-independent cap replaces both choices by $.10/(1-.10R_{\max})$. Each multiplies the supplied no-foreground A/E angular power envelope before taking its norm. The geometric tail in the orbital response is propagated separately. Both costs and the $10^{-4}$-unit numerical guard are increased by the signal rescaling factor in the equal-SNR test.

## Statistical calculation

For two approximate whitened means $x_1,x_2$, put $s=\|x_1-x_2\|/2$, $e=\|x_1+x_2\|/2$, and let $r_e$ be the larger deterministic error radius. With $\Phi$ the standard normal CDF, set $\alpha'=\Phi(\Phi^{-1}(.05)+r_e)$. Solve
$$
 \Phi(z-s)-\Phi(-z-s)=\alpha'.
$$
The equal mixture relative to the Gaussian at the mean midpoint has a likelihood ratio monotone in the absolute coordinate along the difference. The most favorable acceptance set at that midpoint is a central strip, with mass $2\Phi(z)-1$. Translating to Kerr gives
$$
 p_\star\le\Phi\{\Phi^{-1}[2\Phi(z)-1]+e\}.
$$
The numerical dual in the detailed CSV files additionally conditions on the orthogonal even component and uses a convex-cell upper sum. It is not needed for the stated strip bound.

## Limits of the replay

The NPZ inputs begin after the expensive angular source sums. They contain the directly propagated forcing samples, projection and time splines, original receiver powers, triplets, reference frequencies, direct-wave intensity envelope and precomputed bounds on the omitted orbital tail. The standalone script does not reconstruct the initial Kerr radial solutions, mode-sum errors or the absolute upstream source envelope. It recalculates the rational rate, the time section and the statistical test. The orbital tail contributes under $3.9\times10^{-8}$ units even after the SNR rescaling.

These are two specific sweep laws, not a uniform interval over every possible sweep. The reciprocal is exact for the fixed-orbit increment. New force derivatives on displaced orbits, the Kerr-field Hessian, complete post-adiabatic self-force, actual displaced radiation amplitudes and changes of the instrument time window are outside the model. No estimate of astrophysical event rates or of the practical probability of measuring these parameters follows from the calculation.
